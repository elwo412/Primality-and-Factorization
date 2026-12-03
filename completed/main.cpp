#include "cppmain.h"
#include <charconv>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <unistd.h>
#include "cmain.h"

using namespace NTL;
using namespace std;

namespace {
struct Options {
    FactorOptions math;
    bool certify = false;
    bool prime_only = false;
    unsigned timeout_seconds = 0;
};

constexpr char usage[] =
    "Usage: main [OPTIONS] [--number INTEGER | FILE | -]\n"
    "  --prime-only        Classify each input without factoring composites\n"
    "  --certify           Emit one JSON factorization with prime proofs per input\n"
    "  --aks               Use the project's deterministic AKS primality test\n"
    "  --sieve             Prefer the project's quadratic sieve when splitting\n"
    "  --timeout SECONDS   Wall-clock limit per input (exit 124 on expiry)\n"
    "  --trace             Show the algorithms and elapsed time on stderr\n"
    "  --help              Show this help\n"
    "Use - for whitespace-separated integers on stdin, or no input for the menu.\n";

// The watchdog can interrupt time spent inside a library call. It never touches
// PARI or stream locks, and complete records are flushed before the next input.
class Deadline {
    mutex lock_;
    condition_variable changed_;
    bool done_ = false;
    thread worker_;
public:
    explicit Deadline(unsigned seconds) {
        if (!seconds) return;
        auto end = chrono::steady_clock::now() + chrono::seconds(seconds);
        worker_ = thread([this, end] {
            unique_lock<mutex> guard(lock_);
            if (changed_.wait_until(guard, end, [this] { return done_; })) return;
            constexpr char message[] = "Time limit exceeded for current input\n";
            [[maybe_unused]] auto written = write(STDERR_FILENO, message, sizeof(message) - 1);
            std::_Exit(124);
        });
    }
    ~Deadline() {
        if (!worker_.joinable()) return;
        {
            lock_guard<mutex> guard(lock_);
            done_ = true;
        }
        changed_.notify_one();
        worker_.join();
    }
};

ZZ parse_integer(const string& token) {
    size_t first = !token.empty() && (token[0] == '+' || token[0] == '-') ? 1 : 0;
    if (first == token.size() || token.find_first_not_of("0123456789", first) != string::npos)
        throw invalid_argument("expected a signed decimal integer, got '" + token + "'");
    ZZ n = conv<ZZ>(token.c_str() + first);
    return token[0] == '-' ? -n : n;
}

string classification(const ZZ& n, const Factors& factors) {
    if (n == 0) return "zero";
    if (abs(n) == 1) return "unit";
    if (n < 0) return "negative";
    return factors.count(n) ? "prime" : "composite";
}

string factor_record(const ZZ& n, const Factors& factors, bool certify) {
    ostringstream out;
    string kind = classification(n, factors);
    if (certify) {
        out << "{\"version\":1,\"n\":\"" << n << "\",\"kind\":\"" << kind << "\",\"factors\":[";
        bool first = true;
        for (const auto& [p, exponent] : factors) {
            if (!first) out << ',';
            out << "{\"p\":\"" << p << "\",\"e\":" << exponent
                << ",\"proof\":" << prime_certificate_json(p) << '}';
            first = false;
        }
        out << "]}";
        return out.str();
    }
    out << n << ": ";
    if (kind == "zero" || kind == "unit") out << "NEITHER PRIME NOR COMPOSITE";
    else if (kind == "prime") out << "PRIME";
    else {
        out << (n < 0 ? "NEGATIVE = -1" : "COMPOSITE = ");
        bool need_separator = n < 0;
        for (const auto& [p, exponent] : factors) {
            if (need_separator) out << " * ";
            out << p;
            if (exponent > 1) out << '^' << exponent;
            need_separator = true;
        }
    }
    return out.str();
}

string result_for(const string& token, const Options& options) {
    Deadline deadline(options.timeout_seconds);
    ZZ n = parse_integer(token);
    if (options.prime_only) {
        ostringstream out;
        out << n << ": ";
        if (n < 2) out << "NEITHER PRIME NOR COMPOSITE";
        else out << (is_prime(n, options.math) ? "PRIME" : "COMPOSITE");
        return out.str();
    }
    ZZ magnitude = abs(n);
    Factors factors;
    if (magnitude >= 2) factors = factorize(magnitude, options.math);
    return factor_record(n, factors, options.certify);
}

void report(const string& token, const Options& options) {
    cout << result_for(token, options) << '\n' << flush;
    if (!cout) throw runtime_error("error writing result");
}

void read_stream(istream& input, const string& name, const Options& options) {
    string token;
    size_t position = 0;
    while (input >> token) {
        ++position;
        try {
            report(token, options);
        } catch (const invalid_argument& error) {
            throw invalid_argument(name + ", token " + to_string(position) + ": " + error.what());
        }
    }
    if (input.bad()) throw runtime_error("error reading '" + name + "'");
}

void process_file(const string& path, const Options& options) {
    ifstream input(path);
    if (!input) throw runtime_error("cannot open '" + path + "'");
    read_stream(input, path, options);
}

void menu(const Options& options) {
    cerr << "1. Single number\n2. File input\nOption (1|2): ";
    string mode, input;
    if (!getline(cin, mode) || (mode != "1" && mode != "2"))
        throw invalid_argument("expected menu option 1 or 2");
    cerr << (mode == "1" ? "Input N: " : "File name: ");
    if (!getline(cin, input)) throw invalid_argument("missing input");
    if (mode == "1") report(input, options);
    else process_file(input, options);
}

void run(int argc, char* argv[]) {
    Options options;
    int i = 1;
    for (; i < argc; ++i) {
        string flag = argv[i];
        if (flag == "--aks") options.math.force_aks = true;
        else if (flag == "--sieve") options.math.prefer_sieve = true;
        else if (flag == "--trace") options.math.trace = true;
        else if (flag == "--certify") options.certify = true;
        else if (flag == "--prime-only") options.prime_only = true;
        else if (flag == "--help") { cout << usage; return; }
        else if (flag == "--timeout") {
            if (++i == argc) throw invalid_argument("missing --timeout value");
            string seconds = argv[i];
            auto end = seconds.data() + seconds.size();
            auto parsed = from_chars(seconds.data(), end, options.timeout_seconds);
            if (parsed.ec != errc() || parsed.ptr != end || !options.timeout_seconds)
                throw invalid_argument("--timeout requires a positive whole number of seconds");
        } else break;
    }
    if (options.prime_only && (options.certify || options.math.prefer_sieve))
        throw invalid_argument("--prime-only cannot be combined with --certify or --sieve");

    auto start = chrono::steady_clock::now();
    if (i == argc) menu(options);
    else if (argc - i == 2 && string(argv[i]) == "--number") report(argv[i + 1], options);
    else if (argc - i == 2 && string(argv[i]) == "--") process_file(argv[i + 1], options);
    else if (argc - i == 1 && string(argv[i]) == "-") read_stream(cin, "stdin", options);
    else if (argc - i == 1 && argv[i][0] != '-') process_file(argv[i], options);
    else throw invalid_argument(usage);
    if (options.math.trace) {
        chrono::duration<double> elapsed = chrono::steady_clock::now() - start;
        cerr << "Elapsed seconds: " << elapsed.count() << '\n';
    }
}
}  // namespace

int main(int argc, char* argv[]) {
    pari_init(32UL << 20, 500000);
    paristack_setsize(32UL << 20, 512UL << 20);
    sd_factor_proven("1", d_SILENT);
    int status = 0;
    try {
        run(argc, argv);
    } catch (const exception& error) {
        cerr << error.what() << '\n';
        status = 1;
    }
    pari_close();
    return status;
}
