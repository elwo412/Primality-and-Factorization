#include "cppmain.h"
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include "cmain.h"

using namespace NTL;
using namespace std;

namespace {
using Factors = map<ZZ, long>;

struct Options {
    bool force_aks = false;
    bool trace = false;
};

string decimal(const ZZ& n) {
    ostringstream out;
    out << n;
    return out.str();
}

bool prime_test(const ZZ& n, const Options& options) {
    pari_sp top = avma;
    GEN value = strtoi(decimal(n).c_str());
    bool use_aks = options.force_aks || NumBits(n) <= 24;
    bool prime = use_aks ? aks(value) == PRIME : isprime(value);
    set_avma(top);
    if (options.trace) cerr << (use_aks ? "AKS" : "PARI isprime") << " tested " << n << '\n';
    return prime;
}

long perfect_power(const ZZ& n, ZZ& root) {
    pari_sp top = avma;
    GEN base;
    long exponent = Z_isanypower(strtoi(decimal(n).c_str()), &base);
    if (exponent) {
        char *digits = GENtostr(base);
        root = conv<ZZ>(digits);
        pari_free(digits);
    }
    set_avma(top);
    return exponent;
}

// Fermat's n = (a-b)(a+b) is quickest for nearby odd factors.
ZZ fermat_factorization(const ZZ& n) {
    ZZ a = SqrRoot(n);
    if (sqr(a) < n) ++a;
    ZZ difference = sqr(a) - n;
    for (int step = 0; step < 256; ++step) {
        ZZ b = SqrRoot(difference);
        if (sqr(b) == difference && a - b > 1) return a - b;
        difference += 2 * a + 1;
        ++a;
    }
    return ZZ(0);
}

constexpr long trial_bound = 97;

ZZ find_divisor(const ZZ& n, bool trace) {
    ZZ divisor = fermat_factorization(n);
    if (divisor != 0) {
        if (trace) cerr << "Fermat split " << n << " by " << divisor << '\n';
        return divisor;
    }
    divisor = quadratic_sieve(n, trace);
    if (divisor != 0) {
        if (trace) cerr << "Quadratic sieve split " << n << " by " << divisor << '\n';
        return divisor;
    }
    // The sieve's work budget can run out. Exhaustive division remains exact.
    if (trace) cerr << "Trial division fallback for " << n << '\n';
    ZZ limit = SqrRoot(n);
    for (ZZ d(trial_bound + 2); d <= limit; d += 2)
        if (n % d == 0) return d;
    throw logic_error("Could not split a proven composite");
}

void factor(ZZ n, long multiplicity, Factors& factors, const Options& options) {
    if (prime_test(n, options)) {
        factors[n] += multiplicity;
        return;
    }
    ZZ remaining = n;
    PrimeSeq primes;
    for (long p = primes.next(); p <= trial_bound; p = primes.next()) {
        while (remaining % p == 0) {
            factors[ZZ(p)] += multiplicity;
            remaining /= p;
        }
    }
    if (remaining != n) {
        if (remaining > 1) factor(remaining, multiplicity, factors, options);
        return;
    }
    ZZ root;
    long exponent = perfect_power(n, root);
    if (exponent) {
        factor(root, multiplicity * exponent, factors, options);
        return;
    }
    ZZ divisor = find_divisor(n, options.trace);
    factor(divisor, multiplicity, factors, options);
    factor(n / divisor, multiplicity, factors, options);
}

void report(const string& token, const Options& options) {
    if (token.empty() || token.find_first_not_of("0123456789") != string::npos)
        throw invalid_argument("expected a nonnegative decimal integer, got '" + token + "'");
    ZZ n = conv<ZZ>(token.c_str());
    if (n < 2) {
        cout << n << ": NEITHER PRIME NOR COMPOSITE\n";
        return;
    }
    Factors factors;
    factor(n, 1, factors, options);
    if (factors.count(n)) {
        cout << n << ": PRIME\n";
        return;
    }
    cout << n << ": COMPOSITE = ";
    bool first = true;
    for (const auto& [prime, exponent] : factors) {
        if (!first) cout << " * ";
        cout << prime;
        if (exponent > 1) cout << '^' << exponent;
        first = false;
    }
    cout << '\n';
}

void process_file(const string& path, const Options& options) {
    ifstream input(path);
    if (!input) throw runtime_error("cannot open '" + path + "'");
    string token;
    size_t position = 0;
    while (input >> token) {
        ++position;
        try {
            report(token, options);
        } catch (const invalid_argument& error) {
            throw invalid_argument(path + ", token " + to_string(position) + ": " + error.what());
        }
    }
    if (input.bad()) throw runtime_error("error reading '" + path + "'");
}

void run(int argc, char* argv[]) {
    Options options;
    int i = 1;
    while (i < argc) {
        string flag = argv[i];
        if (flag == "--aks") options.force_aks = true;
        else if (flag == "--trace") options.trace = true;
        else break;
        ++i;
    }
    auto start = chrono::steady_clock::now();
    if (i == argc) {
        cout << "1. Single number\n2. File input\nOption (1|2): ";
        string mode, input;
        if (!getline(cin, mode) || (mode != "1" && mode != "2"))
            throw invalid_argument("expected menu option 1 or 2");
        cout << (mode == "1" ? "Input N: " : "File name: ");
        if (!getline(cin, input)) throw invalid_argument("missing input");
        if (mode == "1") report(input, options);
        else process_file(input, options);
    } else if (argc - i == 2 && string(argv[i]) == "--number") {
        report(argv[i + 1], options);
    } else if (argc - i == 1 && argv[i][0] != '-') {
        process_file(argv[i], options);
    } else {
        throw invalid_argument("usage: main [--aks] [--trace] [--number N | FILE]");
    }
    if (options.trace) {
        chrono::duration<double> elapsed = chrono::steady_clock::now() - start;
        cerr << "Elapsed seconds: " << elapsed.count() << '\n';
    }
}
}  // namespace

int main(int argc, char* argv[]) {
    pari_init(32UL << 20, 500000);
    paristack_setsize(32UL << 20, 512UL << 20);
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
