#include "cppmain.h"
#include <algorithm>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include "cmain.h"

using namespace NTL;

namespace {
// All GENs allocated in a call have the same lifetime, including on C++ errors.
struct PariFrame {
    pari_sp top = avma;
    ~PariFrame() { set_avma(top); }
};

GEN pari_integer(const ZZ& n) {  // nonnegative
    if (NumBits(n) <= std::numeric_limits<unsigned long>::digits)
        return utoi(to_ulong(n));
    std::ostringstream digits;
    digits << n;
    return strtoi(digits.str().c_str());
}

ZZ from_pari(GEN value) {
    return conv<ZZ>(GSTR(GENtoGENstr(value)));
}

long perfect_power(const ZZ& n, ZZ& root) {
    PariFrame frame;
    GEN base;
    long exponent = Z_isanypower(pari_integer(n), &base);
    if (exponent) root = from_pari(base);
    return exponent;
}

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

// Brent's cycle search. Batch differences into one GCD, then replay a batch
// individually if its product vanishes modulo the whole composite.
ZZ pollard_brent(const ZZ& n) {
    constexpr long batch_size = 64;
    long last_span = NumBits(n) <= 64 ? 8192 : 2048;
    for (long c : {1L, 3L, 5L}) {
        auto advance = [&](ZZ& y) {
            SqrMod(y, y, n);
            y += c;
            if (y >= n) y -= n;
        };
        ZZ y(2 + c);
        bool restart = false;
        for (long span = 1; span <= last_span && !restart; span *= 2) {
            ZZ x = y;
            for (long i = 0; i < span; ++i) advance(y);
            for (long first = 0; first < span; first += batch_size) {
                long count = std::min(batch_size, span - first);
                ZZ saved = y, product(1);
                for (long i = 0; i < count; ++i) {
                    advance(y);
                    MulMod(product, product, abs(x - y), n);
                }
                ZZ d = GCD(product, n);
                if (IsOne(d)) continue;
                if (d != n) return d;
                for (long i = 0; i < count; ++i) {
                    advance(saved);
                    d = GCD(x - saved, n);
                    if (d > 1 && d < n) return d;
                }
                restart = true;
                break;
            }
        }
    }
    return ZZ(0);
}

ZZ find_divisor(const ZZ& n, const FactorOptions& options) {
    if (!options.prefer_sieve) {
        ZZ divisor = fermat_factorization(n);
        if (divisor != 0) {
            if (options.trace) std::cerr << "Fermat split " << n << " by " << divisor << '\n';
            return divisor;
        }
        divisor = pollard_brent(n);
        if (divisor != 0) {
            if (options.trace) std::cerr << "Pollard-Brent split " << n << " by " << divisor << '\n';
            return divisor;
        }
    }
    if (options.prefer_sieve || NumBits(n) <= 96) {
        ZZ divisor = quadratic_sieve(n, options.trace);
        if (divisor != 0 && options.trace)
            std::cerr << "Quadratic sieve split " << n << " by " << divisor << '\n';
        return divisor;
    }
    return ZZ(0);
}

void factor_cofactor(const ZZ& n, long multiplicity, Factors& factors, const FactorOptions& options) {
    if (options.trace) std::cerr << "PARI factorint for " << n << '\n';
    PariFrame frame;
    GEN matrix = factorint(pari_integer(n), 0);
    GEN primes = gel(matrix, 1), exponents = gel(matrix, 2);
    for (long i = 1; i < lg(primes); ++i) {
        ZZ p = from_pari(gel(primes, i));
        long e = itos(gel(exponents, i));
        if (e < 1 || e > NumBits(n) || !is_prime(p, options))
            throw std::logic_error("invalid prime factor returned by PARI");
        factors[p] += multiplicity * e;
    }
}

void factor(const ZZ& n, long multiplicity, Factors& factors, const FactorOptions& options) {
    if (!IsOdd(n)) {
        ZZ odd = n;
        factors[ZZ(2)] += multiplicity * MakeOdd(odd);
        if (odd != 1) factor(odd, multiplicity, factors, options);
        return;
    }
    if (is_prime(n, options)) {
        factors[n] += multiplicity;
        return;
    }
    ZZ remaining = n;
    PrimeSeq primes;
    for (long p = primes.next(); p <= 97; p = primes.next()) {
        if (remaining % p != 0) continue;
        PariFrame frame;
        GEN quotient;
        long e = Z_lvalrem(pari_integer(remaining), p, &quotient);
        factors[ZZ(p)] += multiplicity * e;
        remaining = from_pari(quotient);
        if (IsOne(remaining)) break;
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
    ZZ divisor = find_divisor(n, options);
    if (IsZero(divisor)) {
        factor_cofactor(n, multiplicity, factors, options);
        return;
    }
    ZZ cofactor;
    if (divisor <= 1 || divisor >= n || !divide(cofactor, n, divisor))
        throw std::logic_error("invalid split");
    factor(divisor, multiplicity, factors, options);
    factor(cofactor, multiplicity, factors, options);
}

// The ECPP format consists entirely of integers and nested vectors. Decimal
// strings preserve every bit in JSON readers with floating-point numbers.
void write_certificate(std::ostream& out, GEN node) {
    if (typ(node) == t_INT) {
        out << '"' << GSTR(GENtoGENstr(node)) << '"';
        return;
    }
    if (typ(node) != t_VEC) throw std::logic_error("unexpected ECPP certificate format");
    out << '[';
    for (long i = 1; i < lg(node); ++i) {
        if (i != 1) out << ',';
        write_certificate(out, gel(node, i));
    }
    out << ']';
}
}  // namespace

bool is_prime(const ZZ& n, const FactorOptions& options) {
    if (n < 2) return false;
    PariFrame frame;
    bool prime;
    if (options.force_aks) prime = aks(pari_integer(n)) == PRIME;
    else if (NumBits(n) <= std::numeric_limits<unsigned long>::digits) prime = uisprime(to_ulong(n));
    else prime = isprime(pari_integer(n));
    if (options.trace)
        std::cerr << (options.force_aks ? "AKS" : "PARI isprime") << " tested " << n << '\n';
    return prime;
}

Factors factorize(const ZZ& magnitude, const FactorOptions& options) {
    if (magnitude < 2) throw std::invalid_argument("factorize expects an integer >= 2");
    Factors factors;
    factor(magnitude, 1, factors, options);
    ZZ product(1);
    for (const auto& [p, e] : factors) product *= power(p, e);
    if (product != magnitude) throw std::logic_error("factor product differs from input");
    return factors;
}

std::string prime_certificate_json(const ZZ& prime) {
    PariFrame frame;
    GEN p = pari_integer(prime);
    GEN cert = primecert(p, 0);
    if (!primecertisvalid(cert)) throw std::logic_error("invalid PARI primality certificate");
    std::ostringstream out;
    write_certificate(out, cert);
    return out.str();
}
