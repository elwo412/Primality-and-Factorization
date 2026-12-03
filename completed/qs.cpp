#include "cppmain.h"
#include <NTL/mat_GF2.h>
#include <algorithm>
#include <iostream>
#include <vector>
#include "cmain.h"

using namespace NTL;

namespace {
struct SievePrime {
    long p, root;
};

struct Relation {
    ZZ x;
    std::vector<long> exponents;  // exact factorization of x^2 - n
};

ZZ extract_factor(const ZZ& n, const std::vector<SievePrime>& base,
                  const std::vector<Relation>& relations, bool trace) {
    mat_GF2 parity;
    parity.SetDims(relations.size(), base.size());
    for (long i = 0; i < parity.NumRows(); ++i)
        for (long j = 0; j < parity.NumCols(); ++j)
            parity[i][j] = relations[i].exponents[j] % 2;

    mat_GF2 dependencies;
    kernel(dependencies, parity);  // Each row selects relations whose product is square.
    for (long k = 0; k < dependencies.NumRows(); ++k) {
        ZZ x(1), y(1);
        std::vector<long> totals(base.size());
        for (long i = 0; i < parity.NumRows(); ++i) {
            if (IsZero(dependencies[k][i])) continue;
            x = MulMod(x, relations[i].x % n, n);
            for (size_t j = 0; j < base.size(); ++j) totals[j] += relations[i].exponents[j];
        }
        for (size_t j = 0; j < base.size(); ++j) {
            if (totals[j]) y = MulMod(y, PowerMod(ZZ(base[j].p), totals[j] / 2, n), n);
        }
        ZZ divisor = GCD(x - y, n);
        if (divisor == 1 || divisor == n) divisor = GCD(x + y, n);
        if (divisor > 1 && divisor < n) {
            if (trace) std::cerr << "QS dependency: x=" << x << " y=" << y
                                 << " n=" << n << " divisor=" << divisor << '\n';
            return divisor;
        }
    }
    return ZZ(0);
}

Relation factor_relation(const ZZ& x, const ZZ& n, const std::vector<SievePrime>& base) {
    Relation relation{x, std::vector<long>(base.size())};
    ZZ value = sqr(x) - n;
    for (size_t j = 0; j < base.size() && value != 1; ++j) {
        long p = base[j].p;
        while (value % p == 0) {
            value /= p;
            ++relation.exponents[j];
        }
    }
    return relation;
}
}  // namespace

ZZ quadratic_sieve(const ZZ& n, bool trace) {
    long bits = std::min(NumBits(n), 192L);
    long bound = std::max(300L, bits * bits / 3);
    std::vector<SievePrime> base;
    PrimeSeq primes;
    for (long p = primes.next(); p <= bound; p = primes.next()) {
        long residue = n % p;
        if (!residue) return ZZ(p);
        if (p == 2 || krouu(residue, p) == 1)
            base.push_back({p, tonelliShanks(residue, p)});
    }

    constexpr long interval = 4096;
    constexpr long max_blocks = 2048;
    std::vector<Relation> relations;
    size_t target = base.size() + 8;
    ZZ start = SqrRoot(n) + 1;
    for (long block = 0; block < max_blocks; ++block, start += interval) {
        // Sieve x^2 - n at both roots modulo each prime. Removing exact powers
        // keeps prime powers (including powers of two) without a log threshold.
        std::vector<ZZ> residuals(interval);
        ZZ value = sqr(start) - n;
        ZZ delta = 2 * start + 1;
        for (ZZ& residual : residuals) {
            residual = value;
            value += delta;
            delta += 2;
        }
        for (auto [p, root] : base) {
            long start_mod = start % p;
            auto sieve_root = [&](long r) {
                for (long i = (r - start_mod + p) % p; i < interval; i += p) {
                    do { residuals[i] /= p; } while (residuals[i] % p == 0);
                }
            };
            sieve_root(root);
            if (p != 2) sieve_root(p - root);
        }
        for (long i = 0; i < interval; ++i) {
            if (!IsOne(residuals[i])) continue;
            relations.push_back(factor_relation(start + i, n, base));
            if (relations.size() == target) {
                ZZ divisor = extract_factor(n, base, relations, trace);
                if (divisor != 0) return divisor;
                target += 16;  // Trivial dependencies: collect fresh relations.
                if (target > base.size() + 72) return ZZ(0);
            }
        }
        // A dry first 128 intervals makes a larger search unproductive for this base.
        if (block + 1 == 128 && relations.empty()) return ZZ(0);
    }
    if (relations.empty()) return ZZ(0);
    return extract_factor(n, base, relations, trace);
}
