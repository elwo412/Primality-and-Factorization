#include "cppmain.h"
#include <NTL/mat_GF2.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include "cmain.h"

using namespace NTL;

namespace {
struct SievePrime {
    long p, root;
};

// x^2 = square_root^2 * product(base[index]) modulo n. Repetition in the
// sparse list preserves full exponents for the eventual square root.
struct Relation {
    ZZ x;
    long square_root;
    std::vector<long> indices;
};

ZZ extract_factor(const ZZ& n, const std::vector<SievePrime>& base,
                  const std::vector<Relation>& relations, bool trace) {
    mat_GF2 parity;
    parity.SetDims(relations.size(), base.size());
    for (long i = 0; i < parity.NumRows(); ++i)
        for (long j : relations[i].indices) parity[i][j] += 1;

    mat_GF2 dependencies;
    kernel(dependencies, parity);
    for (long k = 0; k < dependencies.NumRows(); ++k) {
        ZZ x(1), y(1);
        long paired = 0;
        std::vector<long> totals(base.size());
        for (long i = 0; i < parity.NumRows(); ++i) {
            if (IsZero(dependencies[k][i])) continue;
            const Relation& relation = relations[i];
            x = MulMod(x, relation.x, n);
            if (relation.square_root > 1) {
                y = MulMod(y, ZZ(relation.square_root) % n, n);
                ++paired;
            }
            for (long j : relation.indices) ++totals[j];
        }
        for (size_t j = 0; j < base.size(); ++j) {
            if (totals[j]) y = MulMod(y, PowerMod(ZZ(base[j].p), totals[j] / 2, n), n);
        }
        if (SqrMod(x, n) != SqrMod(y, n)) throw std::logic_error("invalid sieve congruence");
        ZZ divisor = GCD(x - y, n);
        if (divisor == 1 || divisor == n) divisor = GCD(x + y, n);
        if (divisor > 1 && divisor < n) {
            if (trace) std::cerr << "QS dependency: x=" << x << " y=" << y
                                 << " n=" << n << " divisor=" << divisor
                                 << " paired=" << paired << '\n';
            return divisor;
        }
    }
    return ZZ(0);
}

void append_indices(Relation& relation, const ZZ& x, const ZZ& n,
                    const std::vector<SievePrime>& base) {
    ZZ value = (sqr(x) - n) / relation.square_root;
    for (size_t j = 0; j < base.size() && !IsOne(value); ++j) {
        long p = base[j].p;
        while (value % p == 0) {
            value /= p;
            relation.indices.push_back(j);
        }
    }
    if (!IsOne(value)) throw std::logic_error("incomplete sieve relation");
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
    std::vector<ZZ> residuals(interval);
    std::vector<Relation> relations;
    std::unordered_map<long, ZZ> partials;
    size_t partial_limit = 64 * base.size();
    long large_prime_bound = bound * bound;
    size_t target = base.size() + 8;
    ZZ start = SqrRoot(n) + 1;
    for (long block = 0; block < max_blocks; ++block, start += interval) {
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
            if (residuals[i] > large_prime_bound) continue;
            long residual = to_long(residuals[i]);
            ZZ x = start + i;
            Relation relation{x % n, residual, {}};
            if (residual > 1) {
                // Two partial relations sharing L contribute the square L^2.
                auto previous = partials.find(residual);
                if (previous == partials.end()) {
                    if (partials.size() < partial_limit) partials.emplace(residual, x);
                    continue;
                }
                append_indices(relation, previous->second, n, base);
                relation.x = MulMod(relation.x, previous->second % n, n);
                partials.erase(previous);
            }
            append_indices(relation, x, n, base);
            relations.push_back(std::move(relation));
            if (relations.size() == target) {
                ZZ divisor = extract_factor(n, base, relations, trace);
                if (divisor != 0) return divisor;
                target += 16;
                if (target > base.size() + 72) return ZZ(0);
            }
        }
        if (block + 1 == 128 && relations.empty()) return ZZ(0);
    }
    if (relations.empty()) return ZZ(0);
    return extract_factor(n, base, relations, trace);
}
