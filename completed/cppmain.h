#ifndef COMPLETED_CPPMAIN_H
#define COMPLETED_CPPMAIN_H

#include <NTL/ZZ.h>
#include <map>
#include <string>

struct FactorOptions {
    bool force_aks = false;
    bool prefer_sieve = false;
    bool trace = false;
};

using Factors = std::map<NTL::ZZ, long>;

bool is_prime(const NTL::ZZ& n, const FactorOptions& options);
Factors factorize(const NTL::ZZ& magnitude, const FactorOptions& options);
std::string prime_certificate_json(const NTL::ZZ& prime);

/* Return a proper divisor of an odd nonsquare composite, or zero on exhaustion. */
NTL::ZZ quadratic_sieve(const NTL::ZZ& n, bool trace);

#endif
