#ifndef COMPLETED_CPPMAIN_H
#define COMPLETED_CPPMAIN_H

#include <NTL/ZZ.h>

/* Return a proper divisor of an odd nonsquare composite, or zero on exhaustion. */
NTL::ZZ quadratic_sieve(const NTL::ZZ& n, bool trace);

#endif
