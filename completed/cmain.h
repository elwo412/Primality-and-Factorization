#ifndef COMPLETED_CMAIN_H
#define COMPLETED_CMAIN_H

#include <pari/pari.h>

#ifdef __cplusplus
extern "C" {
#endif

enum { PRIME = 0, COMPOSITE = 1 };
int aks(GEN n);
/* One square root of a nonzero quadratic residue modulo the prime p. */
long tonelliShanks(long residue, long p);

#ifdef __cplusplus
}
#endif
#endif
