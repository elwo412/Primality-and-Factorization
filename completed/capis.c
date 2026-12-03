#include "cmain.h"
#include <pthread.h>

/* Use upper integer bounds for the two logarithmic AKS thresholds. */
static long smallestR(GEN n, long bits) {
    GEN threshold = sqri(stoi(bits));
    for (long r = itos(threshold) + 1; ; ++r) {
        pari_sp top = avma;
        GEN modulus = stoi(r);
        int found = ugcdiu(n, r) == 1 &&
                    cmpii(znorder(gmodulo(n, modulus), NULL), threshold) > 0;
        set_avma(top);
        if (found) return r;
    }
}

struct polynomial_range {
    GEN n, modulus, x_to_n;
    long first, last;
    int result;
    struct pari_thread stack;
};

/* Check (x+a)^n = x^n+a in (Z/nZ)[x]/(x^r-1). */
static int equal_polys(const struct polynomial_range *range) {
    for (long a = range->first; a <= range->last; ++a) {
        pari_sp top = avma;
        GEN left = FpXQ_pow(gaddgs(pol_x(0), a), range->n,
                             range->modulus, range->n);
        GEN right = FpX_red(gaddgs(range->x_to_n, a), range->n);
        int same = gequal(left, right);
        set_avma(top);
        if (!same) return COMPOSITE;
    }
    return PRIME;
}

static void *compute_equality(void *arg) {
    struct polynomial_range *range = arg;
    pari_thread_start(&range->stack);
    range->result = equal_polys(range);
    pari_thread_close();
    return NULL;
}

static int check_congruences(GEN n, long r, long bits) {
    GEN modulus = FpX_red(gsubgs(pol_xn(r, 0), 1), n);
    /* x^n reduces to the single monomial x^(n mod r). */
    GEN x_to_n = pol_xn(umodiu(n, r), 0);
    long bound = itos(sqrtint(mulii(eulerphi(stoi(r)), sqri(stoi(bits)))));
    struct polynomial_range all = {.n = n, .modulus = modulus, .x_to_n = x_to_n,
                                   .first = 1, .last = bound};
    if (cmpis(n, 1000000) <= 0) return equal_polys(&all);

    enum { WORKERS = 4 };
    struct polynomial_range ranges[WORKERS];
    pthread_t workers[WORKERS];
    int started = 0;
    for (int i = 0; i < WORKERS; ++i) {
        ranges[i] = all;
        ranges[i].first = 1 + bound * i / WORKERS;
        ranges[i].last = bound * (i + 1) / WORKERS;
        pari_thread_valloc(&ranges[i].stack, 8UL << 20, 256UL << 20, NULL);
        if (pthread_create(&workers[i], NULL, compute_equality, &ranges[i])) {
            pari_thread_free(&ranges[i].stack);
            break;
        }
        ++started;
    }
    int result = PRIME;
    for (int i = 0; i < started; ++i) {
        pthread_join(workers[i], NULL);
        if (ranges[i].result == COMPOSITE) result = COMPOSITE;
        pari_thread_free(&ranges[i].stack);
    }
    if (result == PRIME && started < WORKERS) {
        all.first = ranges[started].first;
        return equal_polys(&all);
    }
    return result;
}

int aks(GEN n) {
    if (cmpis(n, 2) < 0) return COMPOSITE;
    if (equaliu(n, 2)) return PRIME;
    if (!mpodd(n) || Z_isanypower(n, NULL)) return COMPOSITE;

    pari_sp top = avma;
    long bits = expi(n) + 1;
    long r = smallestR(n, bits);
    /* Checking all divisors through sqrt(n) also proves primality early. */
    GEN root = sqrtint(n);
    long bound = cmpis(root, r) < 0 ? itos(root) : r;
    for (long a = 3; a <= bound; a += 2) {
        if (!umodiu(n, a)) {
            set_avma(top);
            return COMPOSITE;
        }
    }
    int result = cmpis(root, r) <= 0 ? PRIME : check_congruences(n, r, bits);
    set_avma(top);
    return result;
}

/* Original Tonelli-Shanks iteration, using word arithmetic for sieve primes. */
long tonelliShanks(long residue, long prime) {
    ulong n = residue, p = prime;
    if (p == 2) return residue;
    ulong q = p - 1, s = 0;
    while (!(q & 1)) {
        q >>= 1;
        ++s;
    }
    ulong z = 2;
    while (krouu(z, p) != -1) ++z;
    ulong c = Fl_powu(z, q, p);
    ulong root = Fl_powu(n, (q + 1) / 2, p);
    ulong t = Fl_powu(n, q, p);
    /* Invariant: root^2 = n*t (mod p). */
    while (t != 1) {
        ulong i = 1, power = Fl_sqr(t, p);
        while (power != 1) {
            power = Fl_sqr(power, p);
            ++i;
        }
        ulong b = Fl_powu(c, 1UL << (s - i - 1), p);
        root = Fl_mul(root, b, p);
        c = Fl_sqr(b, p);
        t = Fl_mul(t, c, p);
        s = i;
    }
    return (long)root;
}
