# Primality and factorization, completed edition

This directory continues Elliott Worrall’s original C/PARI and C++/NTL final project. It completes the quadratic sieve at the binary matrix, connects all three factorization methods, and reports the prime factors with their multiplicities.

## Build and run

Use a C compiler, a C++17 compiler, Make, and the development libraries for thread-enabled PARI, NTL, and GMP. On Debian or Ubuntu the packages are `build-essential libpari-dev libntl-dev libgmp-dev`. Python 3 runs the regression tests. Run these commands from the repository root.

```sh
make -C completed
./completed/main --number 1009033297
# 1009033297: COMPOSITE = 1009 * 1000033

./completed/main first1000.txt
./completed/main                    # original single-number/file menu
make -C completed test
```

Single-number and file modes both accept nonnegative decimal integers. A file can contain any number of whitespace-separated inputs. The program prints a result per input, groups repeated factors as powers, and identifies 0 and 1 as neither prime nor composite. A malformed token produces an error with its position and a nonzero exit status.

## How it works

1. **Primality.** Inputs through 24 bits use the original AKS approach. It checks perfect powers, selects a modulus by multiplicative order, tests divisibility, and checks the polynomial congruences as needed. Independent polynomial checks run in parallel above one million. Larger inputs use PARI’s proving primality test by default, which makes the repository’s hundred-digit prime fixtures practical. Pass `--aks` to use AKS at every size, including on cofactors.
2. **Small and repeated factors.** Trial division removes primes through 97 and counts their multiplicities. A perfect power is reduced to its base, and its exponent is carried through the remaining splits.
3. **Fermat.** For an odd nonsquare composite, the search tries 256 consecutive values of `a` starting at the ceiling of the square root. A square difference gives the factors `a-b` and `a+b`.
4. **Quadratic sieve.** The factor base and Tonelli–Shanks roots come from the original design. An interval sieve removes exact prime powers at those roots. Each smooth value contributes a row containing the parity of its exponents. A left-kernel vector over GF(2) selects rows whose product is square. The program reconstructs both sides of the square congruence and takes their GCD with the input after subtraction or addition. If a dependency gives a trivial divisor, it tries others and collects more relations.
5. **Completion.** Both sides of a split go back through the same routine. If the bounded sieve exhausts its intervals or relation budget, exhaustive odd trial division supplies a correct fallback. This can take substantial time on large semiprimes. All factor extraction uses the routines in this directory.

Use `--trace` to see which methods ran. For a successful sieve dependency it prints both square roots, the modulus, and the recovered divisor to standard error.

```sh
./completed/main --trace --number 32416190297913330497
./completed/main --aks --number 32452843
```

## Verification

`make -C completed test` exercises the original input files and compares every integer from 0 through 2000 with independent trial division. It also checks the actual congruence and GCD from a sieve split above 64 bits, threaded AKS, Fermat splits, repeated factors, sieve exhaustion, both menu paths, and input errors.
