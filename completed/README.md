# Primality and factorization

A C and C++ command-line tool for factoring signed, arbitrary-precision integers and proving primality. This edition builds on Elliott Worrall’s AKS test, Fermat search, and quadratic sieve. The first completed version is preserved in commit `c7bd8ad`.

## Build and run

On Linux, use a C compiler, a C++17 compiler, Make, and the development libraries for thread-enabled PARI, NTL, and GMP. On Debian or Ubuntu the packages are `build-essential libpari-dev libntl-dev libgmp-dev`. The standalone proof verifier, tests, and benchmark use Python 3.8 or later. Run these commands from the repository root.

```sh
make -C completed -j
./completed/main --number 32416190297913330497
# 32416190297913330497: COMPOSITE = 1000000007 * 32416190071

printf '%s\n' -360 0 1 97 | ./completed/main -
./completed/main --prime-only primetest.txt
./completed/main --trace --sieve --number 35707968940191002249114713
./completed/main --aks --prime-only --number 32452843
```

With no input argument, the program opens the original single-number/file menu. A filename or `-` reads whitespace-separated integers. Use `-- FILE` for a filename starting with a hyphen. Results contain one line per input in input order. Diagnostics and `--trace` go to standard error. Negative integers are factored as a unit of −1 times positive primes. Zero has no prime factorization, and ±1 are units.

For a difficult cofactor, `--timeout 30` gives each input 30 wall-clock seconds, including time spent inside the libraries and generating certificates. Expiry exits the process with status 124. Each completed record is flushed before work begins on the next input. Malformed input or a file error produces a diagnostic and a nonzero status.

## Check a result independently

```sh
./completed/main --certify --number 100000000000000000000000000000000069 > proof.jsonl
python3 completed/verify.py --expect 100000000000000000000000000000000069 proof.jsonl
# Verified 1 record(s).
```

The verifier uses the Python standard library and can run on a different machine. It checks the input, sign, classification, ordered prime powers, and their exact product. For each prime under 2⁶⁴ it runs deterministic Miller–Rabin with the first twelve prime bases. Above that bound it checks every link of a PARI elliptic-curve primality certificate (ECPP), including the order bound, the point arithmetic, and the terminal prime. [Twelve-base bound](https://arxiv.org/abs/1509.00864) · [PARI certificate format and theorem](https://pari.math.u-bordeaux.fr/dochtml/ref/Arithmetic_functions.html#primecert)

`--certify` emits JSON Lines. Each version 1 record has `n`, `kind`, and a list of `factors`. Each factor has its positive prime `p`, exponent `e`, and `proof`. The input, primes, and certificate integers are decimal strings so readers retain their full precision. The exponent and schema version are JSON integers. Zero and units have empty factor lists. `verify.py` accepts a filename or standard input. Its optional `--expect N` binds a single record to a known input.

## Algorithms

* **Primality.** Automatic mode uses PARI’s word-sized prime test where possible and its proving `isprime` routine for larger integers. `--aks` selects the project’s deterministic AKS implementation, including its parallel polynomial-congruence checks. `--prime-only` skips factorization.
* **Small factors, powers, and close factors.** The factorizer removes powers of two in one shift, extracts small odd prime powers, and reduces perfect powers to their bases. A bounded Fermat search splits nearby odd factors.
* **Pollard–Brent.** A bounded cycle search targets smaller factors. It batches modular differences into one GCD and replays the batch if the GCD equals the whole input. Multiple polynomial choices cover failed attempts.
* **Quadratic sieve.** The project’s factor base and Tonelli–Shanks roots drive an exact interval sieve. It keeps full smooth relations and pairs partial relations with the same remaining large prime. The parity matrix uses one row per relation. A dependency over GF(2) produces two square roots modulo the input. The program checks their congruence before extracting a proper divisor. `--trace --sieve` prints the roots, modulus, divisor, and count of paired relations used.
* **Difficult cofactors.** Automatic mode tries the native sieve on cofactors through 96 bits. Larger residual composites, and cases where the native sieve exhausts its budget, go to PARI’s advanced factorizer, which includes ECM and a multiple-polynomial quadratic sieve. `--sieve` gives the native sieve first choice at any size after small factors and perfect powers. PARI is configured to prove its factors, the program checks the returned primes, and it reconstructs the full product before returning a result. [PARI factoring methods](https://pari.math.u-bordeaux.fr/dochtml/ref/Arithmetic_functions.html#factorint)

Runtime depends strongly on the size and shape of the prime factors. A several-hundred-bit input with a small factor can be easier than a much shorter product of two similarly sized primes. The implementation targets single-machine use. Large balanced semiprimes can exceed practical time or memory budgets.

## Verification and benchmarks

[Read the phone-friendly comparison of all three implementations (PDF)](report/benchmarks.pdf) · [Compare prime-testing times (PDF)](report/primes/true-primes.pdf) · [Inspect the individual timings](report/measurements.json)

```sh
make -C completed test
make -C completed -j sanitize
make -C completed bench
```

The regression suite covers all four original data files, every signed integer from −2000 through 2000, seeded products with known factors, strong pseudoprimes, each splitting path, damaged certificates, CLI errors, and deadline handling. The sanitizer target builds a separate executable with AddressSanitizer and UndefinedBehaviorSanitizer.

The table gives median end-to-end wall time on an AMD Ryzen 7 5800X3D, Ubuntu 24.04, GCC 13.3, PARI 2.15.4, and NTL 11.5.1. Each column used five runs per case, including process startup, with a five-second cap per run. The benchmark checks every completed answer and stops repeating a case after its first timeout.

| Fixed input | First completed edition (`c7bd8ad`) | This edition |
| --- | ---: | ---: |
| 24-bit prime | 83.79 ms | 4.92 ms |
| Nearby prime factors | 5.08 ms | 5.09 ms |
| 65-bit semiprime | 30.16 ms | 13.96 ms |
| 85-bit semiprime | 238.53 ms | 6.34 ms |
| Balanced 150-bit semiprime | Exceeded 5 s | 93.18 ms |
| 538-bit integer with a small prime factor | 118.44 ms | 60.31 ms |

The 24-bit prime comparison includes the change from AKS to PARI’s word-sized prover in automatic mode. The timings cover this fixed corpus. To repeat the comparison, use `python3 completed/benchmark.py --program /path/to/executable --repeat 5 --timeout 5` for each build. All factor pairs are listed in the benchmark source.
