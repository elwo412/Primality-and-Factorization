"""Time fixed factorizations, checking the answer of every completed run."""

import argparse
from collections import Counter
from pathlib import Path
import statistics
import subprocess
import time

CASES = {
    "24-bit prime": (15_485_863,),
    "nearby factors": (1_000_000_007, 1_000_000_009),
    "65-bit semiprime": (1_000_000_007, 32_416_190_071),
    "85-bit semiprime": (15_485_863, 2**61 - 1),
    "balanced 150-bit semiprime": (23611832414348226080827, 33056565380087516508233),
    "538-bit input, small factor": (65537, 2**521 - 1),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--program", type=Path, default=Path(__file__).resolve().parent / "main")
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--timeout", type=float, default=5, help="wall seconds per process")
    args = parser.parse_args()
    if args.repeat < 1 or args.timeout <= 0:
        parser.error("repeat and timeout must be positive")
    for label, primes in CASES.items():
        n = 1
        for p in primes:
            n *= p
        terms = [str(p) if e == 1 else f"{p}^{e}" for p, e in sorted(Counter(primes).items())]
        expected = f"{n}: PRIME" if len(primes) == 1 else f"{n}: COMPOSITE = " + " * ".join(terms)
        times = []
        for _ in range(args.repeat):
            start = time.perf_counter()
            try:
                run = subprocess.run([args.program.resolve(), "--number", str(n)], text=True,
                                     capture_output=True, check=True, timeout=args.timeout)
            except subprocess.TimeoutExpired:
                print(f"{label:30} exceeded {args.timeout:g} s", flush=True)
                break
            elapsed = time.perf_counter() - start
            if run.stdout.strip() != expected:
                raise RuntimeError(f"incorrect result for {label}: {run.stdout!r}")
            times.append(elapsed)
        else:
            print(f"{label:30} {statistics.median(times)*1000:9.2f} ms", flush=True)


if __name__ == "__main__":
    main()
