"""Regression tests for the completed executable. Run with make test."""

import math
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
PROGRAM = HERE / "main"
FIXTURES = HERE.parent


def invoke(*args, stdin=None, check=True):
    return subprocess.run(
        [PROGRAM, *map(str, args)], input=stdin, text=True, capture_output=True,
        check=check, timeout=120,
    )


def from_factors(n, factors):
    if n < 2:
        return f"{n}: NEITHER PRIME NOR COMPOSITE"
    if factors == {n: 1}:
        return f"{n}: PRIME"
    assert math.prod(p**e for p, e in factors.items()) == n
    terms = [str(p) if e == 1 else f"{p}^{e}" for p, e in sorted(factors.items())]
    return f"{n}: COMPOSITE = " + " * ".join(terms)


def trial_reference(n):
    rest, factors = n, {}
    for d in range(2, math.isqrt(n) + 1):
        while rest > 1 and rest % d == 0:
            factors[d] = factors.get(d, 0) + 1
            rest //= d
    if rest > 1:
        factors[rest] = 1
    return from_factors(n, factors)


class FactorizationTests(unittest.TestCase):
    def test_original_inputs(self):
        for name in ("first1000.txt", "composites.txt", "primetest.txt", "alternate_test.txt"):
            with self.subTest(name=name):
                path = FIXTURES / name
                numbers = list(map(int, path.read_text().split()))
                expected = [trial_reference(n) if name == "composites.txt" else
                            f"{n}: PRIME" for n in numbers]
                self.assertEqual(invoke(path).stdout.splitlines(), expected)

    def test_small_range_against_trial_division(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "small numbers.txt"
            path.write_text(" ".join(map(str, range(2001))))
            self.assertEqual(invoke(path).stdout.splitlines(),
                             [trial_reference(n) for n in range(2001)])

    def test_quadratic_sieve_certificate(self):
        # Both inputs exceed 64 bits. All four primes exceed their factor bases.
        for p, q in [(1_000_000_007, 32_416_190_071), (15_485_863, 2**61 - 1)]:
            with self.subTest(p=p, q=q):
                n = p * q
                run = invoke("--trace", "--number", n)
                self.assertEqual(run.stdout.strip(), from_factors(n, {p: 1, q: 1}))
                match = re.search(r"QS dependency: x=(\d+) y=(\d+) n=(\d+) divisor=(\d+)", run.stderr)
                self.assertIsNotNone(match, run.stderr)
                x, y, modulus, divisor = map(int, match.groups())
                self.assertEqual(modulus, n)
                self.assertEqual(pow(x, 2, n), pow(y, 2, n))
                self.assertIn(divisor, (math.gcd(x - y, n), math.gcd(x + y, n)))
                self.assertIn(divisor, (p, q))

    def test_fermat_and_recursive_multiplicities(self):
        n = 1009 * 1013
        run = invoke("--trace", "--number", n)
        self.assertEqual(run.stdout.strip(), from_factors(n, {1009: 1, 1013: 1}))
        self.assertIn("Fermat split", run.stderr)
        factors = {2: 6, 101: 3, 1009: 3, 1_000_033: 3}
        n = math.prod(p**e for p, e in factors.items())
        self.assertEqual(invoke("--number", n).stdout.strip(), from_factors(n, factors))

    def test_sieve_exhaustion(self):
        p, q = 65537, 2**521 - 1
        run = invoke("--trace", "--number", p * q)
        self.assertIn("Trial division fallback", run.stderr)
        self.assertEqual(run.stdout.strip(), from_factors(p * q, {p: 1, q: 1}))

    def test_aks_polynomial_checks(self):
        for n, factors in [(32_452_843, {32_452_843: 1}),
                           (1009 * 2003, {1009: 1, 2003: 1}),
                           (341_550_071_728_321, {10_670_053: 1, 32_010_157: 1})]:
            with self.subTest(n=n):
                run = invoke("--aks", "--trace", "--number", n)
                self.assertIn(f"AKS tested {n}", run.stderr)
                self.assertEqual(run.stdout.strip(), from_factors(n, factors))

    def test_menu_and_errors(self):
        self.assertIn("45: COMPOSITE = 3^2 * 5", invoke(stdin="1\n00045\n").stdout)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "file with spaces"
            path.write_text("35 2")
            self.assertIn("35: COMPOSITE = 5 * 7\n2: PRIME", invoke(stdin=f"2\n{path}\n").stdout)
            path.write_text("35\n-1\n")
            failed = invoke(path, check=False)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("token 2", failed.stderr)
            self.assertIn("35: COMPOSITE", failed.stdout)
            self.assertNotEqual(invoke(path.with_suffix(".missing"), check=False).returncode, 0)
        for token in ("2x", "-17", ""):
            self.assertNotEqual(invoke("--number", token, check=False).returncode, 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
