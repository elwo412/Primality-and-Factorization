"""Regression tests for the completed executable. Run with make test."""

import copy
import io
import json
import math
import os
import random
import sys
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

import verify

HERE = Path(__file__).resolve().parent
PROGRAM = Path(os.environ.get("FACTORIZATION_PROGRAM", HERE / "main"))
FIXTURES = HERE.parent


def invoke(*args, stdin=None, check=True):
    return subprocess.run(
        [PROGRAM, *map(str, args)], input=stdin, text=True, capture_output=True,
        check=check, timeout=120,
    )


def from_factors(n, factors):
    if abs(n) < 2:
        return f"{n}: NEITHER PRIME NOR COMPOSITE"
    if factors == {n: 1}:
        return f"{n}: PRIME"
    assert math.prod(p**e for p, e in factors.items()) == abs(n)
    terms = [str(p) if e == 1 else f"{p}^{e}" for p, e in sorted(factors.items())]
    if n < 0:
        return f"{n}: NEGATIVE = -1 * " + " * ".join(terms)
    return f"{n}: COMPOSITE = " + " * ".join(terms)


def trial_reference(n):
    rest, factors = abs(n), {}
    for d in range(2, math.isqrt(rest) + 1):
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
            path.write_text(" ".join(map(str, range(-2000, 2001))))
            self.assertEqual(invoke(path).stdout.splitlines(),
                             [trial_reference(n) for n in range(-2000, 2001)])

    def test_quadratic_sieve_certificate(self):
        # Both inputs exceed 64 bits. All four primes exceed their factor bases.
        for p, q in [(1_000_000_007, 32_416_190_071), (15_485_863, 2**61 - 1)]:
            with self.subTest(p=p, q=q):
                n = p * q
                run = invoke("--sieve", "--trace", "--number", n)
                self.assertEqual(run.stdout.strip(), from_factors(n, {p: 1, q: 1}))
                match = re.search(r"QS dependency: x=(\d+) y=(\d+) n=(\d+) divisor=(\d+)", run.stderr)
                self.assertIsNotNone(match, run.stderr)
                x, y, modulus, divisor = map(int, match.groups())
                self.assertEqual(modulus, n)
                self.assertEqual(pow(x, 2, n), pow(y, 2, n))
                self.assertIn(divisor, (math.gcd(x - y, n), math.gcd(x + y, n)))
                self.assertIn(divisor, (p, q))
                self.assertRegex(run.stderr, r"paired=[1-9]")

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
        run = invoke("--sieve", "--trace", "--number", p * q)
        self.assertIn("PARI factorint", run.stderr)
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
            path.write_text("35\n-1x\n")
            failed = invoke(path, check=False)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("token 2", failed.stderr)
            self.assertIn("35: COMPOSITE", failed.stdout)
            self.assertNotEqual(invoke(path.with_suffix(".missing"), check=False).returncode, 0)
        for token in ("2x", "1.5", "+", "--1", ""):
            self.assertNotEqual(invoke("--number", token, check=False).returncode, 0)


    def test_automatic_splitters(self):
        for p, q, method in [(1009, 1_000_033, "Pollard-Brent split"),
                             (23611832414348226080827, 33056565380087516508233, "PARI factorint")]:
            with self.subTest(method=method):
                run = invoke("--trace", "--number", p*q)
                self.assertIn(method, run.stderr)
                self.assertEqual(run.stdout.strip(), from_factors(p*q, {p: 1, q: 1}))

    def test_signed_batch_and_prime_only(self):
        numbers = [-17, -1, 0, 1, 2, 45, 18446744073709551557, 18446744073709551629,
                   318665857834031151167461]
        run = invoke("--prime-only", "-", stdin=" ".join(map(str, numbers)))
        expected = ["NEITHER PRIME NOR COMPOSITE"]*4 + ["PRIME", "COMPOSITE", "PRIME",
                                                         "PRIME", "COMPOSITE"]
        self.assertEqual(run.stdout.splitlines(), [f"{n}: {word}" for n, word in zip(numbers, expected)])
        inputs = "+00015 -00015 -0 -1"
        self.assertEqual(invoke("-", stdin=inputs).stdout.splitlines(),
                         [trial_reference(n) for n in (15, -15, 0, -1)])
        self.assertIn("--certify", invoke("--help").stdout)
        for args in [("--certify", "--prime-only"), ("--timeout", "0"), ("--timeout", "1s")]:
            self.assertNotEqual(invoke(*args, "--number", 2, check=False).returncode, 0)

    def test_generated_products(self):
        rng = random.Random(412)
        primes = (2, 3, 5, 7, 11, 97, 101, 1009, 1013, 65537, 1_000_003, 1_000_033)
        inputs, expected = [], []
        for _ in range(160):
            factors = {p: rng.randrange(1, 5) for p in rng.sample(primes, rng.randrange(1, 5))}
            n = rng.choice((-1, 1)) * math.prod(p**e for p, e in factors.items())
            inputs.append(str(n))
            expected.append(from_factors(n, factors))
        self.assertEqual(invoke("-", stdin=" ".join(inputs)).stdout.splitlines(), expected)

    def test_portable_certificates(self):
        path = FIXTURES / "primetest.txt"
        output = invoke("--certify", path).stdout
        expected = list(map(int, path.read_text().split()))
        self.assertEqual([verify.verify_record(json.loads(line)) for line in output.splitlines()], expected)
        inputs = ["0", "1", "-1", "-360", str(-(2**89 - 1)**2 * 97), "1" + "0"*5000]
        output = invoke("--certify", "-", stdin=" ".join(inputs)).stdout
        self.assertEqual(verify.verify_stream(io.StringIO(output), None), len(inputs))
        self.assertEqual(json.loads(output.splitlines()[-1])["factors"],
                         [{"p": "2", "e": 5000, "proof": "2"}, {"p": "5", "e": 5000, "proof": "5"}])

    def test_reject_tampered_proofs(self):
        p = 10**35 + 69
        record = json.loads(invoke("--certify", "--number", p).stdout)
        self.assertEqual(verify.verify_record(record), p)
        corruptions = []
        r = copy.deepcopy(record)
        r["version"] = True
        corruptions.append(r)
        r = copy.deepcopy(record)
        r["factors"][0]["proof"][0][4] = ["0", "0"]
        corruptions.append(r)
        r = copy.deepcopy(record)
        del r["factors"][0]["proof"][0]
        corruptions.append(r)
        r = copy.deepcopy(record)
        r["factors"][0]["e"] = 10**9
        corruptions.append(r)
        r = copy.deepcopy(record)
        r["kind"] = "composite"
        corruptions.append(r)
        r = copy.deepcopy(record)
        r["n"] = str(-p)
        corruptions.append(r)
        for fake in (1, 561, 341550071728321, 3825123056546413051, 318665857834031151167461):
            corruptions.append({"version": 1, "n": str(fake), "kind": "prime",
                                "factors": [{"p": str(fake), "e": 1, "proof": str(fake)}]})
        for r in corruptions:
            with self.assertRaises(ValueError):
                verify.verify_record(r)
        for data in ("", "{", '{"version":1,"n":"1","n":"0","kind":"zero","factors":[]}'):
            with self.assertRaises(ValueError):
                verify.verify_stream(io.StringIO(data), None)
        cmd = [sys.executable, HERE / "verify.py", "--expect", str(p + 2)]
        self.assertNotEqual(subprocess.run(cmd, input=json.dumps(record), text=True,
                                           capture_output=True).returncode, 0)

    def test_deadline_preserves_completed_records(self):
        run = invoke("--timeout", 1, "--aks", "--certify", "-",
                     stdin=f"2 {2**127 - 1}", check=False)
        self.assertEqual(run.returncode, 124, run.stderr)
        self.assertIn("Time limit exceeded", run.stderr)
        self.assertEqual(verify.verify_stream(io.StringIO(run.stdout), 2), 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
