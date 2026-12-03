"""Verify the factorizer's JSON Lines proofs using only the Python standard library."""

import argparse
import json
import math
from pathlib import Path
import re
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def integer(text):
    require(isinstance(text, str) and re.fullmatch(r"0|-?[1-9][0-9]*", text),
            "expected a canonical decimal string")
    digits = text.lstrip("-")
    # Parse in chunks to handle large valid inputs on every supported Python version.
    value = 0
    for i in range(0, len(digits), 512):
        block = digits[i:i + 512]
        value = value * 10**len(block) + int(block)
    return -value if text.startswith("-") else value


def prime_below_2_64(n):
    """Deterministic in this range by Sorenson and Webster's twelve-base bound."""
    if not 2 <= n < 2**64:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for base in bases:
        if n % base == 0:
            return n == base
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for base in bases:
        x = pow(base, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x*x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def point_add(p, q, a, n):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    u, v = q
    if x == u:
        if (y + v) % n == 0:
            return None
        require(y == v, "inconsistent elliptic-curve points")
        numerator, denominator = 3*x*x + a, 2*y
    else:
        numerator, denominator = v - y, u - x
    # A nonunit denominator invalidates this step. Every accepted operation
    # therefore reduces to the same group operation at every prime dividing n.
    slope = numerator * pow(denominator, -1, n) % n
    result_x = (slope*slope - x - u) % n
    return result_x, (slope*(x - result_x) - y) % n


def point_mul(k, point, a, n):
    result = None
    for bit in bin(k)[2:]:
        result = point_add(result, result, a, n)
        if bit == "1":
            result = point_add(result, point, a, n)
    return result


def verify_prime(expected, proof):
    if isinstance(proof, str):
        require(integer(proof) == expected and prime_below_2_64(expected),
                "invalid 64-bit primality proof")
        return
    require(isinstance(proof, list) and proof, "missing ECPP chain")
    for row in proof:
        require(isinstance(row, list) and len(row) == 5, "invalid ECPP row")
        n, t, s, a = (integer(field) for field in row[:4])
        require(n == expected and n > 3 and math.gcd(6, n) == 1, "wrong ECPP modulus")
        require(t*t < 4*n and s > 0, "invalid ECPP trace or cofactor")
        q, remainder = divmod(n + 1 - t, s)
        # Exact form of q > (n^(1/4) + 1)^2, without rounded roots.
        delta = (q - 1)**2 - n
        require(remainder == 0 and q > 1 and delta > 0 and delta**2 > 16*n*q,
                "ECPP order or Hasse bound failed")
        require(isinstance(row[4], list) and len(row[4]) == 2, "invalid ECPP point")
        x, y = (integer(v) % n for v in row[4])
        a %= n
        b = (y*y - x*x*x - a*x) % n
        require(math.gcd(4*a**3 + 27*b*b, n) == 1, "singular elliptic curve")
        multiple = point_mul(s, (x, y), a, n)
        require(multiple is not None and point_mul(q, multiple, a, n) is None,
                "ECPP point-order check failed")
        expected = q
    require(prime_below_2_64(expected), "invalid ECPP terminal prime")


def verify_record(record):
    require(isinstance(record, dict) and record.keys() == {"version", "n", "kind", "factors"},
            "invalid factorization record")
    require(type(record["version"]) is int and record["version"] == 1, "unknown proof version")
    n = integer(record["n"])
    factors = record["factors"]
    require(isinstance(factors, list), "expected a list of factors")
    remaining, previous = abs(n), 1
    for entry in factors:
        require(isinstance(entry, dict) and entry.keys() == {"p", "e", "proof"},
                "invalid factor entry")
        p, e = integer(entry["p"]), entry["e"]
        require(previous < p <= remaining and type(e) is int and e > 0,
                "invalid prime, ordering, or multiplicity")
        require((p.bit_length() - 1)*e <= remaining.bit_length() - 1,
                "prime power exceeds remaining input")
        remaining, rem = divmod(remaining, p**e)
        require(rem == 0, "prime power does not divide input")
        verify_prime(p, entry["proof"])
        previous = p
    require(remaining == (0 if n == 0 else 1), "incomplete factorization")
    if n == 0:
        kind = "zero"
    elif abs(n) == 1:
        kind = "unit"
    elif n < 0:
        kind = "negative"
    else:
        kind = "prime" if previous == n else "composite"
    require(kind == record["kind"], "incorrect classification")
    return n


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON key")
        result[key] = value
    return result


def verify_stream(stream, expected):
    count = 0
    for count, line in enumerate(stream, 1):
        try:
            n = verify_record(json.loads(line, object_pairs_hook=unique_keys))
            if expected is not None:
                require(count == 1 and n == expected, "input differs from --expect")
        except (ValueError, RecursionError) as error:
            raise ValueError(f"line {count}: {error}") from error
    require(count > 0, "empty proof stream")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", default="-", help="proof file, or - for stdin")
    parser.add_argument("--expect", type=integer, help="require one proof for this integer")
    args = parser.parse_args()
    try:
        if args.file == "-":
            count = verify_stream(sys.stdin, args.expect)
        else:
            with Path(args.file).open(encoding="utf-8") as stream:
                count = verify_stream(stream, args.expect)
    except (OSError, ValueError) as error:
        print(f"Verification failed: {error}", file=sys.stderr)
        return 1
    print(f"Verified {count} record(s).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
