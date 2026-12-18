"""Verify the shared-prime witnesses using only the Python standard library."""
import csv
import gzip
from itertools import zip_longest
from math import gcd, isqrt
from pathlib import Path

LIMIT = 1_000_000
DATA = Path(__file__).with_name("eligible-prime-witnesses.csv.gz")


def eligible_primes(limit):
    is_prime = bytearray([1]) * limit
    is_prime[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit-1)+1):
        if is_prime[p]:
            count = (limit-1-p*p)//p + 1
            is_prime[p*p::p] = bytes(count)
    for p in range(7, limit, 3):
        if is_prime[p] and pow(2, (p-1)//3, p) != 1:
            yield p


def verify(path=DATA):
    for x, h in ((209,127), (15259,13*51829)):
        if 27*x*(x+1)+7 != 7*31*43*h:
            raise ValueError("Incorrect cofactor example")
    small_eligible = set(eligible_primes(51830))
    if not {13,51829} <= small_eligible or pow(2,42,127) != 1:
        raise ValueError("Incorrect local characters in examples")
    count = max_base = 0
    scale = 10**12
    complement_upper = scale
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        rows = csv.reader(stream)
        if next(rows, None) != ["p", "x", "cofactor_root"]:
            raise ValueError("Unexpected witness table header")
        for expected, row in zip_longest(eligible_primes(LIMIT), rows):
            if expected is None or row is None:
                raise ValueError("Extra or missing certificate row")
            p, x, b = map(int, row)
            modulus = 27*x*(x+1)+7
            d, remainder = divmod(modulus, p)
            if (p != expected or x < 0 or remainder or gcd(p,d) != 1
                    or d % (31*43) or not 0 <= b < d or pow(b,3,d) != 2):
                raise ValueError(f"Invalid certificate for eligible prime {expected}")
            for a in (1, 2):
                y = p*b**a
                c = 2**a*p**3
                w = (y**3-c)//modulus
                if y**3-w*modulus != c:
                    raise ValueError(f"Failed cubic identity at p={p}, a={a}")
            complement_upper = (complement_upper*(p-1)+p-1)//p
            max_base = max(max_base,x)
            count += 1
    if count != 26_199 or (scale-complement_upper)*10_000 <= 5221*scale:
        raise ValueError("Range or density check failed")
    print(f"{count:,} eligible primes below {LIMIT:,}, both cubic identities verified.")
    print(f"Every modulus contains p, 31 and 43. Largest supplied x: {max_base:,}.")
    print(f"Multiplier density at least {(scale-complement_upper)}/{scale}.")


if __name__ == "__main__":
    verify()
