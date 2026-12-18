"""Reproduce the shared-prime table. Requires SymPy; verification does not."""
import csv
import sys
from functools import lru_cache
from itertools import count

from sympy import factorint, nthroot_mod, sqrt_mod
from sympy.ntheory.modular import crt

from check_even_primes import LIMIT, eligible_primes

GOOD_PRODUCT = 31*43
ROOT_CLASSES = [r for r in range(GOOD_PRODUCT) if (27*r*(r+1)+7) % GOOD_PRODUCT == 0]


@lru_cache(maxsize=100_000)
def is_good(q):
    return pow(2, (q-1)//3, q) == 1


@lru_cache(maxsize=100_000)
def cube_root(q, exponent):
    return int(nthroot_mod(2, 3, q**exponent))


def find_witness(p):
    # Both roots of D mod p, combined with all roots at 31 and 43.
    r = ((-27 + int(sqrt_mod(-27,p))) * pow(54,-1,p)) % p
    inverse = pow(p,-1,GOOD_PRODUCT)
    starts = sorted({a+p*((b-a)*inverse % GOOD_PRODUCT)
                     for a in (r,p-1-r) for b in ROOT_CLASSES})
    for block in count():
        for start in starts:
            x = start + block*p*GOOD_PRODUCT
            d = (27*x*(x+1)+7)//p
            if d % p == 0:
                continue
            factors = factorint(d)
            if all(is_good(q) for q in factors):
                moduli = [q**e for q,e in factors.items()]
                roots = [cube_root(q,e) for q,e in factors.items()]
                b = int(crt(moduli, roots)[0])
                return x,b


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["p","x","cofactor_root"])
    for prime in eligible_primes(LIMIT):
        writer.writerow([prime,*find_witness(prime)])
