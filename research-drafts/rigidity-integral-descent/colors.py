"""Product-level selector using cubic residue rows. Python 3.10+, SymPy."""
from itertools import product
from math import gcd, prod
from sympy import factorint, integer_nthroot


def level(x):
    return 6*x**3+x*x+1


def cubic_system(factors):
    """A row per active p = 1 mod 3. Return the active primes and rows."""
    primes = sorted(p for p, e in factors.items() if e % 3)
    rows = {}
    for i, p in enumerate(primes):
        if p % 3 != 1:
            continue
        # Up to row sign we may use the smaller nonidentity value.
        chars = [0 if q == p else pow(q, (p-1)//3, p) for q in primes]
        logs = [0 if h in (0, 1) else (1 if h < p-1-h else 2) for h in chars]
        row = [(factors[q]*v) % 3 for q, v in zip(primes, logs)]
        row[i] = -sum(row) % 3
        rows[p] = row
    return primes, rows


def kernel3(rows, size):
    a = [list(row) for row in rows]
    piv = []
    for i in range(size):
        h = len(piv)
        j = next((j for j in range(h, len(a)) if a[j][i] % 3), None)
        if j is None:
            continue
        a[h], a[j] = a[j], a[h]
        a[h] = [v*a[h][i] % 3 for v in a[h]]
        for j, row in enumerate(a):
            if j != h:
                a[j] = [(v-row[i]*w) % 3 for v, w in zip(row, a[h])]
        piv.append(i)
    basis = []
    for j in range(size):
        if j not in piv:
            b = [int(i == j) for i in range(size)]
            for r, i in enumerate(piv):
                b[i] = -a[r][j] % 3
            basis.append(b)
    return basis


def patterns(primes, rows):
    if not primes:
        return
    n = len(primes)
    basis = kernel3([*rows.values(), [1]+[0]*(n-1)], n)
    # Set the first nonzero basis coefficient to one.
    for i, v in enumerate(basis):
        for suffix in product(range(3), repeat=len(basis)-i-1):
            c = v[:]
            for a, w in zip(suffix, basis[i+1:]):
                c = [(j+a*k) % 3 for j, k in zip(c, w)]
            if 2 in c and 1 in c:
                yield c


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def shortest(a, b, c):
    """Gauss reduction in the relation lattice, gcd(a,b) = 1."""
    t = (-c*pow(b, -1, a)) % a
    v, w = [b, -a, 0], [(-c-b*t)//a, t, 1]
    while True:
        if dot(w, w) < dot(v, v):
            v, w = w, v
        h = dot(v, v)
        q = (2*dot(v, w)+h)//(2*h)
        if not q:
            return v
        w = [y-q*x for x, y in zip(v, w)]


def recover(blocks, B):
    """Return absolute entries of the zero-sum triple or None in the short range."""
    if max(blocks) <= 3*B**6:
        raise ValueError("outside the certified short range")
    v = shortest(*blocks)
    if not all(v):
        return None
    roots = [integer_nthroot(abs(z), 3) for z in v]
    if not all(flag for _, flag in roots):
        return None
    h = prod(t for t, _ in roots)
    if B % h:
        return None
    return tuple(sorted((B//h)*n*abs(z) for n, z in zip(blocks, v)))


def simple_search(x):
    """Exact on the stated three-color, short-correction branch only."""
    P = abs(level(x))
    f = factorint(P)
    B = prod(p**(e//3) for p, e in f.items())
    primes, rows = cubic_system(f)
    for pat in patterns(primes, rows):
        blocks = [prod(p**(f[p] % 3) for p, k in zip(primes, pat) if k == j)
                  for j in range(3)]
        if max(blocks) > 3*B**6:
            answer = recover(blocks, B)
            if answer:
                yield answer


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("x", type=int)
    x = ap.parse_args().x
    f = factorint(abs(level(x)))
    p, rows = cubic_system(f)
    print("factorization", f, "active primes", p, "rows", rows)
    print("nullity", len(kernel3(rows.values(), len(p))))
    print("three-color short branch only", list(simple_search(x)))
