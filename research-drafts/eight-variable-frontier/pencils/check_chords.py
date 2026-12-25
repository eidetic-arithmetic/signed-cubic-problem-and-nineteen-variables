"""Exact checks for the smooth chord family. Run with Python 3, no packages."""
from itertools import product

def monomials(n, degree):
    if n == 1:
        yield (degree,)
    else:
        for i in range(degree + 1):
            for rest in monomials(n - 1, degree - i):
                yield (i,) + rest

# x y (y-h) + x^2 t + y^2 z + t^3 + z^3 + z h^2
terms = {(1, 2, 0, 0, 0): 1, (1, 1, 0, 0, 1): -1,
         (2, 0, 1, 0, 0): 1, (0, 2, 0, 1, 0): 1,
         (0, 0, 3, 0, 0): 1, (0, 0, 0, 3, 0): 1, (0, 0, 0, 1, 2): 1}

def check_smooth(n):
    cols = {e: j for j, e in enumerate(monomials(n, n + 1))}
    pivots = {}
    for i, m in product(range(n), monomials(n, n - 1)):
        row = {}
        for e, c in terms.items():
            if any(e[n:]) or not e[i]:
                continue
            j = cols[tuple(m[k] + e[k] - (i == k) for k in range(n))]
            row[j] = c * e[i] % 101
        while row:
            j = min(row)
            if j not in pivots:
                scale = pow(row[j], -1, 101)
                pivots[j] = {k: v * scale % 101 for k, v in row.items()}
                break
            scale = row[j]
            for k, v in pivots[j].items():
                new = (row.get(k, 0) - scale * v) % 101
                if new:
                    row[k] = new
                else:
                    row.pop(k, None)
    assert len(pivots) == len(cols)
    print("variables, degree, rank:", n, n + 1, len(pivots))

def G(A, h):
    x, y, t, z, u, r, v, s = A
    return (x*y*(y-h) + x*x*t + y*y*z + t**3 + z**3 + z*h*h
            + u*u*r + r**3 + v*v*s + s**3)

def check_count(p):
    roots = set()
    for j, U, V in product(range((p+3)//4, p//2+1), range(p), range(p)):
        w = (1, p, 0, 0, U, 0, V, 0)
        A = (j, 0, 0, 0, j*U % p, 0, j*V % p, 0)
        B = tuple(a+b for a,b in zip(A,w))
        assert G(w, 0) == p*p and G(A, p) == G(B, p) == 0
        assert all((a-j*b) % p == 0 for a,b in zip(A,w))
        O = tuple((a-j*b)//p for a,b in zip(A,w))
        assert G(O, 1) == 0
        roots.add(O)
    count = sum(j*j for j in range((p+3)//4, p//2+1))
    assert len(roots) == count
    print("prime, distinct third points:", p, count)

if __name__ == "__main__":
    for n in (4, 5):
        check_smooth(n)
    for p in (5, 7, 13, 31, 53):
        check_count(p)
