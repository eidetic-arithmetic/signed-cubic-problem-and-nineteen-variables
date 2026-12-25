"""Exact finite controls for Section 59. Requires SymPy."""
from itertools import permutations, combinations, product
from math import gcd, lcm
from random import Random

from sympy import Matrix, primerange

D = Matrix([[t**3+2, 4, 2*t, 2*t**2] for t in (1, 3, 5, 7)])
det = int(D.det())
C = max(
    sum(abs(int(z)) for z in row) for row in D.adjugate().tolist())
pairs = tuple(permutations(range(4), 2))


def endpoints(V):
    return tuple(map(int, D*Matrix([1, *V])))


def tests(U, m):
    yield from U
    for i, j in pairs:
        for t in range(2, m+2):
            yield U[i]+t*U[j]


def check_transitions():
    rng = Random(59)
    for n in range(240):
        m = 2+n % 13
        V = tuple(rng.randrange(1, 50) for _ in range(3))
        U = endpoints(V)
        scale = lcm(*tests(U, m))
        if n % 2:
            W = [x+scale*rng.randint(1, 10) for x in V]
        else:
            Z = D[:3, 1:].inv()*(-D[:3, 0])
            N = scale*abs(det)*lcm(*(int(z.q) for z in Z))
            W = [x+N*(x-z) for x, z in zip(V, Z)]
            assert all(x.is_integer for x in W)
        U2 = endpoints(W)
        assert all(y % x == 0 for x, y in zip(tests(U, m), tests(U2, m)))
        q = [y//x for x, y in zip(U, U2)]
        if n % 2 == 0:
            assert q[0] == q[1] == q[2] != q[3]
        Q = max(q)-min(q)
        assert Q >= m
        for i, j in combinations(range(4), 2):
            if q[i] != q[j]:
                h = max(U[i], U[j])//gcd(U[i], U[j])
                assert m*h**(m-1) <= abs(q[i]-q[j])
        assert max(2, *V)**(m-1)*m**3 <= C**(m-1)*Q**3
    print("240 changes, including 120 with three equal multipliers")


def check_support():
    total = 0
    for p in primerange(2, 32):
        if det % p == 0:
            continue
        rows = D.tolist()
        for V in product(range(p), repeat=3):
            L = [sum(int(c)*x for c, x in zip(row, (1, *V))) % p for row in rows]
            j = next(i for i, v in enumerate(L) if v)
            # Compute the three rows whose support bits force these coordinates.
            normals = []
            for i in range(4):
                if i == j:
                    continue
                t = 2+(-L[i]*pow(L[j], -1, p)-2) % p
                assert (L[i]+t*L[j]) % p == 0 and 2 <= t <= p+1
                normals.append([(int(x)+t*int(y)) % p
                                for x, y in zip(rows[i][1:], rows[j][1:])])
            (a,b,c),(d,e,f),(g,h,k) = normals
            assert (a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)) % p
            total += 1
    print(total, "triples certified by three positive supports")


def recover(m, Q, contacts, degree=3, coefficient_bound=10):
    """Check (C) on this frame and reconstruct from three yes rows per prime.

    contacts[p] supplies three triples (i,j,t) certifying L_i+t L_j = 0 mod p.
    The change and shared-local-point hypotheses are promises. Check the
    returned candidate directly on the intended equation in every application.
    """
    if m < 2 or Q < m:
        raise ValueError("invalid block or spread bound")
    V, M = [0]*3, 1
    for p in primerange(2, m+1):
        if det % p == 0:
            continue
        rows = contacts[p]
        if len(rows) != 3 or not all((i, j) in pairs and 2 <= t <= m+1
                                     for i, j, t in rows):
            raise ValueError("three listed tests required")
        L = Matrix.vstack(*(D[i, :]+t*D[j, :] for i, j, t in rows))
        A = L[:, 1:]
        scale = pow(int(A.det()), -1, p)
        targets = -A.adjugate()*L[:, 0]
        V = [v+M*((scale*int(y)-v)*pow(M, -1, p) % p) for v, y in zip(V, targets)]
        M *= p
    if (M**(m-1)*m**(3*degree) <=
            (coefficient_bound*C**degree)**(m-1)*Q**(3*degree)):
        raise ValueError("criterion (C) failed")
    if M**(m-1)*m**3 <= (2*C)**(m-1)*Q**3:
        raise ValueError("insufficient modulus for centered recovery")
    return tuple(v-M if v > M//2 else v for v in V)


def check_decode():
    m, Q = 64, 2**128
    assert C == 41984 and det == -12288
    assert (2354641**63*m**3 < C**63*Q**3 < 2354642**63*m**3)
    for V in [(0, 0, 0), (-2354641, 1, 2354641), (12345, 67890, -100000)]:
        U = endpoints(V)
        contacts = {}
        for p in primerange(2, m+1):
            if det % p == 0:
                continue
            j = next(i for i in range(4) if U[i] % p)
            contacts[p] = [(i, j, 2+(-U[i]*pow(U[j], -1, p)-2) % p)
                           for i in range(4) if i != j]
        assert recover(m, Q, contacts) == V
    print("64-term criterion and centered decoding on three synthetic inputs")


if __name__ == "__main__":
    check_transitions()
    check_support()
    check_decode()
