"""Finite checks for subpower-forecast.md. The arithmetic estimates are analytic."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def check_progressions():
    """Count roots after fixing both short cofactors, or fixing one prime."""
    count = 0
    for q in (5, 7, 11, 13, 17, 19, 23, 29):
        assert F(q-1, q-2) <= 1 + F(3, q)
        for i in (1, 2):
            g, j = 3-i, 3-i
            for a, b in product(range(q), repeat=2):
                if not a and not b:
                    continue
                # 3aQ-gbp=i. The variable r runs through the progression.
                if b:
                    Q0, p0 = 0, -i*pow(g*b, -1, q)
                else:
                    Q0, p0 = i*pow(3*a, -1, q), 0
                rows = []
                for r in range(q):
                    Q, p = Q0 + g*b*r, p0 + 3*a*r
                    t = 3*a*Q
                    assert (t-g*b*p-i) % q == 0
                    rows.append((Q % q, p % q, (t-j) % q))
                zeros = [row.count(0) for row in rows]
                if a*b:
                    assert sum(zeros) == 3 and max(zeros) == 1
                else:
                    assert sum(row[:2].count(0) for row in rows) == 1
                count += 1
            for a, p in product(range(1, q), repeat=2):
                # The prime p is fixed and invertible at these sieve primes.
                Q0 = i  # Any start gives the same residues modulo q.
                forbidden = [(Q % q, (3*a*Q-1) % q, (3*a*Q-2) % q)
                             for Q in (Q0+r*p for r in range(q))]
                assert sum(row.count(0) for row in forbidden) == 3
                assert all(row.count(0) <= 1 for row in forbidden)
                count += 1
    return count


def check_truncations():
    count = 0
    for s in range(1, 21):
        for h in range(s+1, 80):
            assert sum(2**k * comb(h, k) for k in range(s+1)) <= 3**s * comb(h, s)
            count += 1
    assert (1-F(1, 2*10**5))/2 > F(4999, 10000)
    assert 3*F(39, 100) > 1
    return count


def integral(weights, values):
    return sum(a*b for a, b in zip(weights, values))


def check_quadratic_identity():
    """Check the diagonal bound under orthogonality of the separators."""
    mu, nu = (F(1, 5), F(1, 7)), (F(1, 2), F(1, 3), F(1, 6))
    choices = [v for v in product((-1, 0, 1), repeat=3) if any(v)]
    count = 0
    for x, y in combinations(choices, 2):
        if integral(nu, [a*b for a, b in zip(x, y)]):
            continue
        for a, b in product(product((0, 1), repeat=2), repeat=2):
            lhs = sum(mu[i]*nu[j]*(a[i]*x[j]+b[i]*y[j])**2
                      for i in range(2) for j in range(3))
            rhs = sum(integral(mu, f)*integral(nu, [v*v for v in g])
                      for f, g in ((a, x), (b, y)))
            assert lhs == rhs
            count += 1
    return count


def check_contractions():
    """Verify the two matrix orientations and the contraction at a single prime."""
    medium, large = (7, 13), (19, 31, 37)
    names = medium + large
    lists = [v for r in range(5) for v in combinations(names, r)
             if sum(p in large for p in v) <= 2 and prod(v) < 25000]
    sigma = {v: F(1, prod(v)) for v in lists}
    graph = {(v, w): F((prod(v)+3*prod(w)) % 5, prod(v)*prod(w))
             for v, w in product(lists, repeat=2)}
    # Include exact zero split-pair examples for both branches.
    count = 0
    witnessed = set()
    for labels in product((0, 1), repeat=len(names)):
        split = dict(zip(names, labels))
        A = {v: prod(split[p] for p in v if p in medium) for v in lists}
        Fv = {v: prod(split[p] for p in v) for v in lists}
        for case in range(3):
            G = {(v, w): value for (v, w), value in graph.items()
                 if case == 0 or (case == 1 and not Fv[v])
                 or (case == 2 and not Fv[w])}

            def pair(f, g):
                return sum(weight*f[v]*g[w] for (v, w), weight in G.items())

            for direction in (0, 1):
                if direction == 0:
                    h = {v: sum(G.get((v, w), 0)*A[w] for w in lists)/sigma[v]
                         for v in lists}
                    first, last = pair(A, A), pair(Fv, A)
                else:
                    h = {w: sum(G.get((v, w), 0)*Fv[v] for v in lists)/sigma[w]
                         for w in lists}
                    first, last = pair(Fv, A), pair(Fv, Fv)
                assert sum(h[v]*A[v]*sigma[v] for v in lists) == first
                assert sum(h[v]*Fv[v]*sigma[v] for v in lists) == last
                steps = {}
                for k in range(3):
                    for j in range(k+1):
                        steps[k, j] = sum(h[v]*sigma[v]*A[v]*
                                           prod(split[p] for p in v[len(v)-k:len(v)-k+j])
                                           for v in lists if sum(p in large for p in v) == k)
                        if not j:
                            continue
                        b = {p: F(0) for p in large}
                        for v in lists:
                            if sum(p in large for p in v) != k:
                                continue
                            m, tail = v[:-k], v[-k:]
                            p = tail[j-1]
                            weight = sigma[m]*prod(F(1, q) for q in tail if q != p)
                            b[p] += h[v]*weight*A[m]*prod(split[q] for q in tail[:j-1])
                        assert sum(b[p]/p for p in large) == steps[k, j-1]
                        assert sum(b[p]*split[p]/p for p in large) == steps[k, j]
                        if steps[k, j-1] and not steps[k, j]:
                            assert all(not b[p] or not split[p] for p in large)
                            witnessed.add(direction)
                        count += 1
                assert sum(steps[k, 0] for k in range(3)) == first
                assert sum(steps[k, k] for k in range(3)) == last
    assert witnessed == {0, 1}
    return count


if __name__ == "__main__":
    print(check_progressions(), "local progression checks")
    print(check_truncations(), "factorial truncation bounds")
    print(check_quadratic_identity(), "orthogonality identities")
    print(check_contractions(), "prime contractions in both directions")
