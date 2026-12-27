"""Exact finite checks for spectral-forecast.md. The asymptotic inputs are analytic."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def inner(weight, a, b):
    return sum(w*x*y for w, x, y in zip(weight, a, b))


def frame(rank, offset):
    """Rows of a weighted orthonormal frame with prescribed rational lengths."""
    axis = range(1, rank+1)
    orth = [[int(i == j)-F(2*i*j, dot(axis, axis)) for j in axis] for i in axis]
    weights, lengths, rows = [], [], []
    for block, scale in enumerate((F(3, 5), F(4, 5))):
        for i, row in enumerate(orth):
            root = 1 + (3*i+block+offset) % 6
            lengths.append(root**2)
            weights.append((scale/root**2)**2)
            rows.append([x*root**2 for x in row])
    for i, x in enumerate(zip(*rows)):
        for j, y in enumerate(zip(*rows)):
            assert inner(weights, x, y) == int(i == j)
    for row, norm in zip(rows, lengths):
        assert dot(row, row) == norm**2
    return weights, lengths, rows


def gram(weight, lengths, rows, cutoff):
    # Coordinates of the Gram matrix after dividing by the square root
    # of the joint length. Its entries need only the length itself.
    size = range(len(rows[0]))
    matrix = [[sum(w*row[i]*row[j]/u for w, u, row in zip(weight, lengths, rows)
                   if u <= cutoff) for j in size] for i in size]
    hs2 = sum(dot(x, x) for x in matrix)
    assert hs2 <= sum(weight)
    return matrix


def check_gram():
    count = 0
    for r in range(1, 8):
        sig, us, left = frame(r, 0)
        tau, vs, right = frame(r, 2)
        kernel = [[dot(x, y) for y in right] for x in left]
        assert min(map(min, kernel)) >= 0
        assert sum(a*b*k*k for a, row in zip(sig, kernel)
                   for b, k in zip(tau, row)) == r
        for n in range(1, 7):
            f = gram(sig, us, left, n*n)
            g = gram(tau, vs, right, n*n)
            value = sum(a*b*k*k/(u*v) for a, u, row in zip(sig, us, kernel)
                        for b, v, k in zip(tau, vs, row) if max(u, v) <= n*n)
            assert value == sum(dot(x, y) for x, y in zip(f, g))
            assert value**2 <= sum(sig)*sum(tau)
            count += 1
    return count


def check_levels():
    count = 0
    for size in range(1, 11):
        # Diagonal examples with the exact layer-cake integrals,
        # including a contribution beyond the truncation threshold.
        lengths = [i*i for i in range(1, size+1)]
        sig = [F(1, u*u) for u in lengths]
        for threshold in range(size):
            levels = [u*u if u > threshold**2 else 0 for u in lengths]
            total = vertex = prev = 0
            for s in sorted(set(levels)):
                mass = sum(w for w, z in zip(sig, levels) if z >= s)
                total += (s-prev)*mass
                vertex += (s-prev)*2*mass
                prev = s
            assert total == dot(sig, levels) == size-threshold
            assert vertex <= 2*size
            count += 1
    return count


def check_partial_trace():
    medium = ((), (7,), (13,), (7, 13))
    large = (19, 31, 37, 43)
    lists = [m+s for m in medium for k in range(3) for s in combinations(large, k)
             if prod(m+s) < 50000]
    sig = [F(1, prod(v)) for v in lists]
    basis = []
    # Keep rational vectors and insert the inverse squared norms explicitly.
    for j in range(4):
        x = [F((prod(v)*(j+3)+len(v)) % (7+2*j)) for v in lists]
        for old, norm in basis:
            c = inner(sig, x, old)/norm
            x = [a-c*b for a, b in zip(x, old)]
        norm = inner(sig, x, x)
        assert norm > 0
        basis.append((x, norm))
    count = 0
    for k, j in ((1, 0), (2, 0), (2, 1)):
        tuples = [(m, s) for m in medium for s in product(large, repeat=k-1)]
        pi = [F(1, prod(m+s)) for m, s in tuples]
        mu = [F(1, p) for p in large]
        index = {v: i for i, v in enumerate(lists)}
        fibers = [[index.get(m+s[:j]+(p,)+s[j:]) for p in large] for m, s in tuples]
        indices = [i for row in fibers for i in row if i is not None]
        assert sorted(indices) == [i for i, v in enumerate(lists)
                                   if sum(p in large for p in v) == k]
        for r, row in enumerate(fibers):
            for s, i in enumerate(row):
                if i is not None:
                    assert pi[r]*mu[s] == sig[i]
        kernel = [[F(0) for _ in large] for _ in large]
        for x, norm in basis:
            for a, row in zip(pi, fibers):
                vals = [0 if i is None else x[i] for i in row]
                for u, y in enumerate(vals):
                    for v, z in enumerate(vals):
                        kernel[u][v] += a*y*z/norm
        trace = sum(m*kernel[i][i] for i, m in enumerate(mu))
        assert trace <= len(basis)
        for lam in product((1, -2), repeat=len(large)):
            quadratic = sum(a*b*mu[i]*mu[j]*kernel[i][j]
                            for i, a in enumerate(lam) for j, b in enumerate(lam))
            assert quadratic >= 0
            for style in range(3):
                g = [F(0) for v in lists]
                for r, row in enumerate(fibers):
                    beta = (1, (-1)**r, int(r % 3 == 0))[style]
                    for s, i in enumerate(row):
                        if i is not None:
                            g[i] = F(beta*lam[s], 2)
                norm_sq = sum(inner(sig, g, x)**2/norm for x, norm in basis)
                assert 4*norm_sq <= sum(pi)*quadratic
                count += 1
    return count


if __name__ == "__main__":
    print(check_gram(), "normalized Gram identities")
    print(check_levels(), "common superlevel integrals")
    print(check_partial_trace(), "weighted partial-trace inequalities")
