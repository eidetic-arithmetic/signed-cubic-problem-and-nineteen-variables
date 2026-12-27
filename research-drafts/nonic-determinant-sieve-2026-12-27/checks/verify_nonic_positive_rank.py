"""Rank and affine-scale certificates for the primitive nonic identity Jacobian.

Run beside verify_nonic_identity_directions.py and its repository dependencies.
All computations use integer arithmetic, NumPy and SymPy. No external data
or computer algebra session is required.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
import numpy as np
import sympy as sp
from verify_nonic_identity_directions import equations, N, variables, matrix
from verify_nonic_kernel_pencils import B, e, f, u, z
from verify_nonic_prym import SEXTIC

@lru_cache(None)
def mons(dim, limit):
    """Return exponent vectors in dim variables of total degree at most limit."""
    if not dim:
        return [()]
    return [(a, *v) for a in range(limit + 1) for v in mons(dim - 1, limit - a)]

def rr_mod(v, p):
    """Reduce over the prime field; return nonzero RREF rows and their pivot columns."""
    v = v.copy() % p
    nr, nc = v.shape
    row = 0
    piv = []
    for j in range(nc):
        if row == nr:
            break
        pos = np.flatnonzero(v[row:, j])
        if not len(pos):
            continue
        r = row + pos[0]
        v[[row, r]] = v[[r, row]]
        v[row, j:] = v[row, j:] * pow(int(v[row, j]), -1, p) % p
        ids = np.flatnonzero(v[:, j])
        ids = ids[ids != row]
        v[ids, j:] = (v[ids, j:] - v[ids, j, None] * v[row, j:]) % p
        piv.append(j)
        row += 1
    return (v[:row], piv)

def translation(rows, cols, values, p):
    """Expand all ambient monomials at the marked points by the binomial formula."""
    ids = {m: i for i, m in enumerate(cols)}
    M = np.asarray(cols)
    V = np.zeros((len(rows), len(cols), values.shape[1]), dtype=np.int64)
    C = np.array([[comb(i, j) % p if i >= j else 0 for j in range(9)] for i in range(9)])
    for i, m in enumerate(rows):
        P = M - np.array(m)
        ix = np.flatnonzero((P >= 0).all(axis=1))
        ind = [ids[tuple(y)] for y in P[ix]]
        sc = np.prod(C[M[ix], np.array(m)], axis=1) % p
        V[i, ix] = values[ind] * sc[:, None] % p
    return V

def etale(p):
    """Construct multiplication and mark coordinates in the degree-nine residue algebra."""
    mm = sp.Poly(B.subs({u: 1, e: z, f: 2 * (N - 1) - (N - 2) * z ** 3}), z, modulus=p)
    assert mm.degree() == 9 and mm.gcd(mm.diff()).degree() == 0
    co = np.array([int(c) % p for c in mm.monic().all_coeffs()[1:][::-1]])
    red = list(np.eye(9, dtype=np.int64))
    for k in range(8):
        v = red[-1]
        red.append((np.r_[0, v[:8]] - v[8] * co) % p)
    mul = np.array(red)[np.arange(9)[:, None] + np.arange(9)]

    def times(a, b):
        return a @ (b @ mul) % p
    a, one = (red[1], red[0])
    b = (2 * (N - 1) * one + (2 - N) * red[3]) % p
    pt = [times(a, a), times(b, b), a, b, times(a, b)]
    return (mul, pt)

def poly_coefficients(forms, cols, p):
    """Convert the three homogeneous cubics to coefficient arrays on x = 1."""
    ids = {m: i for i, m in enumerate(cols)}
    Q = np.zeros((3, len(cols)), dtype=np.int64)
    for i, q in enumerate(forms):
        for m, v in q.terms():
            Q[i, ids[m[1:]]] = int(v) % p
    return Q

def ideal_rows(forms, cols, p):
    """Form the degree-eight part of the complete intersection ideal on x = 1."""
    ids = {m: i for i, m in enumerate(cols)}
    I = []
    for q in forms:
        for a in mons(5, 5):
            row = np.zeros(len(cols), dtype=np.int64)
            for m, v in q.terms():
                row[ids[tuple((x + y for x, y in zip(m[1:], a)))]] = int(v) % p
            I.append(row)
    return np.array(I)

def jet_block(rows, cols, values, mul, eq, max_order, p):
    """Reduce truncated Taylor expansions by all local multiples of the three equations."""
    size = values.shape[1]
    A = translation(rows, cols, values, p)
    G = np.einsum('im,vmk->ivk', eq, A) % p
    mult = np.einsum('ivk,kab->ivab', G, mul) % p
    ids = {m: i for i, m in enumerate(rows)}
    L = []
    for g in mult:
        for a in mons(5, max(map(sum, rows)) - max_order):
            l = np.zeros((size, len(rows), size), dtype=np.int64)
            for i, m in enumerate(rows):
                b = tuple((x + y for x, y in zip(m, a)))
                if b in ids:
                    l[:, ids[b], :] = g[i]
            L.extend(l.reshape(size, -1))
    L = np.array(L)
    A = A.transpose(0, 2, 1).reshape(len(rows) * size, -1)
    R, piv = rr_mod(L, p)
    pivot_set = set(piv)
    free = [j for j in range(A.shape[0]) if j not in pivot_set]
    assert len(free) == size * (66 if max_order == 2 else 36), len(free)
    return (A[free] - R[:, free].T @ A[piv]) % p

def unique_octic(forms, p, center=(1, 1, 1, 0, 0, 0)):
    """Compute the unique ambient class satisfying both sets of multiplicity conditions."""
    cols = mons(5, 8)
    eq = poly_coefficients(forms, cols, p)
    ideal = ideal_rows(forms, cols, p)
    _, piv = rr_mod(ideal, p)
    pivot_set = set(piv)
    free = [i for i in range(len(cols)) if i not in pivot_set]
    assert len(free) == 594
    mul, pt = etale(p)
    one = np.eye(9, dtype=np.int64)[0]
    vals = {}
    for m in sorted(cols, key=sum):
        i = next((k for k, x in enumerate(m) if x), None)
        if i is None:
            vals[m] = one
            continue
        a = list(m)
        a[i] -= 1
        vals[m] = vals[tuple(a)] @ (pt[i] @ mul) % p
    marks = jet_block(mons(5, 4), cols, np.array([vals[m] for m in cols]), mul, eq, 2, p)[:, free]
    assert center[0] == 1
    ol = np.array([[np.prod([pow(int(v), k, p) for v, k in zip(center[1:], m)]) % p] for m in cols])
    origin = jet_block(mons(5, 7), cols, ol, np.ones((1, 1, 1), dtype=np.int64), eq, 1, p)[:, free]
    allrows = np.vstack((marks, origin))
    R, piv = rr_mod(allrows, p)
    assert len(rr_mod(marks, p)[1]) == 558 and len(piv) == 593
    print(f'Prime {p}: 594 ambient classes, marked rank 558, combined rank 593.', flush=True)
    c = next((i for i in range(594) if i not in set(piv)))
    ans = np.zeros(1287, dtype=np.int64)
    ans[free[c]] = 1
    ans[np.array(free)[piv]] = -R[:, c] % p
    assert not any(allrows @ ans[free] % p)
    return [((8 - sum(m), *m), int(v)) for m, v in zip(cols, ans) if v]

def enumerate_points(forms, p):
    """Enumerate the projective complete intersection by elimination of z and interpolation in k."""
    triple = [(k, z) for k in range(4) for z in range(4 - k)]
    prefix = [(a, b, h, j) for a in range(4) for b in range(4 - a) for h in range(4 - a - b) for j in range(4 - a - b - h)]
    coef = np.zeros((len(prefix), 3, len(triple)), dtype=np.int32)
    for i, g in enumerate(forms):
        for (a, b, z, h, j, k), v in g.terms():
            coef[prefix.index((a, b, h, j)), i, triple.index((k, z))] = int(v) % p
            if i == 0 and z:
                assert z == 1 and k == 0
            if i == 0:
                assert k <= 2
    idx = lambda k, z: triple.index((k, z))

    def evaluate(C, k, z):
        q0 = ((C[..., idx(3, 0)] * k + C[..., idx(2, 0)]) % p * k + C[..., idx(1, 0)]) % p * k + C[..., idx(0, 0)]
        q1 = (C[..., idx(2, 1)] * k + C[..., idx(1, 1)]) % p * k + C[..., idx(0, 1)]
        q2 = C[..., idx(1, 2)] * k + C[..., idx(0, 2)]
        return (((C[..., idx(0, 3)] * z + q2) % p * z + q1) % p * z + q0) % p
    # Substituting the quadratic z(k) in the second cubic gives degree at most six.
    nodes = np.arange(7, dtype=np.int32)
    allk = np.arange(p, dtype=np.int32)
    L = []
    for n in nodes:
        row = np.ones(p, dtype=np.int32)
        for m in nodes:
            if n != m:
                row = row * (allk - m) % p * pow(int(n - m) % p, -1, p) % p
        L.append(row)
    L = np.asarray(L, dtype=np.int32)
    inv = np.array([0] + [pow(i, -1, p) for i in range(1, p)], dtype=np.int32)

    def test(P):
        xp, yp, hp, jp = P.T
        vs = [[col ** 0 % p, col, col ** 2 % p, col ** 3 % p] for col in P.T]
        V = np.array([vs[0][i] * vs[1][j] % p * vs[2][h] % p * vs[3][k] % p for i, j, h, k in prefix]).T
        C = (V @ coef.reshape(len(prefix), -1) % p).reshape(-1, 3, len(triple))
        lin = C[:, 0, idx(0, 1)]
        rows = np.flatnonzero(lin)

        def known_z(row, k):
            cf = C[row, 0]
            c = (cf[..., idx(2, 0)] * k + cf[..., idx(1, 0)]) % p * k + cf[..., idx(0, 0)]
            return -c * inv[lin[row]] % p
        sampled = known_z(rows[:, None], nodes)
        vals = evaluate(C[rows, 1][:, None, :], nodes, sampled)
        ir, k = np.nonzero(vals @ L % p == 0)
        row = rows[ir]
        z = known_z(row, k)
        collected = [(row, k, z)]
        rows = np.flatnonzero(lin == 0)
        if len(rows):
            v = evaluate(C[rows, 0][:, None, :], allk, 0)
            ir, k = np.nonzero(v == 0)
            row = rows[ir]
            if len(row):
                ir, z = np.nonzero(evaluate(C[row, 1][:, None, :], k[:, None], allk) == 0)
                collected.append((row[ir], k[ir], z))
        out = []
        for row, k, z in collected:
            assert not any(evaluate(C[row, 0], k, z)) and (not any(evaluate(C[row, 1], k, z)))
            good = evaluate(C[row, 2], k, z) == 0
            a = row[good]
            out.append(np.column_stack((xp[a], yp[a], z[good], hp[a], jp[a], k[good])))
        return np.vstack(out)
    out = []
    # Normalize the first nonzero coordinate in (x, y, h, j).
    for pos in range(4):
        tail = 3 - pos
        q = np.array(list(product(range(p), repeat=min(2, tail))), dtype=np.int32).reshape(p ** min(2, tail), min(2, tail))
        for pre in product(range(p), repeat=max(0, tail - 2)):
            for offset in range(0, len(q), 4096):
                g = q[offset:offset + 4096]
                P = np.zeros((len(g), 4), dtype=np.int32)
                P[:, pos] = 1
                for a, r in enumerate(pre):
                    P[:, pos + 1 + a] = r
                P[:, pos + 1 + len(pre):] = g
                out.append(test(P))
    # The remaining projective line has x = y = h = j = 0.
    for k, z in [(1, z) for z in range(p)] + [(0, 1)]:
        if all((evaluate(coef[0, i], k, z) == 0 for i in range(3))):
            out.append(np.array([[0, 0, z, 0, 0, k]]))
    return np.vstack(out)

def eval_polys(terms, P, p):
    """Evaluate a homogeneous form on a batch of finite-field representatives."""
    v = np.zeros(len(P), dtype=np.int64)
    # Reduce after each multiplication so eighth powers cannot overflow.
    powers = [np.ones_like(P, dtype=np.int64)]
    for degree in range(8):
        powers.append(powers[-1] * P % p)
    for exp, c in terms:
        w = c
        for i, k in enumerate(exp):
            if k:
                w = w * powers[k][:, i] % p
        v += w
    return v % p

def singular_points(forms, section, P, p):
    mats = []
    for poly in [[(m, int(c) % p) for m, c in g.terms()] for g in forms] + [section]:
        grad = []
        for j in range(6):
            ts = []
            for m, c in poly:
                if m[j]:
                    ex = list(m)
                    ex[j] -= 1
                    ts.append((ex, c * m[j] % p))
            grad.append(eval_polys(ts, P, p))
        mats.append(np.array(grad).T)
    M = np.array(mats).transpose(1, 0, 2)
    return {tuple(map(int, pt)) for pt, m in zip(P, M) if len(rr_mod(m, p)[1]) <= 3}

def check_singular(forms, section, p):
    """Test the homogeneous Jacobian rank at every finite-field point on the octic."""
    P = enumerate_points(forms, p)
    assert len(P) == 25505 and len(set(map(tuple, P))) == len(P)
    matrix_points = len(P)
    P = P[eval_polys(section, P, p) == 0]
    assert len(P) == 158
    points = singular_points(forms, section, P, p)
    ordinary = (1, 1, 1, 0, 0, 0)
    second = (1, 134, 128, 55, 92, 137)
    assert points == {ordinary, second}
    x, y, z, h, j, k = second
    determinant = (x * y * z - x * k * k - y * j * j - z * h * h + 2 * h * j * k) % p
    assert determinant == 41 and pow(determinant, (p - 1) // 3, p) == 104
    print(f'Prime {p}: {matrix_points} projective points, 158 octic zeros, two singular candidates.')
    return (ordinary, second)

def local_cone(point, S, forms, p, n):
    """Use two smooth parameters to reconstruct the leading binary form by interpolation."""
    c = next((i for i, a in enumerate(point) if a))
    axes = [i for i in range(6) if i != c]
    jac = sp.Matrix([[g.as_expr().diff(variables[v]).subs(dict(zip(variables, point))) % p for v in axes] for g in forms])
    dep = next((list(cs) for cs in combinations(range(5), 3) if int(jac[:, list(cs)].det()) % p))
    inv = np.array(jac[:, dep].inv_mod(p)).astype(int)
    free = [i for i in range(5) if i not in dep]
    pts = np.array(point)
    gs = [[(m, int(v) % p) for m, v in g.terms()] for g in forms]

    def seriesval(poly, A):
        cache = {(0, 0, 0, 0, 0, 0): np.r_[1, np.zeros(n, dtype=int)]}

        def mon(m):
            if m not in cache:
                i = next((i for i, v in enumerate(m) if v))
                a = list(m)
                a[i] -= 1
                cache[m] = np.convolve(mon(tuple(a)), A[i])[:n + 1] % p
            return cache[m]
        return sum((v * mon(m) for m, v in poly)) % p

    def along(v, w):
        A = np.zeros((6, n + 1), dtype=int)
        A[:, 0] = pts
        A[axes[free[0]], 1] = v
        A[axes[free[1]], 1] = w
        for j in range(1, n + 1):
            err = np.array([seriesval(g, A)[j] for g in gs])
            A[[axes[i] for i in dep], j] = -inv @ err % p
        assert all((not any(seriesval(g, A)) for g in gs))
        s = seriesval(S, A)
        assert not any(s[:n]), (point, s)
        return int(s[n])
    T = sp.symbols('s')
    values = [along(1, i) for i in range(n + 1)]
    V = sp.Matrix([[i ** j % p for j in range(n + 1)] for i in range(n + 1)])
    coeff = list(map(int, (V.inv_mod(p) * sp.Matrix(values)).applyfunc(lambda y: y % p)))
    assert coeff[-1] == along(0, 1)
    poly = sp.Poly(sum((val * T ** i for i, val in enumerate(coeff))), T, modulus=p)
    return (coeff, poly)

def check_boundary_orders(forms, section, points, p):
    """Check transverse determinant and intrinsic octic order two at every point of the joining line."""
    polynomials = [[(m, int(c) % p) for m, c in g.terms()] for g in forms] + [section]

    def deriv(poly, i):
        out = []
        for m, c in poly:
            if m[i]:
                n = list(m)
                n[i] -= 1
                out.append((tuple(n), c * m[i] % p))
        return out
    # Eliminate the dependent coordinates from the Hessian of the section.
    first = [[deriv(poly, i) for i in range(6)] for poly in polynomials]
    G = np.array([[eval_polys(col, points, p) for col in row] for row in first]).transpose(2, 0, 1)
    H = np.array([[[eval_polys(deriv(c, j), points, p) for j in range(6)] for c in row] for row in first]).transpose(3, 0, 1, 2)
    det_terms = [(m, int(c) % p) for m, c in sp.Poly(matrix.det(), *variables).terms()]
    det_grad = np.array([eval_polys(deriv(det_terms, i), points, p) for i in range(6)]).T
    for point, jac, hess, ddet in zip(points, G, H, det_grad):
        chart = next((i for i, a in enumerate(point) if a))
        axes = [i for i in range(6) if i != chart]
        J = jac[:3, axes]
        assert len(rr_mod(np.vstack([J, ddet[axes]]), p)[1]) == 4
        _, dep = rr_mod(J, p)
        assert len(dep) == 3
        dep = [axes[i] for i in dep]
        free = [i for i in axes if i not in dep]
        inv = np.array(sp.Matrix(jac[:3, dep]).inv_mod(p)).astype(np.int64)
        weights = jac[3, dep] @ inv % p
        assert not any((weights @ jac[:3, :] - jac[3, :]) % p)
        hres = (hess[3] - np.einsum('i,ijk->jk', weights, hess[:3])) % p
        basis = np.zeros((6, 2), dtype=np.int64)
        basis[free, :] = np.eye(2, dtype=np.int64)
        basis[dep, :] = -inv @ jac[:3, free] % p
        assert np.any(basis.T @ hres @ basis % p)


def check_second_center(forms):
    """Follow the moving octic through the origin and Q, including all denominator reductions."""
    p = 79
    points = enumerate_points(forms, p)
    assert len(points) == len(set(map(tuple, points))) == 6463
    det_terms = [(m, int(c) % p) for m, c in sp.Poly(matrix.det(), *variables).terms()]
    boundary = points[eval_polys(det_terms, points, p) == 0]
    assert len(boundary) == 80
    mark_b = 2*(N-1) - (N-2)*z**3
    marks = sp.Poly(B.subs({u: 1, e: z, f: mark_b}), z, modulus=p)
    factors = marks.factor_list()[1]
    assert sorted((q.degree(), n) for q, n in factors) == [(2, 1), (3, 1), (4, 1)]
    quadratic = next(q for q, n in factors if q.degree() == 2)
    mark = [1, z**2, mark_b**2, z, mark_b, z*mark_b]
    reduced = [sp.Poly(v, z, modulus=p).rem(quadratic) for v in mark]
    line = np.array([[int(poly.nth(i)) % p for poly in reduced] for i in range(2)])
    assert np.array_equal(rr_mod(line, p)[0], rr_mod(boundary, p)[0])
    orbit = [(1, 1, 1, 0, 0, 0), (1, 25, 25, 60, 46, 17), (1, 16, 31, 37, 31, 32)]
    for center, partner in zip(orbit, orbit[1:]):
        section = unique_octic(forms, p, center)
        zeros = points[eval_polys(section, points, p) == 0]
        ordinary = zeros[eval_polys(det_terms, zeros, p) != 0]
        assert (len(zeros), len(ordinary)) == (160, 80)
        assert singular_points(forms, section, ordinary, p) == {center, partner}
        _, cone = local_cone(center, section, forms, p, 8)
        assert cone.degree() == 8 and cone.is_sqf
        check_boundary_orders(forms, section, boundary, p)
    dets = [int(d) for d in eval_polys(det_terms, np.array(orbit), p)]
    assert dets == [1, 19, 55]
    assert [pow(d, 26, p) for d in dets] == [1, 55, 23]
    print('At 79 both moving sections have order two at all 80 points of the joining line.')
    print('The determinants of Q and -4Q are 19 and 55 at 79. Both are noncubes.')


def check_third_center(forms, points):
    """Test every possible reduction of the next rational partner, 21Q."""
    p = 349
    assert len(points) == len(set(map(tuple, points))) == 132145
    det_terms = [(m, int(c) % p) for m, c in sp.Poly(matrix.det(), *variables).terms()]
    assert np.all(eval_polys(det_terms, points, p))
    origin = (1, 1, 1, 0, 0, 0)
    first = (1, 317, 334, 259, 171, 227)
    second = (1, 20, 216, 319, 249, 273)
    third = {(1, 43, 322, 130, 224, 176), (1, 164, 126, 344, 258, 187),
             (1, 282, 221, 279, 161, 166)}
    for center, other, count in [(origin, {first}, 380), (first, {second}, 380),
                                 (second, third, 1130)]:
        section = unique_octic(forms, p, center)
        zeros = points[eval_polys(section, points, p) == 0]
        assert len(zeros) == count
        assert singular_points(forms, section, zeros, p) == other | {center}
        _, cone = local_cone(center, section, forms, p, 8)
        assert cone.degree() == 8 and cone.is_sqf
    determinants = [int(d) for d in eval_polys(det_terms, np.array(sorted(third)), p)]
    assert determinants == [188, 77, 334] and [pow(d, 116, p) for d in determinants] == [122, 226, 226]
    print('All three candidate reductions of 21Q have noncube determinant modulo 349.')


def check_real_curve_and_incidence():
    """Check the real obstruction and the marked incidences used by the self-map proof."""
    sextic = sp.Poly.from_list(SEXTIC, z, domain=sp.ZZ)
    assert sextic.degree() == 6 and sextic.LC() < 0
    assert sextic.is_sqf and sextic.count_roots(-sp.oo, sp.oo) == 0
    marks = set(range(9))
    joining = [frozenset(pair) for pair in combinations(marks, 2)]
    omitted = [frozenset(marks - {i}) for i in marks]
    incidence = joining + omitted
    assert len(set(incidence)) == 45 > 2**4
    for pair in joining:
        assert sum(pair <= site for site in incidence) == 8
    rows = []
    for j, meeting in enumerate(incidence):
        for i in meeting:
            row = np.zeros(54, dtype=np.int64)
            row[i] = row[9 + j] = 1
            rows.append(row)
    constraints = np.array(rows)
    assert constraints.shape == (144, 54)
    assert len(rr_mod(constraints, 3)[1]) == 53
    determinant_orders = np.array([2] * 9 + [1] * 45)
    assert not np.any((constraints @ determinant_orders) % 3)
    print('The 144 boundary incidence conditions have rank 53 over F3.')
    print('The sextic has no real point. The 45 distinct incidence sets determine 45 fixed sites.')


def verify():
    """Recompute all finite certificates from the two archived ternary cubics."""
    check_real_curve_and_incidence()
    forms = equations()
    unique_octic(forms, 11)
    unique_octic(forms, 43)
    p = 163
    section = unique_octic(forms, p)
    ordinary, second = check_singular(forms, section, p)
    coeff, poly = local_cone(ordinary, section, forms, p, 8)
    assert coeff == [101, 65, 11, 101, 46, 145, 22, 118, 80]
    assert sorted(((q.degree(), v) for q, v in poly.factor_list()[1])) == [(2, 1), (6, 1)]
    coeff, poly = local_cone(second, section, forms, p, 2)
    assert coeff == [137, 11, 98] and poly.is_irreducible
    print('The octic has no rational tangent direction at the identity modulo 163; 41 is a noncube.')
    check_second_center(forms)
    check_third_center(forms, enumerate_points(forms, 349))
if __name__ == '__main__':
    verify()
