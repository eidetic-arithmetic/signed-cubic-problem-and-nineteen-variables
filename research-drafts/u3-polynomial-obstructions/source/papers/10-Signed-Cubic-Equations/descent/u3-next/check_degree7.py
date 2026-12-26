"""Exact identities for the (7,3,9) obstruction. Requires python-flint."""
from flint import fmpq_mpoly_ctx

ring = fmpq_mpoly_ctx.get(("U", "V", "z", "w", "h"))
U, V, z, w, h = ring.gens()
zero, one = ring.constant(0), ring.constant(1)


def mul(A, B):
    out = [zero] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                if b:
                    out[i+j] = out[i+j] + a*b
    return out


def add(A, B, shift=0, c=1):
    out = A.copy() + [zero] * max(0, len(B)+shift-len(A))
    for j, b in enumerate(B):
        out[j+shift] = out[j+shift] + c*b
    return out


def equations(q_chart, r_chart):
    q, B = (one, U) if q_chart else (zero, one)
    r, C = (h, h*V) if r_chart else (zero, h)
    Y = [one, zero, q, r]
    Y2 = mul(Y, Y)
    Y3 = mul(Y, Y2)
    W = add(add(Y3, Y2, 3, C), Y, 6, w)
    X = [one]

    def defect():
        A = add(W, X, 2, B)
        return add(mul(Y, mul(A, A)), mul(X, mul(X, X)), 0, -1)

    for i in range(1, 8):
        X.append(defect()[i]/3)
    W = add(W, [-defect()[9]/2], 9)
    E = defect()
    L = E[12]
    E = add(E, Y3, 12, -L)
    a = -E[14]
    E = add(E, X, 14, a)
    b = E[21]
    E[21] = 27*b**2 - 974**2*a**3
    assert all(not E[i] for i in (*range(8), 9, 12, 14))

    def even(P, index):
        # Divide by h in odd weights and replace h^2 by z.
        assert all(k[4] % 2 == index % 2 and k[2] == 0
                   for k, c in P.terms())
        return ring.from_dict({(k[0], k[1], k[4]//2, k[3], 0): c
                               for k, c in P.terms()})

    return ({i: even(E[i], i if i != 21 else 42) for i in (8,11,15,18,21)},
            even(L, 12))


def strip(P, H):
    """On H nonzero we can divide by every common factor with H."""
    if not H:
        return one
    while P and not (G := P.gcd(H)).is_constant():
        P = P // G
    return P


def check_chart(q_chart, r_chart):
    E, L = equations(q_chart, r_chart)
    rows = []
    for i in (8, 11):
        F = E[i]
        a, b, c = F.derivative('w'), F.derivative('z'), F.subs({'w':0, 'z':0})
        assert F == a*w + b*z + c
        rows.append((a,b,c))
    (a,b,c), (d,e,f) = rows
    M, Z, W = a*e-b*d, c*d-a*f, b*f-c*e
    print("chart", q_chart, r_chart)
    if not q_chart and not r_chart:
        assert not M and Z == -2*one/243
        return
    if q_chart and r_chart:
        assert M == 2*U*(3*U+V+5)*(V+2)**2/81
        assert Z.subs({'U':0}) == 2*(2*V+7)/243
        assert Z.subs({'V':-2}) == 2*(U-1)**2*(U+1)**3/81
        assert Z.compose(U,-3*U-5,z,w,h) == 2*(U-1)*(U+1)**5/81
    else:
        assert M.gcd(Z).is_constant()

    # First work on the open where M is nonzero.
    def subst(F):
        degree = max((k[2]+k[3] for k, c in F.terms()), default=0)
        return sum((c*U**k[0]*V**k[1]*Z**k[2]*W**k[3]*M**(degree-k[2]-k[3])
                    for k, c in F.terms()), zero)

    H = M*Z*subst(L)
    F, G, K = [strip(subst(E[i]), H) for i in (15,18,21)]
    if not q_chart or not r_chart:
        assert F.gcd(G).gcd(K) == one
        return
    assert [P.degrees()[:2] for P in (F,G,K)] == [(5,4),(9,6),(26,17)]
    common = F.resultant(G,1).gcd(F.resultant(K,1))
    assert common == U**2*(U-1)**12*(U+1)**36
    assert strip(common, H) == one

    # M = Z = 0 leaves these four pairs. The second coordinate is doubled.
    for m, k in [(0,-7), (1,-4), (-1,-4), (1,-16)]:
        def specialize(P):
            return P.compose(m*one,k*one/2,z,w,h)
        P = specialize(E[8])
        H = z*specialize(L)
        if not P:
            assert specialize(E[15]) == -2*specialize(L)
            test = strip(specialize(E[15]), H)
        else:
            slope = P.derivative('w')
            assert slope and slope.is_constant()
            w0 = w - P//slope
            H = H.compose(U,V,z,w0,h)
            common = zero
            for i in (15,18,21):
                G = specialize(E[i]).compose(U,V,z,w0,h)
                common = common.gcd(G)
            test = strip(common,H)
        assert test and test.is_constant()


for q_chart in (False, True):
    for r_chart in (False, True):
        check_chart(q_chart, r_chart)
print("No (7,3,9) polynomial image")
