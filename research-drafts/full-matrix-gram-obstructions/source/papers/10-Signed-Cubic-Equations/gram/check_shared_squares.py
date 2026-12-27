"""Finite arithmetic checks for Shared-Squares.md. Python 3.10+, no dependencies."""
from itertools import product
from math import isqrt
from random import Random
from check_shadows import evaluate, four_squares

rng = Random(27122026)


def norm(v):
    return sum(x*x for x in v)


def translation():
    def good(x):
        x %= 512
        while x and x % 4 == 0:
            x //= 4
        return x % 8 in (1, 2, 3, 5, 6) and x != 0
    # A residue divisible by 256 has only one bit left: never certify it.
    table = [good(x) and x % 256 != 0 for x in range(512)]
    for c in product(range(8), repeat=4):
        if sum(c) <= 7:
            assert any(c[r] <= 3 and c[r-1] <= 1 for r in range(4))
    for m, parity in product(range(128), range(2)):
        failures = sum(not table[(4*(m-w)) % 512] for w in range(parity, 128, 2))
        assert failures <= 16
    masks = [sum(1 << t for t in range(512) if table[(x-t) % 512]) for x in range(512)]
    for _ in range(10000):
        mask = (1 << 512)-1
        for _ in range(7):
            mask &= masks[rng.randrange(512)]
        assert mask
    assert not any(all(table[(i-t) % 512] for i in range(8)) for t in range(512))
    for n in range(1024):
        assert n == norm(four_squares(n))
        v = list(four_squares(n))
        i, j = next((i, j) for i in range(4) for j in range(i) if (v[i]-v[j]) % 2 == 0)
        a, b = v.pop(i), v.pop(j)
        assert n == norm(v)+2*norm([(a+b)//2, (a-b)//2])
    print('Translations: all small class counts, 256 parity tests, 10000 tuples, 1024 norm changes')


def short(D):
    m = 1
    while m**4 < D:
        m *= 3
    a = isqrt(D)
    while not ((a*a-D) % 3 == 1 or (a*a-D) % 27 == 9):
        a += 1
    d = 0
    target = a*a-D
    div = 3 if target % 3 == 0 else 1
    level = 1
    while level < m:
        d = next(x for x in (d, d+level, d+2*level)
                 if (x*x-target//(div*div)) % (3*level) == 0)
        level *= 3
    d = (d*div) % m
    if (D-a*a+d*d) % 2 == 0:
        d += m
    r = (D-a*a+d*d)//m
    return a, (r+m)//2, (r-m)//2, d


def differences():
    for D in list(range(1, 20001))+[rng.getrandbits(256) or 1 for _ in range(500)]:
        a, b, c, d = short(D)
        assert a*a+b*b-c*c-d*d == D
        assert (c*c+d*d)**2 <= 1000000**2*D
    print('Short differences: 20500 exact identities')


def moving():
    count = 0
    for _ in range(1000):
        nz = lambda: rng.choice([-3, -2, -1, 1, 2, 3])
        u, c, Q, z, t0 = nz(), nz(), nz(), nz(), nz()
        b1, b2 = nz(), nz()
        F = (b1-b2)*(2*z+b1+b2)
        l, m = 2*nz()+1, 2*nz()+1
        P, C = F+l*m-Q*t0, u-c*t0
        lp = l+8*u*Q*10
        t1 = t0+80*u*m
        s1 = z+(1-(C+c*t1)//u)//4
        R = -2*c*lp
        # The sample pair has only three coordinates besides u. Choose a
        # starting z to make the e-only progression possible instead.
        adjust = u*u-s1
        z += adjust
        P += 2*adjust*(b1-b2)
        e = abs(R)*100
        k = e*e//R
        t = t1+8*u*lp*k
        X = m+8*u*Q*k
        x1, x2 = (X+lp)//2, (X-lp)//2
        v = [u, e, 0, 0]
        Y = [[a*b for a in v] for b in v]
        g1, _ = evaluate(v, Y, z+b1, [x1, 0, 0, 0])
        g2, _ = evaluate(v, Y, z+b2, [x2, 0, 0, 0])
        assert evaluate(v, Y, z, [0]*4)[1] == C+c*t
        assert g1-g2 == P+Q*t and g2 < 0
        count += 1
    print('Moving-height and private-factor lifts:', count)


def modes():
    # q(X,t) = X1^2 - X2*t. Four norm slots and two X slots in an 8-vector.
    for _ in range(5000):
        J = [rng.randint(-4, 4) for _ in range(8)]
        Q = rng.randint(-20, 20)
        if not any(J):
            continue
        k = next(i for i, v in enumerate(J) if v)
        slots = [(k+j) % 8 for j in range(8)]
        fixed = [J[i] for i in slots[:4]]
        X = [J[i] for i in slots[4:6]]
        A = X[0]**2
        D = norm(fixed)
        if Q >= A+1-D:
            p, n, sign = four_squares(Q-A-1+D), fixed, 1
        else:
            p, n, sign = fixed, four_squares(A-1+D-Q), -1
        assert Q == A + norm(p)-norm(n)+sign
    for t, x in product((-1, 1), range(-20, 21)):
        X = [t*x, t*x*x]
        assert X[0]**2-X[1]*t == 0 and t*X[0] == x
    for x, y, z in product(range(-6, 7), repeat=3):
        G = lambda l: 1234+(z+l)**2
        assert G(x+y)-G(x)-G(y)+G(0) == 2*x*y
    print('Selectors: 5000 guard samples, 82 signed lifts, 2197 polarizations')


def compose(x, y):
    out = [x[0]*a for a in y]
    for i, a in enumerate(x[1:]):
        bit = 1 << i
        for j, b in enumerate(y):
            sign = -1 if ((j & (bit-1)).bit_count()+bool(j & bit)) % 2 else 1
            out[j ^ bit] += sign*a*b
    return out


def compression():
    for k in range(1, 9):
        b = 1 << (k-1)
        for _ in range(60):
            d = rng.randint(k, 65)
            v = [rng.randint(-9, 9) for _ in range(d)]
            edges = {tuple(sorted(rng.sample(range(d), 2))) for _ in range(d)} if d > 1 else set()
            exposed = set()
            squares = []
            for i in range(0, d, k):
                A = range(i, min(d, i+k))
                for p in A:
                    squares.append(v[p]**4)
                    for q in range(p+1, A.stop):
                        exposed.add((p, q))
                        squares.append(2*(v[p]*v[q])**2)
                tail = []
                for q in range(A.stop, d):
                    if any((p, q) in edges for p in A):
                        for p in A:
                            exposed.add((p, q))
                            squares.append(2*(v[p]*v[q])**2)
                    else:
                        tail.append(v[q])
                for j in range(0, len(tail), b):
                    y = tail[j:j+b]
                    squares.extend(2*r*r for r in compose(v[i:i+k], y+[0]*(b-len(y))))
            assert edges <= exposed and sum(squares) == norm(v)**2
            assert len(squares) <= ((d+k-1)//k)*(k*(k+1)//2+b-1)+d*d//(2*k)+k*len(edges)
    print('Compressed tables: 480 exact weighted identities and support/count tests')


if __name__ == '__main__':
    translation()
    differences()
    moving()
    modes()
    compression()
