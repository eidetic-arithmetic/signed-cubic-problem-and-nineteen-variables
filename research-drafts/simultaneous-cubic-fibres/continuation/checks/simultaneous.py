"""Finite checks for Simultaneous-Cubic-Fibres.tex. Run with Python 3."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import isqrt


def primes(n):
    return [p for p in range(2, n + 1)
            if all(p % i for i in range(2, isqrt(p) + 1))]


def accepts(a, p):
    if not a:
        return True
    e = 0
    while a % p == 0:
        a //= p
        e += 1
    if p == 2:
        return e % 3 != 2
    if p == 3:
        return e % 3 == 1 or (e % 3 == 0 and a % 9 in (1, 2, 7, 8))
    return p % 3 == 2 or pow(2, (p - 1) // 3, p) == 1 or e % 3 == 0


def explicit():
    for p, depth in [(2, 9), (3, 6), (5, 3), (7, 3), (13, 2)]:
        q = p ** depth
        cubes = {i ** 3 % q for i in range(q)}
        residues = {(x - 2*y) % q for x in cubes for y in cubes}
        for a in range(q):
            # At 3 a unit after removing cubes needs two digits.
            pred = any(accepts(a + j*q, p) for j in range(3))
            assert (a in residues) == pred, (p, a)
    for n in range(-400, 401):
        t = 1 + 2*n**3
        a = -t*(t-1)*(t-2)//6
        assert a == -(n**3*(4*n**6-1)//3)
        assert (n == 0 or n % 9 in (1, 4, 5, 8)) == (
            accepts(a, 2) and accepts(a, 3))
        for p in primes_under_500[2:]:
            assert accepts(a, p), (n, p)
    print("Explicit selector: 801 parameters and five prime-power images OK")


def trace_identity():
    # A product of three linear factors is tested before passage to K.
    for x, y, z in product(range(-3, 4), repeat=3):
        T, E, N = x+y+z, x*y+y*z+x*z, x*y*z
        for u in (Q(-3, 2), Q(3, 4), Q(1, 3), Q(2, 3), Q(7, 8)):
            v = 1-u
            for w in (u, v):
                assert (x-w*T)*(y-w*T)*(z-w*T) == N+w*T*(u*v*T*T-E)
    print("Trace and both midpoint specializations OK")


def cubic_arithmetic():
    # theta^3 + theta^2 - 2 theta - 1 = 0, x=(1+3 theta)*theta^j
    # The starting element has trace zero and its norm is fixed.
    def times_theta(x):
        a, b, c = x
        return c, a+2*c, b-c

    def det(x, y, z):
        a, b, c = x
        d, e, f = y
        g, h, i = z
        return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

    def norm(x):
        y = times_theta(x)
        return det(x, y, times_theta(y))

    return times_theta, norm


def cyclic():
    times_theta, norm = cubic_arithmetic()
    x = (1, 3, 0)
    N = norm(x)
    u, v = Q(3, 7), Q(4, 7)
    counts = set()
    for j in range(100):
        a, b, c = x
        T = 3*a-b+5*c
        assert norm(x) == N
        t = 4*norm((a-u*T, b, c))/N
        assert t-1 == 3*norm((a-v*T, b, c))/N
        if j == 0:
            assert t == 4
        for p in primes_under_500:
            if p % 7 in (0, 1, 6) or 2*3*5*7*N % p == 0:
                continue
            assert (t*(t-1)).numerator % p != 0
        counts.add(t)
        x = times_theta(x)
    assert len(counts) >= 90
    print("Cyclic unit test: 100 powers,", len(counts), "distinct rational outputs")


def denominator():
    """An infinite midpoint progression via finite local data, section 9."""
    _, norm = cubic_arithmetic()
    A, B, ell = 1763, 1427, 23
    alpha = (41, 158, 7)
    a, b, c = alpha
    assert 3*a-b+5*c == 0
    assert A == 41*43 and 2*A-B == 2099
    assert 4*A-B == 3**2*5**4
    assert A-B == 2**4*3*7 and 2*A+B == 3*13*127
    assert norm(alpha) == 7*219463
    assert A % 8 == B % 8
    for p in (2, 3, 5, 7, 13, 41, 43, 127, B, 2099, 219463, ell):
        assert all(p % i for i in range(2, isqrt(p)+1))
        if p not in (B, ell):
            assert all(pow(p, i, ell) != 1 for i in (1, 2, 3))
    assert all(p % 7 in (1, 6) for p in (41, 43, 2099, B))
    roots = [i for i in range(B) if (i**3+i*i-2*i-1) % B == 0]
    assert roots == [810, 938, 1105]
    h = (B-1)//ell
    assert B-1 == ell*h and h % ell
    e = h*pow(h, -1, ell)
    r = [pow(i, 2*e, B) for i in roots]
    assert r == [1354, 1, 821]
    w = [v*(a+b*i+c*i*i) % B for i, v in zip(roots, r)]
    assert w == [732, 1240, 919] and (2*w[0]-sum(w)) % B == 0
    print("Midpoint denominator, primary orders and cancellation OK")


def pullback():
    _, norm = cubic_arithmetic()
    # Four evaluations suffice for equality of the two cubic polynomials.
    for z in range(4):
        assert norm((7*z-13, 6, 9)) == 343*(z**3-3*z)-49*13
        assert z**3-3*z+2 == (z-1)**2*(z+2)
    print("Three-triangle pullback OK")


def translations():
    squares = []
    for rows in product(permutations(range(3)), repeat=3):
        if not all(len(set(c)) == 3 for c in zip(*rows)):
            continue
        if all(rows[(i+1)%3][(j+1)%3] == (rows[i][j]+1)%3
               for i, j in product(range(3), repeat=2)):
            squares.append(sum(rows, ()))
    assert len(squares) == 3
    assert all(len(set(zip(f, g))) == 3 for f in squares for g in squares)
    print("Three equivariant Latin squares, no orthogonal pair OK")


def moments():
    for p in (5, 7, 11, 13, 17, 19, 23):
        for k in (1, 2, 3):
            sizes = [sum(all((d+i*n) % p for i in range(1, k+1))
                         for n in range(p)) for d in range(p)]
            assert sizes == [p-1]+[p-k]*(p-1)
            assert p*sum(s*s for s in sizes)-sum(sizes)**2 == (p-1)*(k-1)**2
    print("First and second local moments OK")


def richert():
    """Lower bounds for the distribution function and upper Darboux sum."""
    scale, h = 10**10, 10000
    prefix = [0]
    for i in range(50001):
        if i <= h:
            a = 157*i*i*scale//(1000*h*h)
        else:
            a = (3*prefix[i]-2*prefix[i-h])//i
        prefix.append(prefix[-1]+a)
    total = 0
    for i in range(1000, 8000, 5):
        j = (9990-i-5)*5
        lower = prefix[j+1]-prefix[j]
        assert lower > 0
        total += 10*scale**2*(8000-i)//(8000*i*lower)+1
    assert total == 27657989248 and total < 277*scale//100
    x = Q(4495, 1000)
    loss = Q(7,1)/(1-Q(7,2)/(x-2)**4)/(x+Q(1,2))**2 * (1/(2*(x-2)**2)+5/(6*(x-2)**3))
    assert loss < Q(5,100)
    assert Q(95,100)*Q(13,4) > Q(277,100)
    print("Richert integral upper bound", Q(total, scale), "and positive margin OK")


if __name__ == "__main__":
    primes_under_500 = primes(500)
    explicit()
    trace_identity()
    cyclic()
    moments()
    denominator()
    pullback()
    translations()
    richert()
