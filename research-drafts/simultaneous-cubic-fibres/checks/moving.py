"""Deterministic finite checks for Which primes really move? (Python 3)."""
from math import gcd, isqrt, prod


def factors(n):
    n = abs(n)
    assert n
    p = 2
    while p*p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        if exponent:
            yield p, exponent
        p = 3 if p == 2 else p+2
    if n != 1:
        yield n, 1


def inert(n, d):
    return [p for p, e in factors(n)
            if e % 2 and p > 2 and pow(d, (p-1)//2, p) == p-1]


def locally_represented(n, d, m):
    squares = {x*x % m for x in range(m)}
    return any((n+d*y2) % m in squares for y2 in squares)


def old(t):
    return 12*t*t + 5


def indefinite(t):
    return (12*t+5)*(12*t+17)


def smooth(t):
    return (4*t*t-1)*(36*t*t-1)


def check_norms():
    minima = [10**9]*3
    for t in range(-300, 301):
        a, b, c = old(t), indefinite(t), smooth(t)
        for x, y in [(0, 0), (1, -1), (-7, 2)]:
            X = x + 12*t*t
            assert X*X - 3*y*y - t*t*b == x*x-3*y*y+24*t*t*x-264*t**3-85*t*t
            assert X*X + y*y - c == x*x+y*y+24*t*t*x+40*t*t-1
        if t == 0:
            assert c == 1
            continue
        assert gcd(12*t+5, 12*t+17) == gcd(4*t*t-1, 36*t*t-1) == 1
        assert a % 3 == 2 and b % 3 == 1
        assert locally_represented(a, 3, 32)
        assert locally_represented(b, 3, 32)
        assert locally_represented(b, 3, 27)
        counts = len(inert(a, 3)), len(inert(b, 3)), len(inert(c, -1))
        minima = list(map(min, minima, counts))
    assert minima == [1, 2, 2]
    print("600 nonzero inputs: minimal counts of distinct obstructing inert primes", minima)
    print("First failed 3-power tests (t, first depth):")
    for j in range(5):
        for u in (1, -2, 5):
            t = 3**j*u
            n = t*t*old(t)
            assert locally_represented(n, 3, 3**(2*j))
            assert not locally_represented(n, 3, 3**(2*j+1))
        print(3**j, 2*j+1)
    # A polynomial pullback that destroys escape for the selected test.
    assert all(5 in inert(old(5*j), 3) for j in range(1, 41))


def check_escape():
    primes = [p for p in range(2, 102) if all(p % k for k in range(2, isqrt(p)+1))]
    print("Cutoff, old punctured parameter, indefinite CRT parameter, smooth parameter:")
    for cutoff in (5, 17, 37, 101):
        S = [p for p in primes if p <= cutoff]
        old_t = prod(p for p in S if p != 5)
        base = prod(p for p in S if p not in (5, 17))
        t = next(base*k for k in range(1, 86)
                 if base*k % 5 == 1 and base*k % 17 == 2)
        u = 2*prod(S)
        for p in S:
            assert old(old_t) % p and indefinite(t) % p and smooth(u) % p
            modulus = 32 if p == 2 else p*p
            # Test the unscaled target to avoid certifying only the singular zero.
            assert locally_represented(indefinite(t), 3, modulus)
            assert locally_represented(smooth(u), -1, modulus)
        assert not locally_represented(old_t**2*old(old_t), 3, 27)
        print(cutoff, old_t, t, u)


def check_bad_fibers():
    # 6(x^3-2y^3)+s(s-1)(s-2), with an accepted regular point at s=3.
    assert 6*(1-2)+3*2*1 == 0
    print("Three-line degenerations at s=0,1,2; failed smooth F_p points:")
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        smooth_values = {6*(2*y**3 - x**3) % p for x in range(p)
                         for y in range(p) if x or y}
        bad = [s for s in range(p) if s*(s-1)*(s-2) % p not in smooth_values]
        expected = [] if 2 in {x**3 % p for x in range(p)} else [0, 1, 2]
        assert bad == expected
        print(p, bad)
    # Triple-line branch with H=x^3+t*y^2+t^3, lambda=1.
    # F=x^3+(t-1)(y^2+t^2+1), accepted at (t,x,y)=(0,1,0).
    # At q use y=0, x=qZ, Z^3 = t^2+1 = 2 mod q.
    tested = []
    for q in (5, 11, 17, 23, 29):
        t = 1-q**3
        z = next(z for z in range(1, q) if (z**3-2) % q == 0)
        assert (z**3 - (t*t+1)) % q == 0 and (3*z*z) % q
        tested.append((q, z))
    print("Triple-line check (q, simple residue Z):", tested)


def check_cyclic():
    # theta = zeta_7 + zeta_7^{-1}, theta^3 = 1+2theta-theta^2.
    # Columns for multiplication by a+b theta+c theta^2.
    def norm(a, b, c):
        d, e, f = c, a+2*c, b-c
        g, h, i = b-c, 2*b-c, a-b+3*c
        return a*(e*i-f*h)-d*(b*i-c*h)+g*(b*f-c*e)
    assert norm(3, 0, 0) == 27
    for p in (2, 3, 5, 11, 13, 17, 19, 23, 29):
        zeros = sum(norm(a, b, c) % p == 0
                    for a in range(p) for b in range(p) for c in range(p))
        split = p % 7 in (1, 6)
        assert zeros == (p**3-(p-1)**3 if split else 1)
        if not split:
            # At t=1+p and w=0 mod p, the last term survives mod p^2.
            assert p*(1+p)**2 % (p*p) == p
    print("Cyclic cubic: multiplication norm and inert obstruction checked at 9 primes.")


def check_volume_i_transfer():
    for t in range(-300, 301):
        primes = [p for p, _ in factors(27*t*(t+1)+7)]
        assert all(p % 3 == 1 for p in primes)
        assert any(pow(2, (p-1)//3, p) != 1 for p in primes)
    print("Shared-modulus transfer: 601 inputs have a prime divisor where 2 is a noncube.")


if __name__ == "__main__":
    check_norms()
    check_escape()
    check_bad_fibers()
    check_cyclic()

    check_volume_i_transfer()
