"""Exact finite checks for Sections 16–18. No height conjecture is tested."""

from itertools import product
from math import prod, lcm
from sympy import cyclotomic_poly, Poly, ZZ, discriminant, primerange, isprime, sqrt_mod, symbols
from sympy.ntheory.modular import crt

T = symbols("T")


def f3(f):
    return Poly(f, T, modulus=3)


def partitions():
    """Enumerate normalized factors f, g=f(-T), h in the two reductions."""
    one, t = f3(1), f3(T)
    total = first = joint = 0
    for v in range(3, 26, 2):
        d = 3 * v - 1
        target = one - t**d
        factors = target.factor_list()[1]
        pairs = []
        for a, mult in factors:
            assert mult == 1
            a *= int(a.nth(0))
            b = a.compose(-t)
            if a != b and a.all_coeffs() < b.all_coeffs():
                pairs.append((one, a, b))
        for choice in product(*pairs):
            if sum(p.degree() for p in choice) != v:
                continue
            f = prod(choice, start=one)
            # The actual cyclotomic subsets are stable under inversion.
            if f != int(f.LC()) * Poly.from_list(f.all_coeffs()[::-1], T, modulus=3):
                continue
            c = -int(f.nth(1))
            if c == 0:
                continue
            g = f.compose(-t)
            h = target.exquo(f * g)
            assert h.degree() == v - 1 and h.compose(-t) == h
            assert f.nth(v - 1) == -c * f.nth(v)
            total += 1
            if g - f != 2 * c * t * h:
                continue
            first += 1
            # Clear denominators in the second scale via logarithmic derivative.
            if f*g.diff() - g*f.diff() == 2*c*(f*g + t**2*h**2):
                joint += 1
    # A genuine cyclotomic partition of a much higher degree. Select the
    # odd orders 1, 5 and 1015, whose Mobius values sum to -1.
    f = prod((f3(cyclotomic_poly(m, T)) for m in [1, 5, 1015]), start=-one)
    g = f.compose(-t)
    h = (one-t**2030).exquo(f*g)
    assert f.degree() == 677 and h.degree() == 676
    assert f.nth(1) == 1 and f.nth(676) != 0
    assert g-f != -2*t*h
    total += 1
    # Independently test the derivative identity on every first-scale
    # solution of small degree, *before* imposing fgh = 1-T^d.
    trials = 0
    for v in (3, 5, 7):
        for middle in product([-1, 0, 1], repeat=v-3):
            f = Poly.from_list([1, -1, *middle, -1, 1], T, modulus=3)
            g = f.compose(-t)
            if f.gcd(g).degree():
                continue
            h = (g-f).exquo(2*t)
            trials += 1
            if f*g.diff()-g*f.diff() == 2*(f*g+t**2*h**2):
                assert f*g*h != one - t**(3*v-1)
    assert trials
    print("F3 partitions, first scale, both scales, separate derivative trials:",
          total, first, joint, trials)
    assert total > 0 and joint == 0


def local_checks():
    assert Poly(6*T**3 + T**2 + 1, T, domain=ZZ).is_irreducible
    assert f3(6*T**3 + T**2 + 1).is_irreducible
    assert discriminant(T**3 - 2, T) % 53
    assert Poly(1-3*T, T).resultant(Poly(T**3-2, T)) == -53
    for s in range(3, 50):
        assert ((1+2**(s-1))**2 - 1 - 2**s) % 2**(s+1) == 0
    for a, b in product(range(2), repeat=2):
        u = Poly(1 + a*T + b*T**2, T, modulus=2)
        assert (u**4).rem(Poly(T**3, T, modulus=2)).as_expr() == 1
    assert {53**2 * w**4 % 16 for w in range(1, 16, 2)} == {9}
    for k in range(1, 50):
        assert ((1-3*k) % 4 == 0) == (k % 4 == 3)
    a, b, r = symbols("a b r")
    square = Poly((T*(a+b*T**2))**2, T).rem(Poly(T**4-r, T))
    assert square.as_expr().expand() == ((a*a+r*b*b)*T**2 + 2*a*b*r).expand()
    print("Local identities at 2, 3, 53 and odd fourth-root norm checked")


def repeats():
    counts = [0, 0, 0]
    for p in range(2, 6):
        for A in range(2, 2100):
            L = 1
            while p**L <= A:
                L += 1
            for i in range(L):
                for d in range(1, L-i):
                    for g in range(1, L-i-d+1):
                        B = p**(i+d+g)
                        a = A//p**i % p**g
                        b = A//p**(i+d) % p**g
                        for sign, match in [(-1, a == b), (1, a+b == p**g-1)]:
                            if not match:
                                continue
                            v = p**d + sign
                            k = (v*A + B//2)//B
                            u = v*A - k*B
                            assert 0 < k <= 3*p**(L-g) and v <= 2*p**(L-g)
                            assert abs(u) <= p**(i+d)
                            if sign == -1:
                                assert abs(u) < p**(i+d)
                            counts[sign == 1] += 1
                            counts[2] += abs(u) == p**(i+d)
    assert min(counts) > 0
    print("Equal, complementary and endpoint digit checks:", *counts)


def endpoint():
    # Rational critical root for X=(3n-1)^3 (n-2), mu=3, F=10.
    ell, power, p = 7, 6, 2
    m = ell**power
    h = int(crt([3, m], [-1, 5])[0])
    j = lcm(2, (ell-1)*ell**(power-1))
    n = (1+h*p**j)//3
    X = (3*n-1)**3*(n-2)
    b = (h*p**j)**3*m
    assert X % b == 0 and b**4 > 10**4 * X**3

    # Irrational critical roots of X=(n^2-2)^2. Use s=6, F=3.
    s = 6
    primes = [q for q in primerange(4*s*s, 500) if q % 8 in (1, 7)][:s]
    M = prod(primes)
    roots = [int(sqrt_mod(2, q)) for q in primes]
    residues = []
    for q, a in zip(primes, roots):
        k = (q+s//2)//s
        assert abs(k*s-q)*4*s < q
        residues.append(-2*a * pow(k*(M//q), -1, q) % q)
    p = int(crt(primes+[8], residues+[1])[0])
    while not isprime(p):
        p += 8*M
    B = p*M
    for lift in map(int, sqrt_mod(2, p, all_roots=True)):
        vals = []
        for i in range(s):
            choices = [-a for a in roots[:i]] + roots[i:]
            n = int(crt(primes+[p], choices+[lift])[0])
            assert (n*n-2) % B == 0
            if B <= s*n <= 3*B:
                vals.append(n)
                assert B**2 > 3*abs(n*n-2)
        assert vals
    print("Strict endpoints checked at rational and irrational roots, CRT prime", p)


if __name__ == "__main__":
    local_checks()
    partitions()
    repeats()
    endpoint()
