"""Finite checks for smooth-atom.md. No asymptotic estimate is tested here."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, prod
from random import Random


def transition(x, a):
    # A finite-order version of the transition, flat through order four at both ends.
    z = (x - (1 - 2 * a)) / a
    if z <= 0:
        return F(1)
    if z >= 1:
        return F(0)
    return 1 - 630 * sum((-1)**j * comb(4, j) * z**(5+j)/(5+j) for j in range(5))


def subsets(items):
    sums = [(F(0), 1)]
    for x in items:
        sums.extend([(s + x, -z) for s, z in sums])
    return sums


def differences():
    rng = Random(107)
    count = nonzero = empty = 0
    for _ in range(2400):
        a = F(rng.randint(3, 14), 100)
        r = rng.choice([1, 2, 3, 4])
        cuts = sorted(rng.sample(range(1, 1000), rng.randint(1, 9)))
        sizes = [F(x-y, 1000) for x, y in zip(cuts + [1000], [0] + cuts)]
        forbidden = sorted(x for x in sizes if rng.randrange(5))
        if not forbidden:
            continue
        take = min(r, sum(x <= a for x in forbidden))
        small, outside = forbidden[:take], forbidden[take:]
        value = sum(sign * transition(t, a) for t, sign in subsets(forbidden))
        grouped = 0
        for base, sign in subsets(outside):
            diff = sum(e * (transition(base + step, a) - (take == 0))
                       for step, e in subsets(small))
            if diff:
                assert base + sum(small) > 1-2*a
                assert sum(forbidden) - base - sum(small) < 2*a
                assert 1 - sum(forbidden) < 2*a
            # Bound by the sum of absolute coefficients of the derivative.
            bound = 1 if not take else sum(
                F(630 * comb(4, j) * factorial(4+j), factorial(5+j-take))
                for j in range(5))
            assert abs(diff) <= bound * prod(x/a for x in small)
            grouped += sign * diff
        assert value == grouped
        count += 1
        nonzero += bool(value)
        empty += bool(value and not small)
    assert empty and nonzero
    return count, nonzero, empty


def divisors(primes):
    out = [(1, 1)]
    for p in primes:
        out.extend([(d*p, -sign) for d, sign in out])
    return out


def crt_checks():
    # Artificial forbidden primes in a small interval. The theorem allows arbitrary
    # finite changes away from shift differences and the progression modulus.
    ps = (7, 13, 19, 31, 37)
    weights = [(d, s * transition(F(d.bit_length()-1, 15), F(1, 8)))
               for d, s in divisors(ps)]
    weights = [(d, s) for d, s in weights if s]
    X = 30000
    rows = [t for t in range(X+1, 2*X+1) if t % 108 == 3]
    total = sum(prod(sum(z for d, z in weights if (t-i) % d == 0)
                     for i in range(3)) for t in rows)
    main = err = F(0)
    num = 0
    for terms in product(weights, repeat=3):
        z = prod(w for _, w in terms)
        c, mod = 3, 108
        for i, (d, _) in enumerate(terms):
            if gcd(mod, d) != 1:
                break
            c += mod * (((i-c) * pow(mod, -1, d)) % d)
            mod *= d
        else:
            N = (2*X-c)//mod - (X-c)//mod
            assert abs(N-F(X, mod)) <= 1
            main += z * F(X, mod)
            err += z * (N-F(X, mod))
            num += 1
    assert main + err == total
    expected = F(0)
    for assignment in product((-1, 0, 1, 2), repeat=len(ps)):
        probability = prod(F(p-3 if j == -1 else 1, p) for p, j in zip(ps, assignment))
        factors = [prod(p for p, j in zip(ps, assignment) if j == i) for i in range(3)]
        expected += probability * prod(sum(z for d, z in weights if n % d == 0)
                                       for n in factors)
    assert expected * F(X, 108) == main
    return num, len(rows), 4**len(ps)


if __name__ == "__main__":
    print("size lists, nonzero, nonzero with empty selection", *differences())
    print("compatible prescriptions, rows, local configurations", *crt_checks())

