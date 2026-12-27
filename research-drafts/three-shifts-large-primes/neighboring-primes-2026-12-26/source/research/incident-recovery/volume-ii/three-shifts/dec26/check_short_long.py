"""Finite identities for short-long.md. All coefficients are evaluated exactly."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def factors(n):
    out = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            power = 1
            while n % p == 0:
                n //= p
                power *= p
            out.append((p, power))
        p += 1
    if n > 1:
        out.append((n, n))
    return out


def unitary_trials():
    count = 0
    for n in range(1, 701):
        slots = factors(n)
        m = len(slots)
        subsets = list(product([0, 1], repeat=m))
        ds = [prod(v for (_, v), bit in zip(slots, s) if bit) for s in subsets]
        assert len(set(ds)) == 2**m and all(gcd(d, n//d) == 1 for d in ds)
        for labels in subsets:
            weights = [-2 if bit else -1 for bit in labels]
            values = dict.fromkeys(ds, 0)
            for d, s in zip(ds, subsets):
                for e, u in zip(ds, subsets):
                    if d*e > n:
                        continue
                    k = prod(w if i != j else 2 for w, i, j in zip(weights, s, u))
                    values[d] += k
                    if d*e < n:
                        values[n//e] += k
            # Each coefficient is scaled throughout by 2^m.
            assert set(values.values()) == {int(not any(labels))}
            count += len(ds)
    return count


def ordinary_trials():
    count = 0
    for m in range(11):
        def inert(u):
            return [2, -2, 1][abs(u)] if abs(u) <= 2 else 0
        v = [sum(inert(a-b) for b in range(m+1)) for a in range(m+1)]
        if m:
            assert sum(v) == sum(a*t for a, t in enumerate(v)) == 0
            assert sum(map(abs, v)) <= 4
        if m == 1:
            assert v == [0, 0]
        for a in range(m+1):
            def k(b):
                return 2 if b == 0 else -int(abs(b) == 1)
            assert sum(k(a-b) for b in range(m+1)) == (a == 0) + (a == m)

            for b in range(m+1):
                assert k(a-b) == k((m-b)-(m-a))
                assert inert(a-b) == inert((m-b)-(m-a))
                count += 1
    return count


def derivative_trials():
    count = 0
    for slots in [(2,), (3, 5), (2, 3, 11), (2, 3, 5, 17), (3, 7, 11, 13, 17)]:
        subsets = list(product([0, 1], repeat=len(slots)))
        ds = [prod(v for v, b in zip(slots, s) if b) for s in subsets]
        n = prod(slots)
        for signs in subsets[1:]:
            eta = [(-1)**sum(i*j for i, j in zip(s, signs)) for s in subsets]
            for x in sorted(ds)[:-1]:
                # Work off divisors and compare each logarithmic coefficient.
                a = F(2*x+1, 2)
                b = n/a
                for r in range(len(slots)):
                    value = sum(e*f*(1-s[r]-t[r])
                                for d, e, s in zip(ds, eta, subsets) if d < a
                                for h, f, t in zip(ds, eta, subsets) if h < b)
                    goal = 0
                    if sum(signs) == 1 and signs[r]:
                        goal = 2**(len(slots)-1)*sum(b/slots[r] < d < b and d % slots[r]
                                                       != 0 for d in ds)
                    assert value == goal
                    count += 1
    return count


if __name__ == '__main__':
    print(f'{unitary_trials()} unitary marker coefficients, '
          f'{ordinary_trials()} prime-power entries, '
          f'{derivative_trials()} derivative coefficients passed.')
