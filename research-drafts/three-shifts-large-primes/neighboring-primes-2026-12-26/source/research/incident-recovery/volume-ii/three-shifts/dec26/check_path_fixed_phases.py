"""Exact checks for path-fixed-phases.md. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def coding():
    primes = (7, 13, 19, 31)
    count = 0
    for v in product(range(-5, 6), repeat=len(primes)):
        total = sum(x * (1 << (p*p)) for p, x in zip(primes, v))
        assert (total == 0) == (not any(v))
        count += 1
    return count


def independent_copies():
    # Counts of prime powers in synthetic rows with either sign on the row.
    terms = [(1, (0, 0, 0)), (-1, (0, 0, 0)), (1, (0, 0, 0)),
             (1, (1, 1, 0)), (-1, (1, 0, 1)), (1, (1, 0, 0)),
             (-1, (0, 1, 1)), (1, (0, 0, 2))]
    polynomial = Counter()
    for sign, v in terms:
        polynomial[sum(t*(1 << (q*q)) for q, t in zip((7, 13, 19), v))] += sign
    atom = polynomial.pop(0)
    assert atom == sum(sign for sign, v in terms if not any(v))
    powers = {0: 1}
    nonempty = [(sign, v) for sign, v in terms if any(v)]
    tests = 0
    for r in range(1, 4):
        next_power = defaultdict(int)
        for x, cx in powers.items():
            for y, cy in polynomial.items():
                next_power[x+y] += cx*cy
        powers = next_power
        integral = sum(c*c for c in powers.values())
        exact = 0
        for rows in product(nonempty, repeat=2*r):
            signs, vectors = zip(*rows)
            if all(sum(col[:r]) == sum(col[r:]) for col in zip(*vectors)):
                assert all(sum(v > 0 for v in col) != 1 for col in zip(*vectors))
                exact += prod(signs)
            tests += 1
        assert exact == integral
    return tests


def tilt():
    count = 0
    for n in (2, 4, 6):
        for a in (1, 2, 3):
            probs = (F(3, 7), F(3, 13))
            weights = {v: prod(p if flag else 1-p for p, flag in zip(probs, v))
                       for v in product((0, 1), repeat=2)}
            by_coverage = Counter()
            for sets in product(weights, repeat=n):
                if all(sum(col) != 1 for col in zip(*sets)):
                    by_coverage[sum(any(v) for v in sets)] += prod(weights[s] for s in sets)
            rhs = prod((1-p)**n * (1+sum(comb(n, j)*(a*p/(1-p))**j
                                            for j in range(2, n+1))) for p in probs)
            for b in range(n+1):
                assert sum(m for k, m in by_coverage.items() if k >= n-b)*a**(n-b) <= rhs
                count += 1
    return count


def means():
    count = 0
    for n, e, ep in product(range(1, 11), range(7), range(7)):
        for a, b, c in product((-1, 1), repeat=3):
            mu = F(n*a+e*b, n+e)
            mup = F(n*a+ep*c, n+ep)
            assert n*abs(mu-mup) <= 2*(e+ep)
            count += 1
    return count


if __name__ == "__main__":
    print(coding(), "integer frequency identities")
    print(independent_copies(), "tuples in signed integrated powers")
    print(tilt(), "coverage tilt inequalities")
    print(means(), "conditional mean comparisons")
