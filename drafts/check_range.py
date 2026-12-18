"""Certify the single-input Eisenstein classification for |c| <= 10,000.

The exclusion test uses the proved reciprocity obstruction. For all other
positive inputs find explicit cube roots and verify the integer equations.
Negative inputs follow by changing both y and w to their negatives.
"""
from math import isqrt


def factor(n):
    factors = {}
    p = 2
    while p <= isqrt(n):
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def excluded(c):
    factors = factor(c)
    if factors.get(2, 0) % 3 == 0:
        return False
    if any(e % 3 for p, e in factors.items() if p != 2):
        return False
    return not any(p % 3 == 1 and pow(2, (p - 1) // 3, p) != 1 for p in factors)


def verify(limit=10000, xmax=64):
    rejected = {c for c in range(1, limit + 1) if excluded(c)}
    pending = set(range(1, limit + 1)) - rejected
    witnesses = {}
    for x in range(xmax + 1):
        d = 27 * x * (x + 1) + 7
        roots = {pow(y, 3, d): y for y in range(d)}
        for c in sorted(pending):
            if c % d in roots:
                y = roots[c % d]
                w, remainder = divmod(y**3 - c, d)
                if remainder or w*d != y**3-c:
                    raise ArithmeticError((c, x, y, w))
                witnesses[c] = x, y, w
        pending.difference_update(witnesses)
    if pending:
        raise ValueError(f"Missing witnesses for {sorted(pending)}")
    print(f"{len(witnesses)} integer witnesses, {len(rejected)} reciprocity exclusions.")
    print(f"Largest first accepted x: {max(x for x, _, _ in witnesses.values())}")


if __name__ == "__main__":
    verify()
