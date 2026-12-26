"""Finite checks of the moment identity and the score minorant.

See relaxed-marginals.md. The analytic transfer uses the proof in affine-tails.md.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def verify_beta(alpha=F(1, 3), degree=24):
    # Coefficients of (sum_{j>=1} z^j/j)^k by ordered compositions.
    powers = [[F(1)] + [F(0)] * degree]
    for _ in range(degree):
        powers.append([
            sum((powers[-1][n-j]/j for j in range(1, n+1)), F(0))
            for n in range(degree+1)
        ])
    moment = F(1)
    for n in range(degree+1):
        if n:
            moment *= (n-1+alpha)/n
        assert moment == sum(alpha**k * powers[k][n]/factorial(k)
                             for k in range(n+1))
    assert 3*alpha == 1


def verify_scores():
    # Every label above y is in the lower band (y,beta] or above beta.
    # Since y>1/3, there are at most two. The lists include extra cases
    # that could be excluded by their total mass.
    for version_a in (False, True):
        for k in range(3):
            for labels in product("IST", repeat=k):
                for high in product((False, True), repeat=k):
                    psi = not any(
                        not h and (l == "I" or (version_a and l == "S"))
                        for l, h in zip(labels, high)
                    )
                    nt = sum(h and l == "T" for l, h in zip(labels, high))
                    ns = sum((version_a or h) and l == "S"
                             for l, h in zip(labels, high))
                    # Use only the exact z=1 term of the exponential.
                    score_floor = int(psi and (nt % 2 or not any(high)))
                    lower = (1-ns+comb(ns, 2)-comb(nt, 2)) * ("I" not in labels)
                    assert lower <= score_floor


if __name__ == "__main__":
    verify_beta()
    verify_scores()
    print("Beta moments through degree 24 and all score cases passed.")
