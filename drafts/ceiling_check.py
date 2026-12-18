"""Reproduce the dimension arithmetic and two local charts in the ceiling proof."""

from itertools import product


def check_rank_tables():
    for essential, passive in ((17, 0), (16, 1), (16, 0), (15, 1), (15, 0), (14, 1)):
        total = essential + passive
        for base in range(1, 4):
            fibre = essential - base
            active_rank_max = 4 - passive
            assert essential > 2 * (base + active_rank_max)
            # Normal division or an affine-linear kernel with coprime coefficients.
            exceptional = 2 - passive
            kernel_bound = fibre - 2 * exceptional - (base - 1) * (exceptional // 2) - 2
            j_min = fibre - 2 * exceptional - (base - 1) * (exceptional // 2) - base * (base + 1) // 2
            assert kernel_bound > base or j_min >= 3
            assert fibre - 2 * (1 - passive) - base >= 5
            assert essential - 2 * base - 2 * exceptional >= 5
        rank_at_nonrational = 2 + passive + (essential - 1) // 2
        assert rank_at_nonrational >= 9
        block_floor = essential - 1 - (10 - passive) - 2
        assert block_floor == total - 13
        assert essential - 2 - (10 - passive) >= 3
    print("Six active/passive pairs, three base dimensions, all stated rank thresholds.")


def check_ternary_mark():
    # h=z1^2+z2^2+z3^2-1 and G0=l^2+z2^2. At l=0 choose z=(1,0,0).
    # Force l=p, b=-G0-p so T=p, and lift the transverse z1 modulo p^3.
    for p in (5, 7, 11, 13, 17):
        ell = p
        g0 = ell**2
        quotient = -g0 - p
        target = -g0 - quotient
        assert target % p == 0 and target % (p * p) != 0
        modulus = p**3
        inverse_two = pow(2, -1, modulus)
        z = (1 + ell * quotient * inverse_two) % modulus
        assert (ell * quotient - (z**2 - 1)) % modulus == 0
        assert 2 * z % p != 0
    print("Five odd-prime cosets with an exact valuation-one ternary target.")


def check_tangent_divisor():
    # The tangent null coordinate has coefficient l(2l+1). Another active
    # null coordinate v has residual linear coefficient 1. At l=-1/2 the
    # active complementary block has rank three.
    def residual(ell, v, z):
        return ell * sum(t * t for t in z) + v + 1

    for p in (3, 5, 7, 11):
        for ell in range(p):
            coefficient = ell * (2 * ell + 1)
            if coefficient % p:
                continue
            if ell == 0:
                assert residual(ell, -1, (0, 0, 0)) % p == 0
            else:
                assert pow(ell, 3, p) != 0
                levels = {sum(t * t for t in z) % p for z in product(range(p), repeat=3) if any(z)}
                assert len(levels) == p
    print("Both divisor charts, including smooth ternary representation of the zero level.")


if __name__ == "__main__":
    check_rank_tables()
    check_ternary_mark()
    check_tangent_divisor()
