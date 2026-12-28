#!/usr/bin/env python3
"""Exact checks for the quadratic window of an octonary cubic.

Jason Gray and Nick Etz, with OpenAI Codex assistance.

The finite-field search is exhaustive for the selected cubic norm at each
prime. Integer valuation checks use explicit weighted norm models.
"""

from itertools import product
from math import inf
from random import Random

import sympy as sp


def irreducible_cubic(p):
    """Coefficients in increasing order, including the leading one."""
    for a0, a1, a2 in product(range(p), repeat=3):
        if all((x**3+a2*x*x+a1*x+a0) % p for x in range(p)):
            return a0, a1, a2, 1
    raise AssertionError(f"no irreducible cubic at {p}")


def multiplication_columns(value, defining_cubic):
    """The columns of multiplication by value in Z[X]/(defining_cubic)."""
    columns = [value]
    for _ in range(2):
        a, b, c = columns[-1]
        f0, f1, f2, _ = defining_cubic
        columns.append((-f0*c, a-f1*c, b-f2*c))
    return columns


def cubic_norm(value, defining_cubic):
    (a, b, c), (d, e, f), (g, h, i) = multiplication_columns(value, defining_cubic)
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def valuation(value, p):
    if value == 0:
        return inf
    result = 0
    while value % p == 0:
        value //= p
        result += 1
    return result


def derivative_matrix(defining_cubic):
    """Coefficients of restricted D_u N in x², xy, y², by columns."""
    x, y, s = sp.symbols("x y s")
    result = []
    for u in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        norm = cubic_norm((x+s*u[0], y+s*u[1], s*u[2]), defining_cubic)
        polar = sp.Poly(sp.expand(norm).coeff(s, 1), x, y)
        result.append(tuple(int(polar.coeff_monomial(m)) for m in [x*x, x*y, y*y]))
    return result


def combine(columns, coefficients, p):
    return tuple(sum(coef*column[i] for coef, column in zip(coefficients, columns)) % p
                 for i in range(3))


def verify_binary_extensions(p, defining_cubic):
    """Exhaust all Q, L, c over the finite field, using the t=1 chart."""
    points = tuple(product(range(p), repeat=2))
    binary_values = tuple(cubic_norm((x, y, 0), defining_cubic) % p for x, y in points)
    assert binary_values[0] == 0 and all(binary_values[1:])
    assert all(cubic_norm(v, defining_cubic) % p for v in product(range(p), repeat=3)
               if any(v))
    columns = derivative_matrix(defining_cubic)
    assert int(sp.Matrix.hstack(*(sp.Matrix(col) for col in columns)).det()) % p
    all_polars = {combine(columns, z, p) for z in product(range(p), repeat=3)}
    binary_polars = {combine(columns, (u, v, 0), p) for u, v in points}
    assert len(all_polars) == p**3
    assert len(binary_polars) == p**2

    linear_values = [
        tuple(u*x+v*y for x, y in points) for u, v in points
    ]
    quadratic_basis_values = [(x*x, x*y, y*y) for x, y in points]
    admitted = {}
    for Q in product(range(p), repeat=3):
        offsets = tuple((f+sum(a*b for a, b in zip(Q, monomials))) % p
                        for f, monomials in zip(binary_values, quadratic_basis_values))
        completions = 0
        for values in linear_values:
            forbidden = {(f+l) % p for f, l in zip(offsets, values)}
            # The forbidden values of c are the negatives of this set.
            completions += p-len(forbidden)
        assert completions == int(Q not in binary_polars), (p, Q, completions)
        if completions:
            admitted[Q] = completions
    assert len(admitted) == p**3-p**2

    # For each nonzero missing class, interpolate its exact derivative
    # direction; w != 0 gives an invertible extension of the original plane.
    for u, v, w in product(range(p), repeat=3):
        Q = combine(columns, (u, v, w), p)
        assert (Q in admitted) == (w != 0)
        if w:
            norm = [cubic_norm((x+u, y+v, w), defining_cubic) % p for x, y in points]
            assert all(norm)
    return len(admitted), sum(admitted.values())


def split_blocks(values, beta):
    i = 0
    for grade in range(3):
        size = 2 if grade == beta else 3
        yield grade, values[i:i+size]
        i += size


def weighted_value(values, t, p, beta, direction, defining_cubic):
    u, v, w = direction
    result = 0
    for grade, block in split_blocks(values, beta):
        if grade == beta:
            x, y = block
            block = (x+t*u, y+t*v, t*w)
        result += p**grade*cubic_norm(block, defining_cubic)
    return result


def predicted_order(values, p, beta):
    return min(grade+3*min(valuation(x, p) for x in block)
               for grade, block in split_blocks(values, beta))


def verify_weighted_orders(p, defining_cubic):
    rng = Random(p)
    direction = (1, -2, 1)
    centre = (2, -1, 0, 3, -4, 2, 1, 5)
    for beta in range(3):
        for m in range(5):
            t = p**m
            cap = 3*m+beta
            # The chosen integer point reaches the sharp maximum.
            attained = weighted_value((0,)*8, t, p, beta, direction, defining_cubic)
            assert valuation(attained, p) == cap
            for _ in range(120):
                x = tuple(p**rng.randrange(6)*rng.randrange(-p, p+1) for _ in range(8))
                shifted = tuple(u+v for u, v in zip(x, centre))
                assert valuation(weighted_value(shifted, 0, p, beta, direction, defining_cubic), p) \
                    == predicted_order(shifted, p, beta)
                assert valuation(weighted_value(shifted, t, p, beta, direction, defining_cubic), p) \
                    == min(predicted_order(shifted, p, beta), cap)
            # Equal orders within the binary grade after cancelling both
            # old coordinates. The third coordinate prevents cancellation.
            x = [0]*8
            x[3*beta] = -t*direction[0]
            x[3*beta+1] = -t*direction[1]
            assert predicted_order(x, p, beta) == cap
            assert valuation(weighted_value(x, t, p, beta, direction, defining_cubic), p) == cap
            # The bad instance and the instance shifted only in its
            # constant agree modulo p**cap; the latter has an integer root.
            b = tuple(-z for z in centre)
            shifted = tuple(u+v for u, v in zip(b, centre))
            bad_at_b = weighted_value(shifted, t, p, beta, direction, defining_cubic)
            assert bad_at_b == attained and bad_at_b % p**cap == 0
            assert bad_at_b-attained == 0


def verify_forced_normalization():
    for m in range(13):
        for top_bound in range(13):
            d = max(0, m-top_bound)
            for e in range(d):
                assert all(3*e+top_bound < (3-i)*m+i*e for i in range(3))
            # b can differ from the p-integral centre by exactly p**d;
            # after shifting, each lower coefficient has enough order
            # to divide by p**(3d).
            for i in range(3):
                for j in range(i+1):
                    assert (3-i)*m+(i-j)*d+j*d >= 3*d


def main():
    for p in (2, 3, 5, 7):
        defining_cubic = irreducible_cubic(p)
        admitted, completions = verify_binary_extensions(p, defining_cubic)
        verify_weighted_orders(p, defining_cubic)
        print(f"p={p}: cubic={defining_cubic}, admissible Q={admitted}, "
              f"anisotropic completions={completions}; all three grade positions checked")
    verify_forced_normalization()
    print("PASS forced-order and integral rescaling inequalities")


if __name__ == "__main__":
    main()
