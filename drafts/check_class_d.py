#!/usr/bin/env python3
"""Certify two Class D cubic tops by formal polynomial arithmetic over F2."""

from itertools import combinations, combinations_with_replacement, product

import sympy as sp


# A set bit selects the corresponding degree-three monomial, in the order
# of combinations_with_replacement(range(m), 3), starting at bit zero.
EXAMPLES = ((4, 60101, 15), (5, 14016022723, 155))
TERNARY = tuple(combinations_with_replacement(range(3), 3))


def field_product(a, b):
    """Multiply in F8 = F2[t]/(t^3+t+1), using the power basis."""
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 8:
            a ^= 0b1011
    return result


def cubic_coefficients(a, b, c):
    """Return formal ternary coefficients of the product of three linear forms."""
    coefficients = {monomial: 0 for monomial in TERNARY}
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            for k, ck in enumerate(c):
                monomial = tuple(sorted((i, j, k)))
                coefficients[monomial] ^= field_product(field_product(ai, bj), ck)
    values = tuple(coefficients[key] for key in TERNARY)
    assert set(values) <= {0, 1}
    return sum(coefficient << i for i, coefficient in enumerate(values))


def norm_masks():
    result = set()
    for a in product(range(8), repeat=3):
        b = tuple(field_product(t, t) for t in a)
        c = tuple(field_product(t, t) for t in b)
        result.add(cubic_coefficients(a, b, c))
    return result


def plane_bases(dimension):
    seen = set()
    for basis in combinations(range(1, 1 << dimension), 3):
        a, b, c = basis
        span = frozenset((a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c))
        if len(span) != 7 or 0 in span or span in seen:
            continue
        seen.add(span)
        yield basis


def check_example(dimension, mask, expected_count, norms):
    monomials = [m for i, m in enumerate(combinations_with_replacement(range(dimension), 3))
                 if (mask >> i) & 1]
    coordinates = sp.symbols(f'x:{dimension}')
    cubic = sum(coordinates[i]*coordinates[j]*coordinates[k] for i, j, k in monomials)
    u, v = sp.symbols('u v')
    line = (0, 0, u, v) if dimension == 4 else (u, 0, u, v, 0)
    expected = 0 if dimension == 4 else 2*u**3
    assert sp.expand(cubic.subs(dict(zip(coordinates, line))) - expected) == 0
    gradient = [cubic.diff(x) for x in coordinates]
    for x in coordinates:
        variables = [z for z in coordinates if z != x]
        basis = sp.groebner([f.subs(x, 1) for f in gradient], *variables,
                            modulus=2, order='grevlex')
        assert any(poly.as_expr() == 1 for poly in basis.polys), (dimension, x)

    count = 0
    for basis in plane_bases(dimension):
        linear = [tuple((v >> i) & 1 for v in basis) for i in range(dimension)]
        restriction = 0
        for i, j, k in monomials:
            restriction ^= cubic_coefficients(linear[i], linear[j], linear[k])
        assert restriction not in norms, (dimension, basis)
        count += 1
    assert count == expected_count
    print(f'e={dimension + 9}: smooth reduction on {dimension} charts; '
          f'{count} planes checked, zero norm restrictions; rational line verified.')


if __name__ == '__main__':
    norm_forms = norm_masks()
    assert len(norm_forms) == 30
    print('30 distinct ternary norm cubics over F2, including zero.')
    for example in EXAMPLES:
        check_example(*example, norm_forms)
