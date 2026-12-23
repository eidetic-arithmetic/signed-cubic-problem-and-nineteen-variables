#!/usr/bin/env python3
"""Exact fixtures for the boundary/stabilizer finite-precision argument.

This is not an implementation or formal verification of the general
semialgebraic algorithm.  It checks the arithmetic and recursive cylinder
mechanisms on independent rational and algebraic examples.
"""
from fractions import Fraction as Q
from math import floor, ceil

import sympy as sp


def rational_kernel(polynomial, moving, parameters=(), algebraic_symbol=None):
    """Q-constant stabilizer of examples polynomial in the listed generators.

    algebraic_symbol=(s, minimal_polynomial) expands an algebraic coefficient
    field in its power basis.  The test cases use a quadratic extension.
    """
    v = sp.symbols(f"v0:{len(moving)}")
    directional = sp.expand(sum(a * sp.diff(polynomial, y)
                                for a, y in zip(v, moving)))
    if algebraic_symbol is not None:
        s, minimal = algebraic_symbol
        directional = sp.rem(directional, minimal, s)
        generators = tuple(moving) + tuple(parameters) + (s,)
    else:
        generators = tuple(moving) + tuple(parameters)
    equations = sp.Poly(directional, *generators).coeffs()
    matrix, rhs = sp.linear_eq_to_matrix(equations, v)
    assert rhs == sp.zeros(rhs.rows, 1)
    return matrix.nullspace()


def periodize_intervals(intervals, m, r):
    """Exact periodization at residue r of signed half-open intervals."""
    out = 0
    for lo, hi, weight in intervals:
        # lo <= r + a/m < hi, so ceil(m*(lo-r)) <= a < m*(hi-r).
        lower = ceil(m * (lo - r))
        upper = ceil(m * (hi - r))
        out += weight * (upper - lower)
    return out


def all_residue_chambers(intervals, m):
    h = Q(1, m)
    breaks = {Q(0), h}
    for lo, hi, _ in intervals:
        for endpoint in (lo, hi):
            r = endpoint - floor(endpoint / h) * h
            breaks.add(r)
    b = sorted(breaks)
    return [(left + right) / 2 for left, right in zip(b, b[1:])]


def zero_periodization(intervals, m):
    return all(periodize_intervals(intervals, m, r) == 0
               for r in all_residue_chambers(intervals, m))


def main():
    x, y, z, u, a = sp.symbols("x y z u a")
    paraboloid = x*x + y*y - z
    cylinder = x*x + y*y - 1
    assert rational_kernel(paraboloid, (x, y, z)) == []
    assert rational_kernel(cylinder, (x, y, z)) == [sp.Matrix([0, 0, 1])]
    # Each individual sloping line has a real stabilizer; generically the
    # parameter family has no nonzero Q-constant stabilizer.
    assert rational_kernel(y-u*x, (x, y), (u,)) == []
    # The two branches of y^2=u can meet a rational translate only on an
    # exceptional parameter locus depending on that translate.  There is
    # no need for one algebraic exceptional locus for every rational shift.
    shift = sp.symbols("shift", nonzero=True)
    root_family = y*y-u
    assert sp.expand(root_family.subs(y, y+shift)-root_family) == 2*shift*y+shift**2
    assert root_family.subs({y: -shift/2, u: shift**2/4}) == 0
    # The algebraic stabilizer line is irrational and contains no rational
    # vector, so it must not be mistaken for a recursion direction.
    assert rational_kernel(x+a*y, (x, y), algebraic_symbol=(a, a*a-2)) == []

    tx, ty, tz = sp.symbols("tx ty tz")
    shifted_cylinder = (x-sp.Rational(1, 3))**2 + y*y - 1
    eqs = sp.Poly(sp.expand(shifted_cylinder.subs(
        {x: x+tx, y: y+ty, z: z+tz}, simultaneous=True)-cylinder),
        x, y, z).coeffs()
    translators = sp.solve(eqs, (tx, ty, tz), dict=True)
    assert translators == [{tx: sp.Rational(1, 3), ty: 0}]
    shifted_paraboloid = (x-sp.Rational(1, 2))**2 + y*y - (z-sp.Rational(1, 4))
    eqs = sp.Poly(sp.expand(shifted_paraboloid.subs(
        {x: x+tx, y: y+ty, z: z+tz}, simultaneous=True)-paraboloid),
        x, y, z).coeffs()
    translators = sp.solve(eqs, (tx, ty, tz), dict=True)
    assert translators == [{tx: sp.Rational(1, 2), ty: 0,
                            tz: sp.Rational(1, 4)}]

    # A primitive lattice stabilizer admits a unimodular split.  The
    # cylinder coordinate t = x-y is unchanged along v=(1,1,0).
    basis = sp.Matrix([[1, 0, 0], [1, 1, 0], [0, 0, 1]])
    assert basis.det() == 1
    old = basis * sp.Matrix([x, y, z])
    assert sp.expand(((x-y)**2 + z*z - 1).subs(
        {x: old[0], y: old[1], z: old[2]}, simultaneous=True)) == y*y+z*z-1

    # The cylinder side jump has a half-unit translation pair uniformly
    # over an algebraic endpoint function.  Exact rational fibers exercise
    # its lower-rank periodization independently of polynomial arithmetic.
    samples = [Q(i, 17) for i in range(-16, 17)]
    for parameter in samples:
        endpoint = parameter*parameter
        intervals = [(endpoint, endpoint+Q(1, 2), 1),
                     (endpoint+Q(1, 2), endpoint+1, -1)]
        assert zero_periodization(intervals, 2)
        assert not zero_periodization(intervals, 1)
        for m in (2, 4, 6, 12):
            assert zero_periodization(intervals, m)

    # A varying interval of length one has constant periodization even
    # when the endpoints' positions have no constant rational description.
    # Its derivative vanishes; the remaining constant must still be tested.
    for parameter in samples:
        endpoint = parameter*parameter
        single = [(endpoint, endpoint+1, 1)]
        for r in all_residue_chambers(single, 1):
            assert periodize_intervals(single, 1, r) == 1
        difference = single + [(Q(0), Q(1), -1)]
        assert zero_periodization(difference, 1)

    # An exceptional rational fiber can have a relation absent in the
    # parameter family: endpoint differences are u, not rational constants.
    exceptional = [(Q(0), Q(1, 3), 1), (Q(1, 3), Q(2, 3), -1)]
    assert zero_periodization(exceptional, 3)
    assert not zero_periodization(exceptional, 1)
    assert all(not zero_periodization(exceptional, 2**j) for j in range(8))

    print("PASS: rational stabilizers, affine translator cosets, unimodular "
          "cylinder split, parameterized jump cancellation, constant "
          "residual, and exceptional fibers")


if __name__ == "__main__":
    main()
