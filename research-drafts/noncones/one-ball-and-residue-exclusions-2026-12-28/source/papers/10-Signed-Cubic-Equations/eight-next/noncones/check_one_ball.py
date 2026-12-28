#!/usr/bin/env python3
"""Check the affine shear and the boundary of the anisotropic coefficient ball.

Jason Gray and Nick Etz, with OpenAI Codex assistance.

Run from this directory or by path from the repository root.
"""

from fractions import Fraction
from random import Random

from check_quadratic_window import (irreducible_cubic, predicted_order, split_blocks,
                                    valuation, weighted_value)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def rational_order(value, p):
    value = Fraction(value)
    return valuation(value.numerator, p) - valuation(value.denominator, p)


def verify(p, beta):
    polynomial = irreducible_cubic(p)
    direction = (1, -2, 1)
    centre = (1, -2, 3, -4, 5, -6, 7, 1)
    scale = p**3
    inverse_scale = Fraction(1, scale)
    origin = (0,) * len(centre)
    grades = [grade for grade, block in split_blocks(origin, beta) for _ in block]
    thresholds = [(2*beta + grade)//3 + 1 for grade in grades]

    def norm(x, s):
        return weighted_value(x, s, p, beta, direction, polynomial)

    def raw_coefficients(linear, constant):
        raw_linear = tuple(scale**2*u for u in linear)
        return raw_linear, scale**3*constant - dot(raw_linear, centre)

    def raw_value(x, t, raw_linear, raw_constant):
        return (norm(tuple(v-t*b for v, b in zip(x, centre)), scale*t)
                + t**2*dot(raw_linear, x) + t**3*raw_constant)

    def lift_point(x):
        return tuple(b+scale*v for b, v in zip(centre, x))

    linear = tuple(p**k*(1 if i % 2 == 0 else -1) for i, k in enumerate(thresholds))
    constant = p**(beta+1)
    raw_linear, raw_constant = raw_coefficients(linear, constant)

    # This is the nontrivial shear of the coefficient congruence: the
    # uncentered constant fails the test that the centered constant passes.
    simple_linear = (p**thresholds[0],) + (0,)*(len(centre)-1)
    simple_raw_linear, simple_raw_constant = raw_coefficients(simple_linear, constant)
    assert valuation(simple_raw_constant, p) < 9+beta+1
    assert valuation(simple_raw_constant + dot(simple_raw_linear, centre), p) == 9+beta+1

    rng = Random(100*p + beta)
    for _ in range(72):
        x = tuple(rng.randrange(-p, p+1)*p**rng.randrange(5) for _ in centre)
        s = rng.choice((-2, -1, 1, 2))*p**rng.randrange(4)
        sheared = tuple(v+s*inverse_scale*b for v, b in zip(x, centre))
        normalized = norm(x, s) + s**2*dot(linear, x) + s**3*constant
        assert raw_value(sheared, inverse_scale*s, raw_linear, raw_constant) == normalized
        assert rational_order(normalized, p) == min(predicted_order(x, p, beta),
                                                     3*valuation(s, p)+beta)

    # Each coefficient boundary admits a perturbation with an exact root
    # while all other normalized differences vanish.
    for i, (grade, threshold) in enumerate(zip(grades, thresholds)):
        k = max(range(-1, 2), key=lambda n: min(3*n+grade, beta)-n)
        x = tuple(Fraction(p)**k if i == j else 0 for j in range(len(centre)))
        delta = -norm(x, 1)/x[i]
        assert delta.denominator == 1
        assert rational_order(delta, p) == threshold-1
        boundary_linear = tuple(delta if i == j else 0 for j in range(len(centre)))
        boundary_raw = raw_coefficients(boundary_linear, 0)
        b = lift_point(x)
        assert all(Fraction(v).denominator == 1 for v in b)
        assert raw_value(b, 1, *boundary_raw) == 0

    boundary_constant = -norm(origin, 1)
    assert valuation(boundary_constant, p) == beta
    assert raw_value(centre, 1, *raw_coefficients(origin, boundary_constant)) == 0


if __name__ == "__main__":
    for p in (2, 3, 5):
        for beta in range(3):
            verify(p, beta)
        print(f"p={p}: 216 affine shear and order checks, 27 exact boundary roots")
