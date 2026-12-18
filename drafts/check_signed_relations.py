#!/usr/bin/env python3
"""Exact algebra, finite regression examples and rank budgets for signed cubics.

Run with Python 3 and SymPy. The analytic and local-to-global theorems used in
the manuscript are external mathematical inputs. This checks their numerical
hypotheses as quoted, algebraic identities and the indicated finite examples.
"""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import comb, isqrt

import sympy as sp


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def check_unit_and_orthant():
    # These are *all* units, so this finite test checks the complete unit step.
    units = (-1, 1)
    allowed = [(a, b) for a, b in product(units, repeat=2)
               if a * b == 1 and (a - 1) % 3 == 0]
    require(allowed == [(1, 1)], "integer unit filter")

    x, y, a, b, c = sp.symbols("x y a b c")
    three_squares = sum((2 * w + 1)**2 for w in (a, b, c))
    constraint = 8 * y + 3 - three_squares
    cubic = (3 * x + 1) * (1 + constraint) - 1
    require(sp.Poly(cubic, x, y, a, b, c).total_degree() == 3, "orthant degree")
    require(sp.expand(cubic.subs(x, 0) - constraint) == 0, "orthant slice")
    residues = {i**2 % 8 for i in range(8)}
    patterns = {values for values in product(residues, repeat=3)
                if sum(values) % 8 == 3}
    require(patterns == {(1, 1, 1)}, "three squares parity")

    limit = 2048
    odd = range(1, isqrt(8 * limit + 3) + 1, 2)
    represented = {sum(s*s for s in triple) for triple in
                   combinations_with_replacement(odd, 3)}
    require(all(8 * n + 3 in represented for n in range(limit + 1)),
            "three squares witnesses")
    print(f"Orthant: complete unit and parity checks, three-square witnesses for 0..{limit}.")


def check_quartic_hypograph():
    u, z, a, b, c, d = sp.symbols("u z a b c d")
    cubic = a**2 - 2 * u**2 * a + b**2 + c**2 + d**2 + z
    squares = (a-u**2)**2 + b**2 + c**2 + d**2
    require(sp.expand(cubic - (squares + z - u**4)) == 0, "fourth-power completion")
    require(sp.Poly(cubic, u, z, a, b, c, d).total_degree() == 3, "hypograph degree")
    require(cubic.subs({a: u**2, b: 0, c: 0, d: 0, z: u**4}) == 0,
            "upper boundary witness")

    limit = 512
    pairs = {}
    for first, second in combinations_with_replacement(range(isqrt(limit) + 1), 2):
        pairs[first**2 + second**2] = (first, second)
    for distance in range(limit + 1):
        part = next((s for s in pairs if distance - s in pairs), None)
        require(part is not None, f"missing four-square decomposition of {distance}")
        first, second = pairs[part]
        third, fourth = pairs[distance-part]
        for base in (-101, 0, 37):
            w1 = first + base**2
            level = base**4 - distance
            require(w1**2 - 2*base**2*w1 + second**2 + third**2 + fourth**2
                    + level == 0, "incorrect integral hypograph witness")
    print(f"Hypograph: exact square completion, boundary identity and witnesses at distances 0..{limit}.")


def check_weight_tables():
    # (i,j,k) refers to X^i Y^j W^k. At Y=X^4 the visible monomial weight is i+4j.
    cubic = [(i, j, k) for i, j, k in product(range(4), repeat=3) if i+j+k <= 3]
    visible = [(i, j) for i, j, k in cubic if k == 0]
    weights = {i+4*j for i, j in visible}
    require(len(cubic) == 20 and len(weights) == len(visible) == 10, "cubic weights")
    quartic = defaultdict(set)
    for i, j in product(range(5), repeat=2):
        if i+j <= 4:
            quartic[i+4*j].add((i, j))
    require({w: terms for w, terms in quartic.items() if len(terms) > 1}
            == {4: {(4, 0), (0, 1)}}, "quartic collisions")

    # Above d=12 the intervals [kd,kd+4(3-k)] for different k are disjoint.
    require(all(4*(3-k) < 13 for k in range(3)), "upper weight cutoff")
    groups = {}
    for degree in range(1, 13):
        by_weight = defaultdict(set)
        for i, j, k in cubic:
            by_weight[i+4*j+degree*k].add((i, j, k))
        groups.update({(degree, w): terms for w, terms in by_weight.items() if len(terms) >= 3})
    require(set(groups) == {(1, 2), (1, 3), (1, 6), (2, 4), (2, 6),
                            (4, 8), (4, 9), (4, 12)}, "weighted cubic groups")
    require(groups[2,4] == {(0,0,2), (0,1,0), (2,0,1)}
            and groups[2,6] == {(0,0,3), (0,1,1), (2,1,0)}, "d=2 ternary groups")
    for (degree, weight), terms in groups.items():
        if degree == 1:
            require(len({j for _, j, _ in terms}) == 1, "d=1 common output power")
        if degree == 4:
            require(len({j+k for _, j, k in terms}) == 1, "d=4 ordinary homogeneity")

    # Witness degree d>8 rules out highest W-exponent 2 or 3:
    # at d=9 its minimum degree exceeds all competing maxima, and the gap
    # increases with d. A linear-in-W equation then has visible coefficient
    # of weight at most 12-d < 4, hence independent of Y.
    for top in (2, 3):
        for lower in range(top):
            require(9*(top-lower) > 4*(3-lower), "highest witness-power dominance")
    require(all(j == 0 for i, j in visible if i+4*j <= 3), "linear coefficient weights")
    reduced_degrees = [d for d in range(2, 9) if d != 4]  # Y=X^4 removes the degree-4 term.
    require(reduced_degrees == [2, 3, 5, 6, 7, 8], "quartic section degree list")
    print("Weights: all cubic and quartic collisions, high-degree cutoff and section degrees verified.")


def check_low_h_ranks():
    active = 17
    rows = []
    for bases in (1, 2, 3):
        fibres = active - bases
        quadratic_bases = comb(bases+1, 2)
        slope_three_limit = bases + 3 + bases - 1 + quadratic_bases
        normal = min(fibres - 2*s - (bases-1)*(s//2) - quadratic_bases for s in (0,1))
        rows.append((slope_three_limit, normal, fibres-bases))
    require(rows == [(5, 13, 15), (9, 10, 13), (14, 6, 11)], "low-h rank arithmetic")
    require(max(row[0] for row in rows) < active, "generic active rank at least four")
    require(min(row[2] for row in rows) - 2 == 9, "semidefinite exceptional restriction")

    # A rational rank-nine remainder with seven free directions and one
    # linear condition. Removing the slope radical leaves rank exactly five.
    slope = sp.diag(*([1]*15 + [0]))
    remainder = sp.diag(*([1]*9 + [0]*7))
    linear = sp.eye(16)[9,:]
    intersection = sp.Matrix.hstack(*remainder.col_join(linear).nullspace())
    restricted = intersection.T * slope * intersection
    require(slope.rank() == 15 and remainder.rank() == 9 and
            intersection.cols == 6 and restricted.rank() == 5, "Lorentzian free block")

    # Sharp conjugate-rank arithmetic in the active block at lambda = ±sqrt(2).
    # Seven symmetric blocks have one null direction at either conjugate.
    block = sp.Matrix([[1,1], [1,-1]])
    matrix = sp.diag(*([block]*7 + [sp.ones(1), sp.zeros(1)]))
    require((matrix-sp.sqrt(2)*slope).rank() == (matrix+sp.sqrt(2)*slope).rank() == 8,
            "nonrational active rank")
    require((15+1)//2 + 2 + 1 >= 10 and 17 >= 13, "complete sums rank floor")
    print("Low h: (slope upper, normal lower, active normal lower) =", rows,
          "; rational restricted rank 5, conjugate ranks 8 and 8.")


if __name__ == "__main__":
    check_unit_and_orthant()
    check_quartic_hypograph()
    check_weight_tables()
    check_low_h_ranks()
