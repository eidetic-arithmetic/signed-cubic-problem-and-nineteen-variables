#!/usr/bin/env python3
"""An independent integer-only certificate for the fifth cubic's x=-686 fibre.

Uses no external packages. Quadratic form composition is recomputed through
two-dimensional ideal lattices, using extended gcd and determinant gcds.
The accompanying paper supplies class field theory and the Brauer interpretation.
"""
import itertools
import json
import math

D = -115304
RAD = 28826
N = 322828858
P = 14674039
A = 2059
B = 686
ONE = (1, 0, RAD)
G = (5, 4, 5766)
E2 = (2, 0, 14413)
E7 = (7, 0, 4118)


def require(test, message):
    if not test:
        raise AssertionError(message)


def egcd(a, b):
    r0, r1, s0, s1, t0, t1 = a, b, 1, 0, 0, 1
    while r1:
        q = r0 // r1
        r0, r1 = r1, r0-q*r1
        s0, s1 = s1, s0-q*s1
        t0, t1 = t1, t0-q*t1
    if r0 < 0:
        r0, s0, t0 = -r0, -s0, -t0
    return r0, s0, t0


def reduce_form(form):
    a, b, c = form
    require(a > 0 and b*b-4*a*c == D, "positive definite discriminant")
    while True:
        q = (a-b)//(2*a)
        b, c = b+2*q*a, c+q*b+q*q*a
        if a > c:
            a, b, c = c, -b, a
            continue
        if a == c and b < 0:
            b = -b
        require(-a < b <= a <= c, "canonical reduced inequalities")
        return a, b, c


def product(f, g):
    """Multiply (a, -b/2+sqrt(-RAD)) as integral ideals."""
    a, b, c = f
    aa, bb, cc = g
    require(b % 2 == bb % 2 == 0, "even discriminant middle coefficients")
    r, rr = -b//2, -bb//2
    columns = [(a*aa, 0), (a*rr, a), (aa*r, aa), (r*rr-RAD, r+rr)]
    vertical, horizontal = 0, 0
    for x, y in columns:
        new_vertical, s, t = egcd(vertical, y)
        horizontal = s*horizontal+t*x
        vertical = new_vertical
    index = 0
    for (x, y), (xx, yy) in itertools.combinations(columns, 2):
        index = math.gcd(index, x*yy-xx*y)
    require(vertical > 0 and index > 0 and index % vertical == 0,
            "ideal product rank and determinant gcd")
    h = index//vertical
    horizontal %= h
    require(h % vertical == horizontal % vertical == 0,
            "primitive ideal normalization")
    leading, root = h//vertical, horizontal//vertical
    require((root*root+RAD) % leading == 0, "integral norm coefficient")
    result = (leading, -2*root, (root*root+RAD)//leading)
    require(math.gcd(*result) == 1, "primitive product form")
    return reduce_form(result)


def reduced_forms():
    forms = []
    for a in range(1, math.isqrt((-D)//3)+1):
        for b in range(-a, a+1):
            if (b*b-D) % (4*a):
                continue
            c = (b*b-D)//(4*a)
            if a > c or math.gcd(a, math.gcd(b, c)) != 1:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            forms.append((a, b, c))
    require(all(reduce_form(f) == f for f in forms), "canonical enumeration")
    return sorted(forms)


def is_prime(n):
    if n < 2:
        return False
    return all(n % d for d in range(2, math.isqrt(n)+1))


def square_root_at_p(a, p):
    require(p % 4 == 3, "root exponent assumption")
    r = pow(a % p, (p+1)//4, p)
    require(r*r % p == a % p, "prime square root")
    return r


def crt(residues, moduli):
    modulus = math.prod(moduli)
    return sum(r*(modulus//m)*pow(modulus//m, -1, m)
               for r, m in zip(residues, moduli)) % modulus


def valuation(n, p):
    require(n != 0, "nonzero valuation input")
    count = 0
    while n % p == 0:
        count, n = count+1, n//p
    return count


def main():
    require(A == 29*71 and B == 2*7**3 and RAD == 2*7*29*71,
            "coefficient factorization")
    require(all(is_prime(p) for p in [2, 7, 11, 29, 71, P]),
            "prime factors by complete trial division")
    require(N == 686**3+2 == 2*11*P, "squarefree target factorization")
    require(D == -4*RAD and RAD % 4 == 2, "fundamental discriminant")
    require(49*RAD == A*B, "exact norm polynomial identity")
    forms = reduced_forms()
    require(len(forms) == 240, "class number")
    require(product(E2, E2) == product(E7, E7) == ONE,
            "two ambiguous generators")
    powers = [ONE]
    for _ in range(60):
        powers.append(product(powers[-1], G))
    require(powers[-1] == ONE and len(set(powers[:-1])) == 60,
            "cyclic generator has exact order sixty")
    coordinates = {}
    for k in range(60):
        for e in range(2):
            for f in range(2):
                form = powers[k]
                if e:
                    form = product(form, E2)
                if f:
                    form = product(form, E7)
                require(form not in coordinates, "unique direct product coordinates")
                coordinates[form] = (k, e, f)
    require(set(coordinates) == set(forms), "all reduced classes accounted for")
    generators = [(G, (1, 0, 0)), (E2, (0, 1, 0)), (E7, (0, 0, 1))]
    for form in forms:
        k, e, f = coordinates[form]
        for gen, (dk, de, df) in generators:
            expected = ((k+dk) % 60, (e+de) % 2, (f+df) % 2)
            require(coordinates[product(form, gen)] == expected,
                    "generator transition and character homomorphism")
    character = lambda form: coordinates[reduce_form(form)][0] % 5
    ideal_I = reduce_form((A, 0, 14))
    require(product(ideal_I, ideal_I) == ONE and character(ideal_I) == 0,
            "required ideal class has trivial quintic character")
    r11 = square_root_at_p(-RAD, 11)
    rq = square_root_at_p(-RAD, P)
    roots = sorted(crt([0, s, t], [2, 11, P])
                   for s in [r11, (-r11) % 11]
                   for t in [rq, (-rq) % P])
    require(len(set(roots)) == 4, "four and only four norm ideals")
    candidate_data = []
    for root in roots:
        require((root*root+RAD) % N == 0, "norm ideal root")
        form = reduce_form((N, 2*root, (root*root+RAD)//N))
        candidate_data.append({"root": root, "reduced_form": list(form),
                               "coordinates": list(coordinates[form]),
                               "character": character(form)})
    require({row["character"] for row in candidate_data} == {1, 2, 3, 4},
            "all norm candidates fail the quintic character")
    prime_data = []
    for p, r in [(11, r11), (P, rq)]:
        form = reduce_form((p, 2*r, (r*r+RAD)//p))
        prime_data.append({"prime": p, "square_root_minus_RAD": r,
                           "reduced_form": list(form),
                           "coordinates": list(coordinates[form]),
                           "character": character(form)})
    sums = sorted({(s*prime_data[0]["character"]+
                    t*prime_data[1]["character"]) % 5
                   for s in [-1, 1] for t in [-1, 1]})
    require(sums == [1, 2, 3, 4], "complete possible invariant sum numerators")
    # Pin the signs in the two local-coordinate evaluation formulas.
    require((-7*4*pow(A, -1, 11)) % 11 == (-3) % 11,
            "eleven-adic vanishing branch")
    require((-7*rq*pow(A, -1, P)) % P == 532026,
            "large-prime vanishing branch")
    require(prime_data[0]["character"] == 3 and prime_data[1]["character"] == 1,
            "orientation of the Artin character")
    local = {}
    for p in [7, 29, 71]:
        witness = next((y, z) for y in range(p) for z in range(p)
                       if (A*y*y+B*z*z-N) % p == 0
                       and ((2*A*y) % p or (2*B*z) % p))
        local[str(p)] = list(witness)
    for p in [11, P]:
        r = square_root_at_p(-B*pow(A, -1, p), p)
        require((A*r*r+B) % p == 0 and 2*A*r % p,
                "simple local isotropic vector")
        local[str(p)] = [r, 1]
    residual = A*2**2+B*9**2-N
    require(valuation(residual, 2) > 2*valuation(2*A*2, 2),
            "two-adic Hensel inequality")
    bound = math.isqrt(N//A)
    require(bound == 395, "positive definite exhaustive bound")
    for coeff in [B, 14]:
        solutions = []
        for y in range(bound+1):
            rest = N-A*y*y
            if rest >= 0 and rest % coeff == 0:
                square = rest//coeff
                if math.isqrt(square)**2 == square:
                    solutions.append((y, math.isqrt(square)))
        require(not solutions, "independent bounded nonrepresentation")
    output = {
        "scope": "exact arithmetic; class field and Brauer proofs are in the paper",
        "field": {"radicand": -RAD, "discriminant": D},
        "class_group": {"order": 240, "invariant_factors": [2, 2, 60],
                        "generators": [list(G), list(E2), list(E7)],
                        "generator_orders": [60, 2, 2],
                        "character": "first direct-product coordinate modulo 5",
                        "table": [{"form": list(f), "coordinates": list(coordinates[f]),
                                   "character": character(f)} for f in forms]},
        "fibre": {"x": -686, "a": A, "b": B, "target": N,
                  "target_prime_factors": [2, 11, P],
                  "required_ideal_form": list(ideal_I),
                  "required_ideal_coordinates": list(coordinates[ideal_I]),
                  "required_ideal_character": 0,
                  "norm_candidates": candidate_data},
        "local": {"odd_prime_witnesses": local, "two_adic_seed": [2, 9],
                  "two_adic_error_valuation": valuation(residual, 2),
                  "two_adic_derivative_valuation": valuation(4*A, 2),
                  "all_other_odd_primes": "unimodular binary form representing a unit",
                  "real": "positive definite form, positive target"},
        "brauer": {"order": 5, "nonzero_places": prime_data,
                   "coordinate_evaluation": {
                       "11": "y=+3*z gives 2/5; y=-3*z gives -2/5",
                       str(P): "y=+532026*z gives 1/5; y=-532026*z gives -1/5",
                       "other_places": "0"},
                   "possible_sum_numerators_mod_five": sums,
                   "constant_classes_have_sum_zero": True},
        "independent_exhaustion": {"y_absolute_bound": bound,
                                   "original_solutions": [],
                                   "relaxed_coefficient_14_solutions": []},
        "all_checks_passed": True,
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
