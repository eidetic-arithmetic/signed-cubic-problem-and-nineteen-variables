"""Finite checks for Integral fibres of cubic quadric pencils.

The assertions verify examples and small-field lemmas. The quantified
decision arguments in the manuscript are mathematical proofs.
"""
from itertools import product
from sympy import Matrix, diag, kronecker_symbol, primerange, symbols


def powers(p):
    return {x * x % p for x in range(p)}


def check_residue_forms(p):
    # Every binary and ternary form in odd characteristic diagonalizes with
    # each coefficient in one of the two square classes.
    squares = powers(p)
    nonsquare = next(x for x in range(1, p) if x not in squares)
    for rank in (2, 3):
        for entries in product((1, nonsquare), repeat=rank):
            values = {
                sum(a * x for a, x in zip(entries, coords)) % p
                for coords in product(squares, repeat=rank) if any(coords)
            }
            assert set(range(1, p)) <= values
            if rank == 3:
                assert 0 in values


for prime in primerange(3, 38):
    check_residue_forms(prime)

# At t=0 in the bounded-window example take R=2 and S=-7 at the prime 2.
for modulus in (8, 16, 32, 64, 128, 256, 512):
    assert any((x*x + 7) % modulus == 0 for x in range(modulus))

t, x, y = symbols("t x y")
matrix = diag(1, 1, t, -t)
assert matrix.subs(t, 0).rank() == 2
assert diag(1, 1, 0, 0, 1).rank() == 3

# The first normal quadratic in an anisotropic binary zero-level example.
u, z1, z2, z3 = symbols("u z1 z2 z3")
test = x*x + y*y + u*(z1*z1 + z2*z2 - z3*z3 + 1) + u*u*z1
jet = test.subs({x:0, y:0}).diff(u).subs(u,0)
assert jet == z1*z1 + z2*z2 - z3*z3 + 1
assert Matrix([[jet.diff(a,b) for a in (z1,z2,z3)] for b in (z1,z2,z3)]).rank() == 3

# A unit residual class rules out integer points even with an indefinite end.
assert kronecker_symbol(8, 3) == -1 and kronecker_symbol(8, -1) == 1
for q in primerange(3, 500):
    assert ((2 % q) in powers(q)) == (q % 8 in (1, 7))
for k in (1,2,3):
    assert k + 4 + (k-1)*2 + k*(k+1)//2 <= 17
    assert k + 4 + (k-1) + 2 + k*(k+1)//2 <= 17

print("Binary nonzero and ternary smooth levels checked at all odd primes below 38.")
print("Dyadic lift, normal rank, character obstruction, and dimension bounds checked.")
