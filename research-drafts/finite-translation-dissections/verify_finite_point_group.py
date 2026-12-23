"""Exact finite fixtures for the algebraic-lattice/finite-point-group extension.

These check the orbit norm mechanism and algebraic conjugacy.  They do not
implement the general semialgebraic precision or QE algorithms.
"""
import sympy as s

I = s.eye(2)
R = s.Matrix([[0, -1], [1, 0]])
A = s.Matrix([[1, s.sqrt(2)], [0, 1]])
H = [R**j for j in range(4)]
conjugates = [s.simplify(A*h*A.inv()) for h in H]
assert all(h.det() == 1 for h in conjugates)
assert conjugates[1]**4 == I
assert all(s.simplify(A.inv()*g*A) == h
           for g, h in zip(conjugates, H))


def mod1(x):
    return x-s.floor(x)


def act(h, r):
    return tuple(mod1(x) for x in h*s.Matrix(r))


reps = [(s.Rational(0), s.Rational(0)),
        (s.Rational(1, 2), s.Rational(1, 2)),
        (s.Rational(1, 2), s.Rational(0)),
        (s.Rational(1, 5), s.Rational(2, 5))]
stabilizers = []
for r in reps:
    orbit = sorted(set(act(h, r) for h in H))
    stab = sum(act(h, r) == r for h in H)
    stabilizers.append(stab)
    assert len(orbit)*stab == len(H)
    # Unequal signed counts, including a nonzero norm.
    nf = {x: j-2 for j, x in enumerate(orbit)}
    for x in orbit:
        norm = sum(nf[act(h.inv(), x)] for h in H)
        assert norm == stab*sum(nf.values())
    # Balanced counts admit a deterministic finite orbit matching.
    source = {x: j+1 for j, x in enumerate(orbit)}
    target = {x: len(orbit)-j for j, x in enumerate(orbit)}
    assert sum(source.values()) == sum(target.values())
    source_labels = [(x, j) for x in orbit for j in range(source[x])]
    target_labels = [(x, j) for x in orbit for j in range(target[x])]
    witnesses = []
    for (x, _), (y, _) in zip(source_labels, target_labels):
        maps = [h for h in H if act(h, x) == y]
        assert maps
        h = maps[0]
        lattice_correction = s.Matrix(y)-h*s.Matrix(x)
        assert all(z.is_Integer for z in lattice_correction)
        witnesses.append((h, lattice_correction))
    nf = {x: source[x]-target[x] for x in orbit}
    assert all(sum(nf[act(h.inv(), x)] for h in H) == 0
               for x in orbit)
assert stabilizers == [4, 4, 2, 1]

# A finite rotation relation is killed by the norm by telescoping.
coeff = s.Matrix([3, -1, 4, 2])
shift = s.Matrix([coeff[3], coeff[0], coeff[1], coeff[2]])
f = coeff-shift
assert sum(f) == 0

# Coinvariants are not left exact in general.  For the sign action of C2,
# I=2Z embeds in B=Z, but I_G=2Z/4Z maps to zero in B_G=Z/2Z.
assert 2 % 4 != 0 and 2 % 2 == 0

# Common simplex-volume refinement uses algebraic edge parameters.
v = s.sqrt(2)
source_breaks = [0, v/3, v]
target_breaks = [0, v/2, v]
breaks = sorted(set(source_breaks+target_breaks), key=float)
atoms = [s.simplify(b-a) for a, b in zip(breaks, breaks[1:])]
assert atoms == [v/3, v/6, v/2]
assert s.simplify(sum(atoms)-v) == 0
for a in atoms:
    source_basis = s.diag(2*a, 1)
    target_basis = s.diag(1, 2*a)
    map_matrix = target_basis*source_basis.inv()
    assert s.simplify(map_matrix.det()) == 1

print('PASS: algebraic lattice conjugacy and finite affine group')
print('PASS: orbit counts with stabilizer multiplicities 4, 4, 2, 1')
print('PASS: explicit orbit matchings and lattice corrections')
print('PASS: norm telescoping and non-left-exact coinvariant control')
print('PASS: algebraic simplex volume refinement and determinant-one maps')
