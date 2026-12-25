# Fresh finite verification — December 25, 2026 (UTC)

All eight original finite check scripts were inspected and replayed with Python 3.12.16 and SymPy 1.14.0, assertions enabled. The check_five dependency was loaded from the exact check_returns.py source. The commands in README reproduce these tests. Python scripts were executed in memory with the original text to avoid writes to the research checkout.

## radial/check_radial.py

Exit: 0

```
Ternary form, marked cubes, all residue lines and F4 ratios verified.
Fermat restriction differential has rank 20 on the Vandermonde frame.
Smooth example: parity, gradient charts, rank 63, lift and witness verified.
Norm residues, bordered determinant and 15-dimensional correction space verified.
Four prime axes, witness, smoothness, S6 and three plane exclusions verified.
Smooth affine extension and off-tangent integral witness verified.
Conic net, three cycle types, nonsplit place and three prime marks verified.
```

## radial/check_slice.py

Exit: 0

```
Smoothness, norm, Hessian and small-prime checks passed.
```

## radial/check_three.py

Exit: 0

```
Smoothness, commutator, Hessian and kernel checks passed.
```

## radial/check_five.py

Exit: 0

```
All 21 residues and 25 two-digit inputs passed.
```

## pencils/check_chords.py

Exit: 0

```
variables, degree, rank: 4 5 56
variables, degree, rank: 5 6 210
prime, distinct third points: 5 4
prime, distinct third points: 7 13
prime, distinct third points: 13 77
prime, distinct third points: 31 1100
prime, distinct third points: 53 5382
```

## pencils/check_coupling.py

Exit: 0

```
Commutator ranks 2006 2007 verified.
Commutator ranks 1996 1997 verified.
```

## lines/check.py

Exit: 0

```
80 alternating kernels and cubic identities
625 tensors mod 5 480 regular
depth mod 25 [(0, 15000), (1, 600), (2, 25)]
normal intersections mod 5 [(0, 1768), (1, 2)]
2401 tensors mod 7 2016 regular
depth mod 49 [(0, 115248), (1, 2352), (2, 49)]
normal intersections mod 7 [(0, 1770)]
36 continuations each, 2450 ordered prefix separations mod 15625
168 primes checked for the cyclic obstruction
```

## check_last_denominator.py

Exit: 0

```
Pencil (1, 1, -1) [3, -3] 3
Pencil (1, 1, 2) [6, -99] 3
Pencil (1, -2, 2) [9, 153] 9
Four-vertex polar system has rank 3
Low words, distinct normals 9 9
Low words, distinct normals 27 81
Low words, distinct normals 25 25
Shell endpoints -3/20 -3/25
Shell endpoints -7/40 -23/200
Shell endpoints -3/20 -109/1000
Chord chart, residual determinant and density exponent verified
```

These checks concern finite arithmetic, residue tests, symbolic identities, rank computations and explicit witnesses. They do not prove the global analytic and geometric theorems, including the full coefficient-count theorem 47.6. The exact PDF/TeX archived files and source paths were verified by Git blob SHA, and SHA-256 is supplied separately. No fresh LaTeX rebuild or Lean verification or complete independent proof audit is claimed.
