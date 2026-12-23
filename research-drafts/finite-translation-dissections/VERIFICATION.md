# Verification record

Python 3 and SymPy 1.14.0, fresh local replay on December 23, 2026:

```
python3 verify_translation_precision.py
PASS: rational stabilizers, affine translator cosets, unimodular cylinder split, parameterized jump cancellation, constant residual, and exceptional fibers

python3 verify_finite_point_group.py
PASS: algebraic lattice conjugacy and finite affine group
PASS: orbit counts with stabilizer multiplicities 4, 4, 2, 1
PASS: explicit orbit matchings and lattice corrections
PASS: norm telescoping and non-left-exact coinvariant control
PASS: algebraic simplex volume refinement and determinant-one maps
```

No Lean formalization or end-to-end semialgebraic decision implementation is claimed.

The eight-page extracted PDF compiled with Tectonic after retaining the original Basu–Pollack–Roy and Trager bibliography entries; no undefined references in the final log.
