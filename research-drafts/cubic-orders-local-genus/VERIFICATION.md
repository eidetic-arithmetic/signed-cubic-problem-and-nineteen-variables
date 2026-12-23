# Verification record
Fresh replay on 23 December 2026 (Python 3, exact integer and rational arithmetic):

```
orders r=20 and r=34, discriminant -199692
third coordinate modulo 31, one period [5, 27, 25, 4, 2, 7, 8, 19, 19, 18, 1, 24, 5, 7, 19, 20, 14, 10, 10, 16, 25, 11, 1, 20, 10, 4, 9, 2, 2, 28]
primitive lines and lifts at 31,43 and cyclic switch minima through 8 positions pass
```

Z3 4.13.3.0 independently replayed all four archived orbit SMT-LIB inputs:
```
orbit-base.smt2 unsat
orbit-forward.smt2 unsat
orbit-inverse.smt2 unsat
orbit-exclusion.smt2 unsat
```

PDFLaTeX 1.40.26 rendered the new seven-page wrapper with two passes, no unresolved references and no overfull boxes. The wrapper and PDF are new editorial files; the chapter, its continuation, checker and four SMT inputs preserve the original source blobs. The archived Z3 obligations certify a residue invariant upon translation to SMT, not the number-field theory or statistical theorem. No independent human review or whole theorem formal verification performed here.
