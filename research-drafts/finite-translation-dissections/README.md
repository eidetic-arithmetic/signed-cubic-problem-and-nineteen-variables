# Finite translation dissections in any dimension — research draft

This extracted December 2026 manuscript studies bounded semialgebraic sets over the real algebraic numbers, modulo null sets. The main proposed algorithm computes a finite common denominator bound and decides finite rational, dyadic, or specified decidable prime-localized translation equidecomposability, even allowing measurable pieces. A yes answer constructs finite semialgebraic pieces and gives the least successful common denominator. It also treats an algebraic lattice with a supplied finite lattice-preserving point group. It does **not** decide arbitrary algebraic affine dissections or equality of numerical volumes.

- [Read the compiled eight-page PDF](paper.pdf) · [TeX entry point](paper.tex), [finite-lattice proof](finite-lattice.tex), [general finite-precision proof](finite-translation-precision.tex), [finite point-group extension](finite-point-group.tex).
- Exact finite fixtures: [translation precision](verify_translation_precision.py), [finite point groups](verify_finite_point_group.py).

The proofs are extracted from Chapter 30 of *From Integer Coefficients to Period Geometry*, preserving the original statements and proof text apart from omitted surrounding material. This is a written research draft, not an end-to-end algorithm implementation or a Lean proof. The parameterized boundary reduction and recursive effectivity require independent specialist review; literature priority is not asserted. The prior public Cubic Wall paper mentions the constructive decisions; this is the fuller proof.

Run the fixtures with Python 3 and SymPy. Both passed in a fresh replay; see VERIFICATION.md. The fixtures check exact mechanisms on examples, not the complete theorem. Compile the TeX entry point with a working LaTeX installation.

### Source identity

Private Math snapshot `5a0e2c706b2da6f1413477364ae533e7dff721fe`; original relevant files and blobs:
- scissors-completion.tex `65bbe0a515e5f7bdc1eda7d313ba1100bca89d53` (finite-lattice and polytope sections only)
- finite-translation-precision.tex `1e05c6f5731cb8f474b8a7a13061c90e30b35691` (through Corollary 30.6 proof)
- algebraic-motion-frontiers.tex `b4e74c17e66a07d5f551d974e8ab9f2f05928` (first subsection)
- verify_translation_precision.py `c13fab03d0ecad6a3f05170d9b5f6d933e0a0eea`
- verify_finite_point_group.py `983d9b866d816027ae03a24a64341cebbfcd8d62`
