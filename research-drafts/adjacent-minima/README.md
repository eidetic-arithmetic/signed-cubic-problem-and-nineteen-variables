# Adjacent minima and a sparse two-product obstruction

**Research draft, publicly released December 25, 2026.** Original adjacent-minima standalone manuscript checkpoint [December 16, 2026, 02:41:34 UTC](https://github.com/Jason1649/Math/commit/ef72b2af32601cfcae4e3136786daa1cfe3d0c1b), sparse-lift extension [December 16, 2026, 03:37:39 UTC](https://github.com/Jason1649/Math/commit/fe5be40b7dcf85c950db35538f3339af88014ebe). Exact selected files are preserved from the consolidated [December 20, 2026, 02:11:40 UTC snapshot](https://github.com/Jason1649/Math/commit/4c9fc97a9f9faf4fa875bf3dcdc12de0d7eb4ddd).

[Standalone manuscript (PDF)](adjacent.pdf) · [TeX](adjacent.tex) · [One-selected-visit obstruction](SPARSE.md) · [Unit constructor](construct.py) · [Sparse constructor](sparse.py) · [Source identities](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS)

The paper gives a fixed cubic on a fixed rational polyhedron with nonempty finite integer slices, perturbed by a single input-dependent affine form, for which deciding whether adjacent exact minima ever agree is undecidable. Within designated even–odd pairs the optimizers coincide and the minimum increases by zero or one; cross-pair agreement is excluded. This reduction permits arbitrary quadratic systems; the restricted system arising from one signed cubic is not thereby undecidable. The paper also shows that preserving all successful optimized lifts of two products in one cubic (even allowing specified affine auxiliary maps) necessarily creates an unrestricted false zero.

The separate sparse extension strengthens that obstruction to **one** explicitly perturbed optimal visit per correct output, indeed any choices within its stated narrow ranges. It permits a finite menu polynomial in the hidden state with affine dependence on the outputs. It does not cover arbitrary nonlinear or deliberately correlated selectors. This strengthens the public [Cubic Arithmetic Beyond Minimization, §9.1](https://github.com/eidetic-arithmetic/cubic-minimization-arbitrary-rank/tree/main/beyond-minimization) and does **not** remove the Gram guard or establish undecidability of a bare signed cubic. The original manuscript's private link to Chapter 44 is historical provenance, not a dependency of the included unit-construction proof.

Fresh finite replays (Python 3.12.16, exit 0):

```sh
python3 -B construct.py
python3 -B sparse.py
```

Five explicit visits, including a 6,701-bit outer parameter, passed the integer arithmetic checks. Two perturbed six-block visits with outputs x=2^32 and 2^64 passed, with outer parameters of 26,700 and 51,276 bits. These are checks of finite witnesses, not an audit of the universal written claims or an end-to-end Lean theorem. The original partial formalization and its scope remain distinct; no full new Lean verification is asserted.
