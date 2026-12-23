# Small generator indices in a single cubic field

**Research draft. Jason Gray, assisted by OpenAI Astra.** Extracted from *Recovery, Realization, and the Cost of Distinction*, Volume I, Chapter 5 (15 December 2026). The two mathematical source files are preserved byte for byte and the original theorem numbering is retained. [Read the 7-page draft](paper.pdf) or [the typesetting wrapper](paper.tex).

## What the manuscript establishes, subject to specialist review

- Theorem 5.1 fixes a cubic field and a basis of its maximal order. Outside a power-saving exceptional set of primitive vectors of height at most H, it gives the **simultaneous** small-generator spectrum (up to H^δ, 0 < δ < 2/19) of **every** order of the corresponding index. The possible small indices are cubes determined by additive orders of the marked generator and its field conjugates. The threshold may be ineffective.
- Corollaries 5.4–5.5 construct, inside **one fixed cubic field**, infinitely many discriminants with 3^k pairwise nonisomorphic orders that are isomorphic at every completion, with prescribed small generator minima and just one monogenic order. A further one-prime change yields the stated power gap in common discriminant D, with 0 < ρ < 1/57. Many of the 3^k orders share a minimum: do not confuse the number of orders with the number of distinct minima.
- The explicit index-43 example over Q(cube root of 2) gives a finite orbit certificate for a nonmonogenic order locally isomorphic to a monogenic order. It fixes the normalization rather than merely abstract local rings.
- Theorem 5.6 ([source](normal-law.tex)) samples **distinct represented indices** from primitive vectors in the fixed field. The joint normal limit concerns the genus size, the number of members with minima ≤ n^β, and the number of distinct such minima (0 < β < 2/57). This is not a law for arbitrary discriminants, imprimitive generators, or arbitrary cubic fields varying with the sample.

The proof invokes Roth, Salberger's uniform rational-point bound for smooth cubic surfaces away from lines, Dirichlet's unit lattice theorem, Chebotarev and its Mertens analogue. The specific uniform hypotheses and sampling-measure change are in the chapter itself. Compare Stewart–Xiao's work on representation by binary forms; the manuscript cites it explicitly. No priority claim or independent specialist proof audit is asserted by this extraction.

## Reproduce

```sh
sha256sum -c SHA256SUMS
python3 -B checks/genus.py
python3 -B checks/replay_orbit_smt.py   # requires libz3; no Python packages
pdflatex -halt-on-error paper.tex
pdflatex -halt-on-error paper.tex
```

The checker and four archived SMT-LIB files concern the finite example: coefficient bounds, split lines and lifts, switch minima, and base/forward/inverse/exclusion of the unit orbit modulo 31. All were freshly replayed; the written global and statistical arguments are **not** thereby formalized or solved by SMT. No Lean theorem for the full small-index law or normal limit is claimed.

See [verification record](VERIFICATION.md) and [source provenance](SOURCE-BLOBS.tsv).
