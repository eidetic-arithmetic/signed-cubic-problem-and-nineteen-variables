# Octonary Hasse principle and translated cones

**Research draft — publicly archived December 26, 2026 (UTC).** Jason Gray's research program; original research checkpoint(s): **2026-12-26 00:08:20 UTC**. Exact original commit(s): [0177adba8e0ac7ac89b7091a42ada7403e428f75](https://github.com/Jason1649/Math/commit/0177adba8e0ac7ac89b7091a42ada7403e428f75). Source snapshot: `5d4b23dea4` (2026-12-26 00:41:57 UTC); this archive preserves the source blobs rather than re-dating the mathematics.

Theorem 2 proposes the Hasse principle for arbitrary homogeneous cubic forms in at least eight variables over number fields **omitting a primitive cube root of unity**, including singular forms. The proof explicitly uses the cited December 19 OpenAI finiteness theorem for Tate–Shafarevich groups over number fields through the two-binary theorem; this reliance remains part of the claim. Theorem 1 gives finite-place replacement from a smooth seed with full Gauss rank and projective singular dimension at most n−6, n≥7. The resulting lattice-coset decision is for translated cones with at least eight active variables over Q; it does not decide general noncone signed integral cubics in eight variables. The distinct rational affine decision problem is claimed Turing-equivalent to six variables. No general signed reduction to seven is established. The proof requires specialist review of the geometric, specialization and arithmetic inputs; the checks verify selected symbolic models, not the general argument.

The 33 exact source files preserve the original tree structure within source/, including directly linked geometric and arithmetic proof dependencies. Some links in earlier dependency files reach further material outside this archival package; the previously public eight-variable and nonary drafts remain unchanged. The two principal notes are the intended reading order: finite-singular.md, then cones.md.

## Original source files

- [HANDOFF-2026-12-26.md](source/papers/10-Signed-Cubic-Equations/eight-next/HANDOFF-2026-12-26.md)
- [cones.md](source/papers/10-Signed-Cubic-Equations/eight-next/cones.md)
- [finite-singular.md](source/papers/10-Signed-Cubic-Equations/eight-next/finite-singular.md)
- [check_finite.py](source/papers/10-Signed-Cubic-Equations/eight-next/check_finite.py)
- [check_cones.py](source/papers/10-Signed-Cubic-Equations/eight-next/check_cones.py)

The manuscript is preserved in the original Markdown/source format; no new PDF or full independent proof certification is claimed. Additional exact sources in the package are listed in SOURCE-BLOBS.tsv.

## Fresh verification at publication

**check_finite.py:** passed.

```text
Cyclic cubic field, inert reduction at two, seed Hessian determinant -137682944
Singular support is nine lines in the conjugate coordinates
Smooth seed permutations meet all three regions, ramification classes checked through 4096
```

**check_cones.py:** passed.

```text
Both initial supports and the quinary flag bound agree
Transverse length 16 at four rank-three points, none at infinity
Four Hilbert–Burch nets, binary restrictions, lengths and row ranks
The only dimension-eleven triples (stratum, rank, image rank) [(2, 4, 2), (2, 5, 2)]
Rank-four ruling has surjective motion with the prescribed kernel
Section incidences at the extremal representatives agree
```

These finite checks are not proofs of the general theorems or a substitute for independent review. The SHA256 manifest covers this package; the source blob register records exact source identities.
