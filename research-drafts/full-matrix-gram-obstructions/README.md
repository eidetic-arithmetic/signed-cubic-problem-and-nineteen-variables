# Full-matrix honest Gram compiler obstructions

**Research draft — publicly archived December 26, 2026 (UTC).** Jason Gray's research program; original research checkpoint(s): **2026-12-25 23:52:22 and 23:58:41 UTC**. Exact original commit(s): [a888a046fbc85b3233fa33c2ee08893d4bb65586](https://github.com/Jason1649/Math/commit/a888a046fbc85b3233fa33c2ee08893d4bb65586); [f928ad0f9f3d30208a9ff447b622526128830cf5](https://github.com/Jason1649/Math/commit/f928ad0f9f3d30208a9ff447b622526128830cf5). Source snapshot: `5d4b23dea4` (2026-12-26 00:41:57 UTC); this archive preserves the source blobs rather than re-dating the mathematics.

The active-dimension pullback obstruction excludes computable honest quadratic-score compilers (and the specified positive-input zero-test variation), using the earlier active dimension theorem. The fixed 44-row irredundant quadratic list is locally soluble but has no integral solution; its proposed general integral theorem forces false acceptance for every degree≤3 honest score with integer-valued quadratic lift and positive definite rational residual weight, even without computability. The fixed-instance argument does not use the eight-variable decision. These are obstructions to specified compiler families, not a proof of signed cubic (un)decidability; general verdict reductions and weakening the honest test remain open.

Read active.md and fixed.md. Included supporting statements in eight/eight.tex, lines/values.tex and definite.md; additional historical links point into prior work and may not resolve in this archive.

## Original source files

- [README.md](source/papers/10-Signed-Cubic-Equations/gram/README.md)
- [active.md](source/papers/10-Signed-Cubic-Equations/gram/active.md)
- [fixed.md](source/papers/10-Signed-Cubic-Equations/gram/fixed.md)
- [check_fixed.py](source/papers/10-Signed-Cubic-Equations/gram/check_fixed.py)

The manuscript is preserved in the original Markdown/source format; no new PDF or full independent proof certification is claimed. Additional exact sources in the package are listed in SOURCE-BLOBS.tsv.

## Fresh verification at publication

**check_fixed.py:** passed.

```text
Prime chain verified for all 44 deletion classes.
Second list verified by 44 integral witnesses with 3 <= x <= 1019.
```

These finite checks are not proofs of the general theorems or a substitute for independent review. The SHA256 manifest covers this package; the source blob register records exact source identities.
