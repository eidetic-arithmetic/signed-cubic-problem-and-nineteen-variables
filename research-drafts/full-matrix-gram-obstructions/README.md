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

## December 26 continuation — research checkpoints 08:56–09:11 UTC

[Fixed-degree honest-image obstruction](source/papers/10-Signed-Cubic-Equations/gram/tensors.md): for **each fixed positive reading degree**, a sufficiently long computable irredundant negative quadratic chain forces every single cubic vanishing on the entire rational honest image to have an integral zero, regardless of the number of readings. [Product construction](source/papers/10-Signed-Cubic-Equations/gram/products.md) gives an honest negative test at degree equal to the chain length, so the quantifier order matters. This rules out a restricted family of honest-image compilers, not arbitrary verdict reductions, preprocessing, or a general undecidability proof. The proof uses the cited tensor partition-rank results, [projection and division](source/papers/10-Signed-Cubic-Equations/gram/forget.md), [integral specialization](source/papers/10-Signed-Cubic-Equations/gram/partial.md), [rank drop](source/papers/10-Signed-Cubic-Equations/gram/collapse.md), and [one fixed quadratic-reading obstruction](source/papers/10-Signed-Cubic-Equations/gram/faithful.md). Original sources are unmodified; not independently audited or formalized. Source commits include `a57ae712a8`, `0e077cfc9a`, `e8603b5d67`, exact files from snapshot `7d33ba0673d4e027c8ffe1d0657c0d049c215332`. The historical private handoff links are not part of the public collection.

Finite replay: independent exact integer reimplementation of the product expansion and square-class support test passed 21,844 masks across lengths 2–14. The full original [check_products.py](source/papers/10-Signed-Cubic-Equations/gram/check_products.py), including derivative interpolation, is included but not newly run in Python. This is finite evidence, not a proof of the written argument.
