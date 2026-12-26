# U3 product benchmark: polynomial image obstructions and narrow strips

**Research drafts · original research 26 December 2026 UTC · public release 26 December 2026 UTC.** For U3, yz(y+z)=6x³+x²+1, claims exclude every nonconstant rational polynomial image through degree 12, with image degree at least 15 and level degree at least 12 even without local integral samples. The degree obstruction does not use a height theorem. The count O(B^(1/15)) of all integral points retains the stated effective truncated Vojta input; no integral point or global nonexistence result is claimed. The earlier tangent strip excludes |8y+5z−18x−1|≤10^6 in every ordered choice with no height bound, based on the recorded finite scanner; three auxiliary elliptic curves have separate geometric/nonisogeny and primitivity hypotheses. The companion [original rigidity draft](../rigidity-integral-descent/README.md) includes the earlier degree/flex and counting arguments. U4 existence is distinct and [credited to Eugene Go](../fifth-cubic-extended-window/EXISTENCE-CORRECTION-2026-12-26.md).

Fresh exact residue, degree/period, elliptic and boundary checks in check_curves.py passed. Original C++ checks and scanner log are retained; they and two python-flint scripts were not newly replayed (read-only verification environment, python-flint unavailable). Original Markdown manuscripts, no source PDF exists. No full arithmetic or Lean audit.

## Original source and dated research checkpoints

Source snapshot [14d4cf83792073c86fa94f1c0b28b3d5bb182447](https://github.com/Jason1649/Math/tree/14d4cf83792073c86fa94f1c0b28b3d5bb182447), pinned. The selected proof text and verification scripts have the same original Git blobs; see SOURCE-BLOBS.tsv and SHA256SUMS. Historical repository links are preserved in the exact source. Use these entry points:

- [degree7.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/degree7.md) — 2026-12-26T01:58:20Z, [cc187a3514](https://github.com/Jason1649/Math/commit/cc187a351427ffe37a2562cf33b32d13d8e9d341)
- [discs.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/discs.md) — 2026-12-26T02:10:12Z, [09fec81d03](https://github.com/Jason1649/Math/commit/09fec81d0341f1a8ed4f8826c38fbb16edbec04b)
- [discs12.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/discs12.md) — 2026-12-26T02:29:29Z, [5988ade9ca](https://github.com/Jason1649/Math/commit/5988ade9ca6fe6f4c5ad5328c43c8df6e03e9bfb)
- [flex12.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/flex12.md) — 2026-12-26T02:10:12Z, [09fec81d03](https://github.com/Jason1649/Math/commit/09fec81d0341f1a8ed4f8826c38fbb16edbec04b)
- [flex7.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/flex7.md) — 2026-12-26T02:10:12Z, [09fec81d03](https://github.com/Jason1649/Math/commit/09fec81d0341f1a8ed4f8826c38fbb16edbec04b)
- [stationary.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/stationary.md) — 2026-12-26T02:29:29Z, [5988ade9ca](https://github.com/Jason1649/Math/commit/5988ade9ca6fe6f4c5ad5328c43c8df6e03e9bfb)
- [tangent.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/tangent.md) — 2026-12-26T01:29:03Z, [74dd820e0d](https://github.com/Jason1649/Math/commit/74dd820e0d736b07d989a79b79378bb5c5971ab9)
- [three-curves.md](source/papers/10-Signed-Cubic-Equations/descent/u3-next/three-curves.md) — 2026-12-26T01:58:20Z, [cc187a3514](https://github.com/Jason1649/Math/commit/cc187a351427ffe37a2562cf33b32d13d8e9d341)

## Computational files

- [check.py](source/papers/10-Signed-Cubic-Equations/descent/u3-next/check.py)
- [check_curves.py](source/papers/10-Signed-Cubic-Equations/descent/u3-next/check_curves.py)
- [check_degree7.py](source/papers/10-Signed-Cubic-Equations/descent/u3-next/check_degree7.py)
- [check_discs12.cpp](source/papers/10-Signed-Cubic-Equations/descent/u3-next/check_discs12.cpp)
- [check_flex12.cpp](source/papers/10-Signed-Cubic-Equations/descent/u3-next/check_flex12.cpp)
- [check_flex7.py](source/papers/10-Signed-Cubic-Equations/descent/u3-next/check_flex7.py)
- [tangent.cpp](source/papers/10-Signed-Cubic-Equations/descent/u3-next/tangent.cpp)
- [scan.txt](source/papers/10-Signed-Cubic-Equations/descent/u3-next/scan.txt)
