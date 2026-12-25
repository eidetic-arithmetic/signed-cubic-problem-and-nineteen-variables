# Plane-cubic cones: a terminating test in every rank

**Research draft, publicly released December 25, 2026.** Original research checkpoint: [December 20, 2026, 01:51:28 UTC](https://github.com/Jason1649/Math/commit/284c5391c2a204d9bf1bb244e1f6c779745930a0), preserving the manuscript and checker byte-for-byte.

[Written proof](all-cones.md) · [Finite checker](all_cones.py) · [Source identities](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS)

The manuscript invokes OpenAI's December 19 theorem [Finiteness of Tate–Shafarevich groups of abelian varieties over number fields](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf) as an explicit input. It obtains a terminating decision of whether a smooth plane cubic over any number field has a rational point and computes its **joint** image in any specified finite family of local clopen partitions, including bad places. The algorithm does not rely on apparent stabilization of two Selmer-level images. As a consequence, the integral zero problem on every translated ternary cubic cone on a full lattice coset is decided given the cited input, also after a surjective affine map from higher dimensions.

This extends the cone-class discussion in [Cubic Arithmetic Beyond Minimization, Theorem 7.2](https://github.com/eidetic-arithmetic/cubic-minimization-arbitrary-rank/tree/main/beyond-minimization), corresponding to the older private A40 source linked in the manuscript. The A40 relative link is original archive provenance; the public monograph states its scope. This is **not** a general decision of arbitrary smooth affine cubic surfaces, and the general signed cubic problem remains open. The manuscript is a paper argument, not an independently refereed theorem or Lean verification.

Fresh replay on publication (`python3 -B all_cones.py`, Python 3.12.16, exit 0): 6,828 finite group descent transitions, 16,939 primitive residue vectors, and 1,596 joint reductions of the cyclic subgroup with individual orders (6, 7, 12, 19). This is finite regression evidence, not implementation of arbitrary Selmer-level computations.
