# Eight-variable frontier — three research manuscripts

**Research drafts. Jason Gray, assisted by OpenAI Codex. Public draft release: December 25, 2026 (UTC).** The original texts preserve their dates and author credits. This is a written-proof research package, not peer review, Lean certification, or a claim to have solved arbitrary signed cubic equations in eight or seven variables.

## Chronology and exact editions

- [One prime on a tangent section and integral zeros of signed cubics](radial/radial.pdf) ([source](radial/radial.tex)): original research began **December 23, 2026 at 18:26 UTC**, commit `af1a49280330e4e6625b8b3690cbd016ad949e60`; the final section here was introduced December 25 at 03:57 UTC (`f1108de56a3f622174224afe34031248d425fe23`), and the collision/packing result Theorem 47.6 was committed **December 25 at 05:20 UTC**, `5d49944fba220316a3dd856ce559302421afffe5`.
- [Prime denominators and moving sections of integral cubics in eight variables](pencils/pencils.pdf) ([source](pencils/pencils.tex)): began **December 23 at 19:03 UTC**, `f05f23c2af452650819972e32468211e90ea2342`; assembled through §28 at 20:59 UTC, `5c8ed57aaebd5c94d800784727a2134c7c233662`.
- [Integral lines and binary cubic counts at the eight-variable boundary](lines/lines.pdf) ([source](lines/lines.tex)): assembled **December 23 at 21:25 UTC**, `d1bc8cee83d9d5667bc784134828e9544a02aa4c`; completed through the §23 group criterion at 23:13 UTC, `48cc9789675446c89588022d216ea93b5a43a57b`.

All original mathematical files and the current three PDFs are reproduced exactly from the Math snapshot `d15522e79054d496e9759653ab38c2e6ca496650` (December 25 at 22:56 UTC), paths and Git blob IDs recorded in [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv) with SHA-256 checksums. These proofs follow the separately published [eight-variable reduction](../eight-variable-reduction/README.md) and [nonary Hasse principle](../standalone-nonary/README.md). The present release is a new continuation, not a revision of those public papers. In particular, the earlier reduction to eight itself uses stated written arithmetic inputs; it is not a certified reduction to seven.

## What was obtained

- **Tangent sections and removing a prime.** Radial Theorem 1.1 gives a transfer from local-to-global approximation on all nonzero smooth cubic levels to arbitrary nonzero quadratic coupling, for at least six variables, at an affine double point. Pencils Theorem 1.1 gives finite approximation on residual nonconical octonary inputs with one arbitrarily large simple prime pole, using the nine-variable theorems. Special singular-top, affine-line, separated/moving block and tangent cases are decided in the three manuscripts under their respective hypotheses. These statements do not produce a uniform integral witness for all inputs.
- **What failures must look like.** Radial §§15–19 give a full-$S_6$ conic obstruction to one unrestricted ternary divisibility test and a construction avoiding that obstruction by constant Brauer classes, with finite integral points on fixed curves under the stated Gauss condition. Other sections constrain geometric covers and higher-digit carries, and prove selected short-box and coupled counts with their stated hypotheses.
- **A quantitative sufficient target for seven.** Radial [§47](radial/surfaces.tex), conditional on a residual active octonary negative input with smooth integral local zeros, forces smooth affine ternary counterexamples with smooth projective closure and boundary, full $W(E_6)$ line action, constant Brauer classes, no rational flex or torsion, and no nonconstant polynomial-parametrized rational curve. The offset-and-three-column coefficient map has rank twenty. Theorem 47.5 also constructs soluble imitations retaining the exact top, four marked points, line group and prescribed coefficient modulus. Theorem **47.6** assumes additionally nonsingularity of the quadratic on the top radical and gives $E(H)\gg_F H^{193/24}$ for all large coefficient heights, by excluding short frame collisions and packing the rank-twenty fibers. Thus a bound $E(H)=O(H^8)$ for the indicated negative ternary family would suffice to complete the residual reduction. The bound is a *conditional lower bound from one failure*, not the opposing upper bound, and is not a count under the four-mark constraint.
- **Pencils §27 and Lines §§4–16.** The content-adjusted local chord count and its positive local product give a four-cubic/one-quadratic fixed system. The binary Fourier estimate locates remaining failure at higher conductors. Mean-square counts over translations of small prime-power boxes, even with certain singular tops, do not force the distinguished origin box to contain a solution.
- **Lines §§18–23.** A finite coefficient-level decision through five controlling coordinates in the stated affine-linear direction case, and an exact finite group decision for $s(at+P(y))+B(t,y)=0$, $a\ne0$. The cyclic local-everywhere/global-empty example illustrates why local witnesses alone do not decide the general cubic.

**Open:** arbitrary eight-variable feasibility, a general reduction to seven, the uniform upper estimate on actual negative lifts in §47, and removing the last prime in general. These are research frontiers, not solved claims. The papers explicitly identify their imported inputs; specialist review remains necessary.

## Proof dependencies

The three source trees include every direct local TeX input; the radial preamble is copied at its expected relative path. See [previous nonary and eight-variable source trees](../eight-variable-reduction/README.md) and [standalone nonary refinement](../standalone-nonary/README.md) for the logical nine-variable inputs. The main bibliography's direct selected notes are supplied in [inputs/cubic-norm-strips](inputs/cubic-norm-strips/); these are cited mathematical source documents, not an independent audit of all their hypotheses or a recursive export of every earlier reference. The `localdecision.tex` lemma is already public in [the earlier package](../eight-variable-reduction/inputs/useful-tools-on-cubic/localdecision.tex). The mathematical passage from *The Last Denominator* is supplied as [exact §§VI–VIII excerpts](inputs/last-denominator-excerpts.md); its living notebook and private handoffs are not part of the release. Paper 28's tangent-slopes proof is in [the Batyrev–Manin repository](https://github.com/eidetic-arithmetic/batyrev-manin-malle-shafarevich-and-uniform-torsion). Named external references and their hypotheses remain as in the original source. Some old relative pointers in quoted notes target the larger private research tree; no claim that all recursively cited proofs are reproduced.

## Verification

Fresh Python 3.12 / SymPy 1.14 finite replays are recorded in [VERIFICATION.md](VERIFICATION.md). Run from this directory:

```sh
sha256sum -c SHA256SUMS
python3 -B radial/check_radial.py
python3 -B radial/check_slice.py
python3 -B radial/check_three.py
PYTHONPATH=inputs/cubic-transfers python3 -B radial/check_five.py
python3 -B pencils/check_chords.py
python3 -B pencils/check_coupling.py
python3 -B lines/check.py
python3 -B check_last_denominator.py
```

In a standard TeX installation, compile each of `radial/radial.tex`, `pencils/pencils.tex`, `lines/lines.tex` from its corresponding directory (two passes). The exact archived PDF bytes, not an independent local rebuild, are supplied; this environment lacks the `pdflatex` format. Finite arithmetic checks support examples and identities, not the full analytic, geometric, or global assertions.
