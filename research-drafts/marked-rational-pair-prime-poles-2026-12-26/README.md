# Four prime poles on the same rational cubic surface — research draft


**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

Attribution-only edition: mathematical text unchanged; original source identities and original public edition retained at [`6079e4d5f9dd`](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/tree/6079e4d5f9ddc035b46cb32cdacf6b58131fb474). The [credit-edition register](../../CREDIT-EDITION-2026-12-27.tsv) maps original and credited public files. Existing source registers identify the original, not the edited credit line.

**Written-proof research draft — December 26, 2026 (UTC).** Companion to the [eight-variable frontier](../eight-variable-frontier/README.md), not a revision of the earlier manuscript. [Read the exact proof note](same-pair.md).

The original note was committed on **December 26 at 06:05:20 UTC** in Math commit `00631fe9ac7cdd6dd71d7530d6c5b2d1e1114122`. This copy is pinned at `191b2824f37144f0df3b63ff707944ffa0c1eb50`; source Git and SHA-256 identities appear in [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). The native source format is Markdown; no separate PDF or TeX manuscript or dedicated finite checker accompanied this note.

## Claims and limits

- Theorem 1 gives a written proof of density of rational affine points integral at any prescribed finite set of primes on a smooth cubic surface with smooth boundary, from a sufficiently large prime-denominator pole having good reduction and reducing off all geometric lines. The proposed proof uses the composition of two third-intersection involutions and approximation on a rational parameter line.
- With four affinely independent marks having distinct prime denominators, one such pole allows arbitrarily large dilation factors congruent to 1 modulo a specified modulus, coprime to the marked denominators and any additional finite prime set. This gives an integral point on the new integral presentation while retaining the rational marked pair, exact marked denominators, leading cubic form and prescribed congruence. It is not a claim of integral solubility for the original fixed presentation.
- Theorem 2 strengthens the first-mark condition in the earlier four-pole reduction. Its consequence concerning ternary counterexamples is **conditional on a residual negative active octonary input** in the indicated noncone class with the stated local smoothness and $k(G)\le2$ hypotheses, and inherits the arithmetic inputs of the earlier reduction. The general signed eight-variable decision and reduction to seven remain open.
- The final geometric argument identifies a trivial complex fundamental group of the smooth cubic-surface complement, the stated degree-two cohomological exact sequence and the $E_6$ boundary restriction lattice under full $W(E_6)$ line action. It gives rank at least six over the line splitting field. The note argues that rational-pair period data alone cannot distinguish the changing integral presentation.

## Public proof dependencies

All three cited TeX sources are already in the published eight-variable frontier snapshot and are **byte-for-byte identical** to the source blobs at `191b2824f37144f0df3b63ff707944ffa0c1eb50`:

- [radial/surfaces.tex — earlier marked-point, line-action and interpolation arguments](../eight-variable-frontier/radial/surfaces.tex), blob `ba2dd784dc311cbb3cba1465ea29fbfbf5fff348`.
- [pencils/pencils.tex — prime approximation and geometry](../eight-variable-frontier/pencils/pencils.tex), blob `78173dbbf7ce152532d22c517a3dbb65c4b33015`.
- [radial/primes.tex — binary prime lemma](../eight-variable-frontier/radial/primes.tex), blob `872f9b38ce102969dd296dc603d0a7c3ba5b216c`.

The original relative links in the note retain their Math-tree provenance. The private external research input mentioned in the note is **not included**, and the note does not rely on that proposed theorem for its proofs. Only the subsequent project-written mathematical argument is reproduced.

## Verification boundary

The source blob and the previously published dependency blobs were matched. [SHA256SUMS](SHA256SUMS) records the exact note and guide metadata. No fresh dedicated executable checker or independent full proof review is claimed. These are research-draft mathematical arguments, not Lean certification or a solved seven-variable reduction.
