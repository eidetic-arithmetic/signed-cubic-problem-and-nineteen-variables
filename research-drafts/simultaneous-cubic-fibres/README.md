# Simultaneous local selection on integral cubic fibres

**Research draft. Jason Gray, assisted by OpenAI Astra.** [Read the 17-page manuscript](Simultaneous-Cubic-Fibres.pdf). This is the complete December 22 proof snapshot through §13, before later ongoing work on fixed-spacing discrepancies. The original LaTeX proof is [unchanged](Simultaneous-Cubic-Fibres.tex); the PDF build adds a draft label to the date only and PDF metadata.

## Main results and exact scope

- §1: explicit locally accepted families in the consecutive three-fibre example x³ − 2y³ = −t(t−1)(t−2)/6 after clearing denominators, including the exact 2-adic and 3-adic tests; the lower bound counts the constructed family, not every accepted parameter.
- §§3–4 and §9: the two-root simultaneous construction using cubic units and the removal of the midpoint exclusion. **Theorem 9.1** states that in every cubic field and every progression through 1 there are ≫ (log X)^r_K integers |n| ≤ X such that neither n nor 2n−1 has an inert prime divisor (r_K is the unit rank). The arithmetic proof uses the named Frobenian and beta-sieve inputs with their stated hypotheses.
- §§5–8: upper bounds from the good-prime exponent, sharp truncated-test order, typical-dilation lower bounds, a polynomial obstruction, and the inert-divisor converse. These do not imply the desired matching all-prime lower bound in every fixed spacing.
- §§10–12: further three-root examples and an obstruction to a uniform norm-quotient extension. Arbitrary simultaneous three-shift avoidance remains open.
- **Theorem 13.1:** Zariski density in every coordinatewise progression of regular locally accepted inputs, in the stated direction cases, starting with a regular integral witness, an irreducible binary witness cubic and smooth total top form; automatic in at least ten parameter variables under these standing assumptions. Zariski density is not a positive box-density result. Corollary 13.2 requires the additional proper-algebraic-subset assumption on the integral support.

Here a **locally accepted** parameter means separate integral witnesses over each Z_p and a real witness. The witnesses may differ from place to place. Regularity in §13 is nonvanishing of a witness partial in Q_p. Nothing in this draft turns those witnesses into a common integral point, settles arbitrary signed cubic feasibility, or gives a general three-shift matching lower estimate. The later ongoing manuscript is not part of this pinned §1–13 release.

## Proof inputs and reproducibility

Read the local copy of the cited [Volume II Chapter 3 source](inputs/moving.tex), especially Theorem 3.3, Proposition 3.6 and the one-shift argument. It is a source dependency, not a second standalone typeset article; the manuscript's original private-repository citation is preserved for provenance. The paper names the theorem applications of Loughran–Matthiesen and Shute, and the geometric inputs of Kollár and Heath-Brown, among others. Those external results retain their stated hypotheses.

```sh
sha256sum -c SHA256SUMS
python3 -B checks/simultaneous.py
python3 -B checks/moving.py
sh build.sh
```

All selected finite checks were freshly rerun. They support the finite prime-power images, trace identity, unit example and midpoint denominator, local moments and small pullback examples. These are not independent proofs of the unrestricted asymptotic or density assertions. No Lean proof of this manuscript is claimed. Broader specialist review is still needed before upgrading the draft.

See [verification record](VERIFICATION.md) and [source provenance](SOURCE-BLOBS.tsv).
