# Proof context and dependencies

The test surface is $(3x-1)y^2+xz^2=x^3-2$. The original Pell-coordinate argument in the cited internal `fiber166/ORBITS.md` uses:

$$
M=3y^2+z^2-x^2,\quad xM=y^2-2,\quad
q=3x+1-9M,\quad (3x-1)q=9z^2+53.
$$

With $k=x-3M$, $r=x+3M$, $w=2y$, the first identity becomes $r^2-3w^2=k^2-24$. Conversely the square test $H=x^2-3y^2+M=z^2$ restores the original surface, directly by substitution. The norm identity permits counting candidates without supposing an actual $z$. The "two cubic readings" use $R=x^3-2$, $S=2x^3+6xM+4-M^3$ and the polynomial identity $RS=2(3y^2+H)^3-y^6$; both the equality and the other local identities are checked in the included source script. This is the part of `fiber166/MIXED-LINES.md` used here. Its separate hyperplane/completion theorem is not needed for the displayed sieve estimate. 

The inherited first Gram basis is the determinant-one presentation of $\begin{pmatrix}x&y\\y&M\end{pmatrix}$ as $g^t\operatorname{diag}(1,-2)g$. In the source note's proof this follows from primitiveness, discriminant 8, and narrow class number one of $\mathbb Q(\sqrt 2)$. Subsequent finite-field counting and sieve details are in [CONTACTS.md](fiber166/CONTACTS.md). No earlier large computational exclusion, Vojta-based private-support result, or moving prime-stream claim is required for the count or the proof that the example is an empty level. The historical reference to the earlier excluded range is contextual; the enclosed checker independently gives the explicit level exclusion.

The second note explicitly invokes effective abc in the [OpenAI source](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/ABC/Effective/Main.lean) and credits the comparator's [height-bound argument](https://github.com/elliotglazer/diophantine-z-q/blob/main/src/HeightBound.lean#L28-L93) for its primitive-triple method. The concrete identities and estimate for the two benchmark polynomials are not being claimed as independently verified Lean theorems. Its earlier surface heights and December gap estimate are comparisons, not premises of the new estimate.

Original proof context (at source pin `b3add2b10568814ef4824be327fc3ba8287d01ae`): `papers/10-Signed-Cubic-Equations/fiber166/ORBITS.md`, `fiber166/MIXED-LINES.md`, and `research/tensor-galois/diophantine/Tangent-Tensors.tex` §17 (the first Gram basis).

### December 24 parity and branch continuation

[PARITY.md](fiber166/PARITY.md) independently spells out the upper sieve, complement test, reciprocity and conditional prime-values construction. Its §7 explicitly uses [the elementary moving split-direction estimate](fiber166/SPLIT.md), included in exact source form with its checker. The parity premises on the actual integral surface used by SPLIT ($x\equiv2\pmod{16}$ and $M$ odd from $xM=y^2-2,\ y\equiv2\pmod4$) also follow from the residues in the [fifth-cubic window correction](../../drafts/FIFTH-CUBIC-WINDOW-CORRECTION.md). The broader historical linked notes in SPLIT and in the Pell guide are not distributed here. The general-direction estimate (6) uses the earlier [line-height argument](fiber166/SHARED.md#the-line-estimate) and its cited effective Vojta input. The source record and finite replays do not constitute independent specialist review of the manuscript proofs.
