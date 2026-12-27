# Independent large prime factors at any fixed number of affine forms

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The three shifts and their scores](tail-marginals.md) · [Consequence for the means](relaxed-marginals.md) · [Two full clean sites](pair-asymptotic.md)

For $Y\ge 1$ put $R_Y(m)=\prod_{p>Y}p^{v_p(m)}$. Fix pairwise nonproportional integer affine forms $L_i(n)=a_i n+b_i$ with $a_i>0$, $1\le i\le k$. Fix $\eta>0$ and a bounded periodic function $c$. Write $\mathbb E_X$ for the uniform average over integers in $(X,2X]$.

**Theorem.** Let $A$ be any complex function bounded by one. For $2\le i\le k$ let $B_i$ be any functions bounded by one, subject to
$$
 B_i(dm)=B_i(m)\qquad(m\ge 1)
 \quad\text{eventually for each fixed positive integer }d.             \tag{1}
$$
The functions can depend on $X$. Then, with $a_X=\mathbb E_X A(R_{X^\eta}(n))$,
$$
 \mathbb E_X c(n)
  \big(A(R_{X^\eta}(L_1(n)))-a_X\big)
  \prod_{i=2}^k B_i(L_i(n))=o(1).                                   \tag{2}
$$
One may restrict the average to any fixed subinterval in the variable $n/X$, keeping the original normalization. In particular (1) permits arbitrary tests of $R_{Y(X)}$ for **any** $Y(X)\to\infty$ at the other forms. Using (2) successively gives a product of the individual means for arbitrary tests of the entire parts above $X^\eta$ at all $k$ forms, times the mean of $c$. This includes tests of prime names and powers.

The estimate is for products of bounded functions, with absolute error $o(1)$. It does not give a relative error when the density of a conditioning event tends to zero. See the [application](relaxed-marginals.md) for the relevant loss here.

## Direct deduction from Pouly

This is a case of B. Pouly, [*An inverse theorem for affine correlations of multiplicative functions*, v1, §3, last paragraph on p. 10](https://hexagonmath.org/pdf/2612.02133v1#page=10). The product assertion needed for the three shifts also follows immediately from [his Theorem 1.4](https://hexagonmath.org/pdf/2612.02133v1#page=3), which even permits separate Liouville signs. The GRH input is given below.

Indeed one can use in (2) **any** first cutoff $Y_1$ between $\exp((\log X)^a)$ and $X$ with $a>0$ fixed. Take the small-prime phase $\omega=1$ in [Pouly (3.1)–(3.4)](https://hexagonmath.org/pdf/2612.02133v1#page=8), with cofactor test $A$. The trivial character and zero height are a candidate at distance zero. Then $F^\#=1$ and the subtracted constant is the ordinary mean through $X$ of $A(R_{Y_1})$. The conclusion of §3, using [Propositions 2.1 and 2.2](https://hexagonmath.org/pdf/2612.02133v1#page=5), removes the centered remainder against the other functions by (1). Applying the same conclusion to the identity form alone on $(X,2X]$ changes the subtracted constant to the dyadic mean at cost $o(1)$. Use $Y_1=\min(X^\eta,X)$, ignoring any undesired factors in the test. This proves (2).

The following alternative proof records which uniform estimates are needed when one starts directly from the centered divisor expansion at a fixed power cutoff.

## The ordinary-correlation input

We use the proofs in V. Vojdanovski, [*Ordinary Chowla correlations of all orders*, version 2](https://hexagonmath.org/pdf/2612.02033v2), abbreviated V. We specify the changes, since the Liouville conclusion of V alone would not imply (2). The prime sum input of V §A.20 uses Dirichlet GRH, supplied by [OpenAI, *The extended Riemann hypothesis for Dedekind zeta functions*, Corollary 1.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L85-L119).

Here is the version of the local-to-global argument we need. Let $u_1,\ldots,u_k$ be real functions with values in $[-1,1]$ satisfying (1), allowed to vary with $X$. Suppose that for $s=\max(2,k-1)$ the first one satisfies
$$
 \lim_{H\to\infty}\limsup_{X\to\infty}
   \mathbb E_{rX<m\le 2rX}
    \|(u_1(m+j))_{0\le j<H}\|_{U^s[H]}=0
                  \qquad(r>0),                                    \tag{3}
$$
with the uniform cube convention of V, Theorem 2. We require the bound after the inner upper limit to tend to zero uniformly in $r$ in the sense
$\lim_{H\to\infty}\sup_{r>0}\limsup_{X\to\infty}=0$.
Then
$$
            \mathbb E_X c(n)\prod_{i=1}^k u_i(L_i(n))=o(1).         \tag{4}
$$

We give details of this consequence of [V §§1–2](https://hexagonmath.org/pdf/2612.02033v2#page=8) and Parts I–II.

* In the ordinary law of V (3) record a vector in the compact cube $[-1,1]^k$ at each rational site $h$. For $m+h>0$ use the numerator in lowest terms as argument at that site. After passing to a subsequence the harmonic measures on each compact interval of positive time have a joint limit on time $m/X$, the profinite residue and these countably many vectors. Fixed values may be used at nonpositive arguments. The shift and dilation identities in V (3) hold, now with **no sign** in the dilation rule. In fact, for a fixed $d$, multiplication of a rational number by $d$ multiplies its reduced numerator by a divisor of $d$. Condition (1) applies simultaneously to those finitely many divisors. This proves the identities on all fixed continuous cylinders. The countably many fixed dilation identities hold together on the limit space.
* At each site take the conditional means of all coordinates given time, residues and all the **other sites' vectors**. The hiding argument of V Lemma 3 applies to each coordinate. Its finite queries now return a vector, and its collision bound $|E||J|/w$ for a forbidden set $E$ and query set $J$ is unchanged. Its factors $\lambda(d),\lambda(q)$ are all $1$ by the dilation rule. Each such mean is measurable outside any fixed finite set of sites with the base retained. Consequently in a product at distinct sites we may replace the readings successively by their conditional means. The conditional expectation of a reading given the base and the whole field of conditional means is its own conditional mean.
* The recovery in [V Proposition 4, §§3–7](https://hexagonmath.org/pdf/2612.02033v2#page=15) can use a **common prime scale** $P$ for all coordinates. To see this, adjoin an independent uniform tag $i\in\{1,\ldots,k\}$ to the base, fixed by shifts and dilations. Recover the single scalar conditional mean at site zero selected by the tag, giving every query access to the vector there. In V Theorem 7 and Proposition 9 approximate this scalar in $L^2$ by a table on the tag, time intervals, a finite residue and finite partitions of the vectors at finitely many exterior sites. These tables are dense by generation of the conditioning field. Use the union of the query sets and a common finite partition of the cube. In the count following the sampling estimate on p. 17 one records the tag once and a symbol from a fixed finite alphabet per retained index. The logarithmic cost is still $O(1+(1+H\mu\theta/U)\log H)$, in the notation there. The Haar slice identities hold also conditional on each tag. The subsequent row estimates use scalar readings in $[-1,1]$, their covariance under dilation and the resulting dictionary bounds. In particular the row readings in §§5–6 carry factor $1$ in place of $\lambda(d)$, the last substitution in §6.3 uses $F(D_p x)=F(x)$, and the reconstructed observation in §7 uses factor $1$ in place of $-\lambda(d)$. The normalization by the averaged prefix weight is unchanged. This gives the recovery error (6) averaged over the tag, so each of the finitely many errors tends to zero at the **same** $P$. The dictionary works at each tag.
* For the first coordinate use [V Proposition 5, §§8–12](https://hexagonmath.org/pdf/2612.02033v2#page=30). Its input (58) follows from (3) by the dyadic covering in §9, using the indicated order of the supremum in $r$. A finite word at each fixed length suffices in the passage to the law. In §10 use the positive average of the dilation operators instead of its negative, and in §11 multiply the adjoint rows and their approximants by $-1$ relative to the negative-average convention. The inner products of two rows and all norm comparisons are unchanged. The change of variables in (70) uses factor $1$. These are exactly the changes from $X_0\circ D_p=-X_0$ to $X_0\circ D_p=X_0$. Conditional Jensen in V Lemma 6 now applies to the full vector field of conditional means just described. Recovery and the deletion estimate (8) give small local $U^s$ for the first recovered word.
* Finally in [V (9)–(12)](https://hexagonmath.org/pdf/2612.02033v2#page=12) use the respective recovered words at the distinct sites. For deletion of $K_p$ the product of a bounded number of the dictionaries still has logarithmic size $o(P/\log P)$. In the prime comparison all functions besides the prime weight are bounded. After passage to the periodic prime model and absorption of its frequencies, distinguish the **first** word, translated to start at site zero. This is the only word requiring (3), since the remaining forms are eliminated by Cauchy–Schwarz. For $k=1$ use the linear twist estimate there. Clearing denominators of $b_i/a_i$ costs only a fixed periodic test as in V p. 13. Rescaling the time window by any fixed constant keeps the same sequences at the original $X$ and just rescales the time coordinate. Condition (3) covers all such windows. This proves (4) with fixed interval restrictions as well.

All prime scales and composite divisors in this part of the argument are selected **inside the limit law**. No rate for (1) relative to their sizes has been used. We deal separately with the growing primes in the proof of (3).

## Uniformity of a centered divisor sum

Fix $\epsilon>0$. Consider
$$
 U_X(m)=\sum_d c_d\left(\mathbf1_{d\mid m}-1/d\right),\qquad
 d\le X^{1-\epsilon},\qquad p\mid d\ \Longrightarrow\ p>X^\eta,     \tag{5}
$$
with the $c_d$ chosen from a fixed finite set of real numbers. The term $d=1$ vanishes. The support has
$\sum_d 1/d=O_\eta(1)$ by the Euler product from $X^\eta$ to $X$. On $m\le X^2$ the number of contributing divisors in the first sum is at most $2^{2/\eta}$ by counting large prime factors with multiplicity. Divide by a fixed common bound for $|U_X|$ on this range and clip to $[-1,1]$ on **all** positive integers. Call the result $u_X$. It is invariant on multiplication by every prime through $X^\eta$, even off this range. On fixed compact time windows a symbol can be the multiplicity of each nonzero coefficient among contributing divisors, from finitely many choices. Pass to a subsequence on which the bounded subtracted constant converges. The symbols are unchanged under the fixed multiplications in the preceding argument.

We claim (3) for $u_X$ at every fixed order. In fact for any fixed $r>0$, any $X\to\infty$ and any lengths tending to infinity up to $rX$, the average tends to zero on $(rX,2rX]$. We use the proof of [V Theorem A.1](https://hexagonmath.org/pdf/2612.02033v2#page=40) with the following changes.

1. In [Part A.I, (A.2)](https://hexagonmath.org/pdf/2612.02033v2#page=43) use the positive prime rule. With the two broad marks of §A.16 the norm bound for every $Z\ge1$ follows from $|u_X|\le1$ and precisely the second moment of the marks on p. 65. The marks are disjoint from the primes in (A.2). Lemma A.3 uses the positive $U_j$ so that substitution again gives the marked sum. In Lemma A.5 the replacement $U\mapsto -U$, $C\mapsto-C$ leaves (A.14) unchanged, including the cost and support since a wave allows any constant phase. The approximation in Parts A.II–A.III involves only the tests. Thus Theorem A.2 transfers the pairing at every step with the same bounds.
2. In [Part A.IV, §§A.16–A.17](https://hexagonmath.org/pdf/2612.02033v2#page=64) use $u_X$ in all the marked sequences, without changing $X$ in (5). The two broad ranges lie below fixed powers of $\log(rX)$, chosen after a putative fixed positive lower bound. All primes in (A.2) and both ranges are therefore below $X^\eta$ for large $X$. Removing the last prime in (A.40) gives precisely the identity with positive $U$. Repetitions are allowed. The intermediate scales are $X^{1+o(1)}$ by $Z_i=Z_0 H_i/H_0$, $H_i\le(\log\log(rX))^{12}$ and the fixed number of further levels. The numerical norm argument of Part A.IV therefore needs the marked estimate A.16 at these scales.
3. In [V Theorem A.16 and Part A.VI](https://hexagonmath.org/pdf/2612.02033v2#page=80) write $Z=X^{1+o(1)}$ for the height in that theorem. Its upper ranges give $\log Q+j\log(2P)=O((\log\log Z)^2)$, so all mark primes are still below $X^\eta$. The Cauchy estimate at the start of [§A.34](https://hexagonmath.org/pdf/2612.02033v2#page=94) uses $u_X(qm')=u_X(m')$ and $|u_X(m')|\le1$. The other factor is the same positive $\nu(m')$. The graph, orbit comparisons and weight estimates have no dependence on the arithmetic sequence. It remains to give the input replacing the Liouville estimate in [the Archimedean estimate, pp. 92–93](https://hexagonmath.org/pdf/2612.02033v2#page=92).

In that last step divide by the gcd with the periodic modulus, a number below $P$, and extract the marked prime from $W$. Both extractions preserve $u_X$. The two polynomials in the Plancherel estimate have the same prime factor $D_1$ and residual factor $D_2$ with $u_X$ in place of $\lambda$. Their product now has positive sign. The GRH estimate of $D_1$ is unchanged and the mean square of $D_2$ uses only the upper bound by $\nu$ on its coefficients. At $|s|\le(\log Z)^{C_3}$ the proof needs arbitrary log savings on $D_2$ for each fixed $C_3$. Expand the ordered tuples of $\nu$ and divide by their product. Invariance applies, and the normalized reciprocal weights sum to one. It suffices to bound
$$
    \frac1M\sum_{m\in J} U_X(m)\chi(m)m^{is},
       \qquad M=X^{1+o(1)},\quad J\subset[M,40M],                    \tag{6}
$$
for any character of period $b\le(\log Z)^{O(1)}$. Here clipping does nothing since $40M<X^2$. For each $d$ coprime to $b$ the periodic function
$\chi(m)(\mathbf1_{d\mid m}-1/d)$ has interval sums $O(b)$. Count in each residue modulo $b$ and use CRT. Every $d$ in (5) is coprime to $b$. Partial summation thus bounds (6) by
$$
       O\left(\frac{b(1+|s|)}{M}\sum_{d\le X^{1-\epsilon}}|c_d|\right)
                     \ll X^{-\epsilon+o(1)} .
$$
This supplies all the required savings. The remaining Plancherel tail and passage to maximal intervals on p. 93 use only the same prime bound and moments of the marks. This proves the marked estimate, hence the claim by Part A.IV.

For clarity, the uniformity in $r$ needed in (3) follows by a diagonal argument. Otherwise choose $H_j\to\infty$ and $r_j>0$ with inner upper limits bounded below. For each $j$ take $X_j$ sufficiently far out to retain a fixed lower bound with $r_j X_j=X_j^{1+o(1)}$ and $H_j\le r_j X_j$. All arguments above apply at these heights. This gives a contradiction.

## From divisor tests to prime factors

We finish the proof of (2). Round the real and imaginary parts of $A$ to fixed finite meshes and expand by linearity, likewise for the $B_i$. Write $R=R_{X^\eta}$. Möbius inversion gives
$$
 A(R(m))=\sum_{d\mid m,\ R(d)=d} c_d,\qquad
 c_d=\sum_{e\mid d}\mu(d/e) A(e).
$$
For $d\le C X$ and fixed $C$ these coefficients belong to a fixed finite set by the bound on the number of large prime occurrences. Truncate at $X^{1-\epsilon}$ with $0<\epsilon<1/4$. The pointwise error on $m\le CX$ is bounded in terms of $\eta$ and vanishes unless $R(m)>X^{1-\epsilon}$. The exceptional integers, even counted over all $m\le CX$, number
$$
       \ll_{\eta,C} \sum_{b\le CX^\epsilon}\frac{X}{b\log X}
                \ll_{\eta,C} X(\epsilon+1/\log X).
$$
Indeed write $m=bR(m)$ and use the elementary upper sieve for integers through $CX/b$ free of primes through $X^\eta$, sifting only through $X^{\min(\eta,1/10)}$ if needed. Each affine form is injective. The same bound applies in computing the unshifted mean, where the sum of rounding errors for truncated divisors is $O_\eta(X^{1-\epsilon})$ before division by the length. Thus we may subtract $\sum_{d\le X^{1-\epsilon},\, R(d)=d} c_d/d$ in place of $a_X$ within these errors.

The resulting centered factor is just (5) on the affine interval. Apply (4), then let $\epsilon$ tend to zero and refine the meshes. This proves (2). ∎
