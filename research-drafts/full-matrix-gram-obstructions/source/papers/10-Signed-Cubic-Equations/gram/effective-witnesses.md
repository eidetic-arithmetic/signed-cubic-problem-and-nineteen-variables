# Computing the finite-witness definition and shortening every tuple

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The fixed-field proof](real-witnesses.md#one-polynomial-for-a-fixed-totally-real-field) · [The tower version](stable-witnesses.md#uniformity-from-a-rank-one-curve) · [Finite checks](check_effective_witnesses.py)

## Effective choice and a prescribed exponent

**Theorem.** Given a totally real number field $K$ and a positive rational $\epsilon$, one can compute an integer polynomial $D(x,\mathbf z)$ of degree at most four defining $\mathbf Z$ with finite witnesses on every unital subring of $\mathcal O_K$. The witnesses exist already over $\mathbf Z$ when $x=n\in\mathbf Z$. For every solution over $\mathcal O_K$,
$$
                       \max_i h(z_i)\le C(K,\epsilon)(1+|n|)^\epsilon.       \tag{1}
$$
Here $h$ is absolute logarithmic height, and one may compute the constant. This includes every slack, every quotient, and every variable used to reduce to quadratics. The variables, coefficients and constant may grow as the exponent decreases. This statement concerns the test for being a rational integer. It gives no computable size bound on witnesses to membership in a general c.e. set.

The [tower polynomial](stable-witnesses.md#the-equations) has the same strengthening with $e,\epsilon$ in place of $K,\epsilon$, uniformly for every totally real algebraic extension in its hypotheses. Finiteness in the tower case still uses the Northcott hypothesis or joint height finiteness there. No algorithms for recognizing the field hypotheses on an infinite extension are required.

## Finding every height direction

Use [the curve and $T_1$ of the fixed-field proof](real-witnesses.md#integral-coordinates-for-the-elliptic-height) over the totally real Galois closure $L$. A real basis for the Mordell–Weil space, represented by points and containing $T_1$, suffices. We do not need a saturated group basis.

For rational primes $p$ compute
$$
       s_p=\dim_{\mathbf F_p}\operatorname{Sel}_p(E/L)
                     -\dim_{\mathbf F_p} E(L)[p].
$$
The Kummer sequence gives $s_p=r+\dim_{\mathbf F_p}\operatorname{Sha}(E/L)[p]$, where $r$ is the desired rank and $\operatorname{Sha}$ denotes the Tate–Shafarevich group. By [OpenAI, *Finiteness of Tate–Shafarevich groups*, Finiteness theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L167-L183), $s_p=r$ for all but finitely many primes. Enumerate points and certify independence by positive definiteness of their canonical height pairing, dovetailing over tuples and precisions. Stop when the length of an independent list through $T_1$ reaches a computed upper bound $s_p$. We need no bound on the exceptional primes.

For clarity the finite computation at any one $p$ can be performed this way.

* Mark the places over $p$, the bad places and infinity. Outside them the Kummer condition is unramified. Multiplication by $p$ on the good model is finite étale, and the equality with the unramified condition follows by reduction and Lang's theorem over the residue field.
* Over the splitting field of $E[p]$ a cocycle unramified off this set restricts to a homomorphism into the constant group $E[p]$. Its kernel is normal over $L$ by equivariance. Thus the class factors through a Galois extension of degree at most $p^2[L(E[p]):L]$ unramified off the set. There are effectively finitely many to try. For example the standard local different bound $e-1+v_{\rm top}(e)$ at ramification index $e$ gives a discriminant bound. Enumerate by effective Hermite–Minkowski, take the compositum of the resulting fields with the torsion field and compute cocycles modulo coboundaries on that finite group. Inflation is injective since the kernel acts trivially on the coefficients.
* At a marked place use a completion $M_w$ of the finite Galois compositum over $L_v$ and its decomposition group $D_w$. For a representative cocycle $c$, the local condition is
  $$
                 \exists Z\in E(M_w)\quad \sigma Z-Z=c_\sigma
                                  \quad(\sigma\in D_w).
  $$
  Indeed a trivializing point over the algebraic closure of $L_v$ is fixed by the kernel fixing $M_w$. This is a finite system over $L_v$ in field coordinates. One can use decision for real closed or $p$-adic fields. Equivalently the equations descend the smooth proper curve by a translation cocycle. Search simultaneously for a smooth Hensel neighbourhood and a finite congruence obstruction on a projective model at a finite place. Smoothness in characteristic zero gives the first search for a point even at bad reduction, using a sufficiently accurate approximation relative to a nonzero Jacobian minor. Compactness gives the second for no point.

The canonical heights in this procedure are computable with bounded tails. The degree-four duplication map on the $x$-line gives $|h(x(2P))-4h(x(P))|\le c$ with effective $c$ by the coefficient bounds and a resultant identity for the two coprime homogeneous forms, using the height of infinity $0$. Thus $4^{-j}h(x(2^j P))/2$ has geometric tail at most $c\,4^{-j}/6$. Polarization gives the pairing to arbitrary precision. This also supplies the uniform height errors in [the fixed-field comparisons](real-witnesses.md#integral-coordinates-for-the-elliptic-height).

## Effective inequalities and all auxiliary coordinates

Here are the remaining choices in [the fixed-field construction](real-witnesses.md#finite-witnesses-for-inequalities-and-norm-comparisons).

* Use an integral basis for a bound on the additive covering radius. Minkowski's bound supplies a list of integral ideals hitting all classes. Take a common multiple of their norms for the integer $m$ in the projective coordinates. No choice of a generator of every ideal is required.
* Enumerate independent units up to full logarithmic rank, using certified nonzero determinants after one coordinate is omitted. Their squares span a full lattice even without a fundamental system. Rounding gives an explicit bound on every centered log coordinate and hence an integer upper bound on conjugate ratios. For the positive cones enumerate finite collections of integral rays and test coverage of the closed bounded ratio region on the positive unit sphere by their open simplicial cones. This is real algebraic decision, using the integer ratio bound. List the integral remainders in each bounded parallelepiped. Sign representatives and a unit with one distinguished large conjugate can be found by enumeration.
* With a point basis as above, bound the smallest eigenvalue of its height Gram matrix below by a positive rational. Consequently the lower and upper bounds in [the Pell index argument](real-witnesses.md#both-bounds-on-the-pell-index) are effective. Choose the integers $M,b$ in its completeness proof with strict margins on the leading coefficients. The nonzero linear and quadratic growth coefficients and effective bounded errors give a common explicit threshold. The choice of $t_0$ needs only power versus logarithm comparisons with known constants. The finite initial range is covered by adding **all** integer inputs of modulus at most the threshold by separate equalities. One need not decide which already occur in the other branch.

For the tower version the rational point and its height are fixed. Choose the neighbourhood in [the existence argument](stable-witnesses.md#existence-and-sizes) by a real algebraic neighbourhood search separating it from its translate. The same effective errors give $C_1,C_0$ and a sufficient finite initial range. The equations of the fixed multiplication and translation graphs are computable, for instance by projective closure of their rational formulas on the dense open of definition followed by restriction to the stated charts.

In the fixed-field construction before shortening, every integer input $n$ gives
$$
    \log t\ll 1+|n|,\quad
    \log N(H),\ \log N(H_{\pm i}),\ \log N(1+Y^2)
                       \ll 1+n^2 .
$$
Indeed the recovered Pell index is the input. All conjugates of the Pell quantities are bounded in logarithmic size by $O(1+n^2)$, by the power formula at the distinguished place and the norm-one equation elsewhere. The lower bounds on each conjugate of the projective sizes then give the same estimate for each conjugate of every numerator, denominator and Bézout coordinate. The ordinate code satisfies a monic quadratic. Quotients by nonzero elements preserve the height estimate by $h(1/z)=h(z)$. The comparison units satisfy $u^2 S\preceq C_0 T$ with totally positive algebraic integers $S,T$ already of bounded height, so $2h(u)\le\log C_0+h(T)+h(S)$. The zero tests, positivity witnesses and all remaining slacks are bounded the same way from their displayed inequalities, with a fixed constant for each coefficient. In [the change to integer coefficients](real-witnesses.md#integer-coefficients-and-simultaneous-subrings) every conjugate recombination has this height bound since the input is a rational integer. Applying the inverse of the fixed embeddings matrix preserves it. All additional product gates are determined by fixed polynomials. This proves
$$
                      \max_i h(z_i)\ll_K 1+n^2 .                    \tag{2}
$$
The analogous starting exponent for the tower construction is four. Both bounds concern **every** witness. Being able to find one small representation would give no such restriction on the rest.

## Shortening the test

This last step works over any family of totally real algebraic integer rings. Assume an integer predicate with ordinary integer witnesses and a bound $C(1+|n|)^a$ on all logarithmic witness heights. Fix an integer $s\ge1$ with $a/s\le\epsilon$. Use the old predicate on $b,d_0,\ldots,d_{s-1}$, requiring
$$
 \begin{gathered}
   x=\sum_{i=0}^{s-1} d_i b^i,\qquad b\ge 2,\qquad |d_i|\le b-1,\\
                   (b-1)^{2s}\ \le\ 1+x^2\ \le\ b^{2s}.
 \end{gathered}
$$
Express each weak inequality by four squares of the slack. The input must be an integer by the first equation. For integer $x=n$ use $b=\max(2,1+\lfloor|n|^{1/s}\rfloor)$ and the ordinary digits of $|n|$ with a common sign. Indeed $|n|\le b^s-1$ and $(b-1)^s\le |n|$ except when $n=0$, which satisfies the displayed tests directly.

In any solution the lower power bound gives $b\le 1+(1+n^2)^{1/(2s)}$. Thus each use of the predicate costs height at most $O((1+|n|)^{a/s})$. All four-square slacks have coordinates bounded by a polynomial in $1+|n|$ at every embedding, so their heights are only $O_s(\log(2+|n|))$. The remaining gates preserve (1). Reduce the system to quadratics using determined variables and take one sum of squares. All constants in the argument are effective given the starting bound. This proves the theorem.

For fixed $K$, (1) also bounds the bit length of each witness in any fixed integral basis by $O_{K,\epsilon}((1+|n|)^\epsilon)$, by inversion of the embeddings matrix. This estimate is in the value of $|n|$. It does not imply a polynomial in the binary input length.
