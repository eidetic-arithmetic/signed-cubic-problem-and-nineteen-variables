# A rank-one bilinear term with a general ternary summand

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The earlier separated theorem](../noncones/mixed-proof.md#the-theorem) · [The short divisor estimate](strip.md#the-estimate)

## The decision

**Theorem.** Let
$$
    F(x,u,v,w)=G(x,u)+a u v+H(v,w),
       \qquad x\in\mathbf A^4,\quad w\in\mathbf A^2,\quad a\ne0 ,
$$
with rational coefficients, $u,v$ scalars and $G,H$ cubics. Suppose

1. $G_3(x,0)$ is projectively smooth, and at every critical point of $G_3(x,1)$ the four by four Hessian has rank at least two.
2. $H_3(0,w)$ is squarefree.
3. On the smooth affine locus of
   $Y:\ J(x,x',u)=G(x,u)-G(x',u)=0$
   some linear function has at least two distinct nondegenerate critical points over the algebraic closure.

Then integral solubility is decidable on every full rational lattice coset. Smooth local integral points everywhere give a positive weighted asymptotic of order $P^5$ on a scalar subprogression, with a saving of a fixed positive power of $\log P$. The points are Zariski dense and one can prescribe arbitrary finite approximations to smooth local integral points.

Condition 3 is a finite algebraic test and holds on a nonempty Zariski open of the quinary coefficients. Thus for every quinary block on that open the only test on the ternary block is its **binary** top. In particular no separation of $v$ from the other two variables of that block is needed.

### Testing the quinary coefficients

Condition 3 holds if at two distinct smooth points the gradients are proportional and the Hessians restricted to the respective tangent spaces are nonsingular. This is equivalent by the Lagrange multiplier test. In the use of condition 3 the linear function is nonzero since a zero function has degenerate Hessian. Test the conditions by elimination, for instance with the bordered Hessian. They survive every invertible affine change on $Y$.

For example take
$$
  G(x,u)=\sum_{i=1}^4(x_i^3+u x_i^2)-4x_1+u^3 .
$$
All critical Hessians in condition 1 are invertible. Put $r=(1,1,1,1)$ and use the two points $(r,-r,0)$ and $(-r,r,0)$. They have gradient $(g,-g,0)$ with $g=(-1,3,3,3)$. At the first the Hessian has diagonal blocks $6I,6I,0$ and last column $(2r,2r,0)$. Its restriction to the common tangent space is nonsingular. On the difference of the two four-blocks one restricts a scalar matrix to $g^\perp$, and on the sum and last variable the Schur complement is nonzero. At the other point the Hessian changes sign. The two points persist for general coefficients and general linear function by the invertible bordered Hessians, or the implicit function theorem and constructibility. The other tests hold on nonempty opens as well. For a ternary example one may take $H=v^3+w_1^3+w_2^3+vw_1w_2$. The origin is a smooth integral zero of $F$ over every local field. The mixed ternary top cannot be separated by a shear of $w$ preserving $v$, since the derivatives of the binary top span only $w_1^2,w_2^2$.

## A logarithmic saving for the first moment

Use the scalar progression, weights and notation of the [nonary collision argument](../noncones/mixed-proof.md#the-nonary-collision-mean), writing $J'$ for the transformed collision. We show that on the complement $\mathfrak m$ of the same major arcs,
$$
  \sum_u W(u/P)\int_{\mathfrak m}
    \left|\sum_x W_0(x/P)e(\alpha G'(x,u))\right|^2\,d\alpha
                       \ll P^6(\log P)^{-\gamma}                 \tag{1}
$$
for some fixed $\gamma>0$.

Here condition 3 ensures that the rank $R$ in the [ordinary Fourier calculation](../../affine-nine/fourier.tex#L142-L237) is at least two. Indeed for a general linear function the two distinct nondegenerate critical points persist, as above with $G$ fixed. Each contributes one to the rank by isolated vanishing cycles, and the other contributions are nonnegative. Distinct critical values are unnecessary. Thus on a positive-density set of ordinary primes the [fourth moment proposition](../../affine-nine/fourth.tex#L1-L18) gives
$$
                       \mathbb E_p |G_p|\le 1-\delta
$$
for a fixed $\delta>0$, where $G_p$ denotes the normalized prime factor restricted to level zero. To pass from the conical open in that proposition to all level-zero frequencies, use their uniform bound and the $O(1/p)$ proportion outside the open, decreasing $\delta$. At the other ordinary primes the first absolute moment is at most one by Parseval as in the collision argument. These bounds hold for any unit multiplying the frequency. The fixed scalar progression contributes only such a unit and a character at these primes.

### Keeping the saving in a short box

For $q\asymp X$, $B=X^{1/3}$ and any box of radius $B$ centered at $v_0$ in nine frequency coordinates we claim
$$
 \frac1{XB^9}\sum_{q\asymp X}\sum_{v\ne0\ \mathrm{in\ box}}
 q^{-5}|S_q(v;J')|
   \ll (\log(2X))^{-\gamma_0}
                + X^{-\sigma}(1+|v_0|/B)^\epsilon              \tag{2}
$$
with $\gamma_0,\sigma>0$. The analogous bound on a concentric box of radius $L_0\le B$ has the first term multiplied by
$(\max(L_0,X^{1/4})/B)^9$.

We detail the change to the [ordinary prime and tightness estimates](../../nonary/mixed.tex#L145-L249). As verified for this $J'$ in the [collision proof](../noncones/mixed-proof.md#the-nonary-collision-mean), for the exceptional product $b$ of fixed and high powers, exact squares and positive levels, the part $b>X^{1/20}$ costs the second term in (2). For smaller $b$, write $q=b k$ with $k$ squarefree and prime to $b$. Complete the exceptional factors in classes modulo $b$. The resulting complete first moments divided by $b$ are summable over $b$ by the same tightness proof. The ordinary factors are to be averaged on each class, of box radius at least $X^{1/5}$ after the indicated enlargement.

For each $k$ order its distinct prime factors increasingly, stopping just before the product would exceed $X^{1/5}$. Completing the included factors costs a bounded box enlargement and gives the product of their first absolute moments. The remaining $h$ factors cost $K^h$ for fixed $K$, and the [ordinary lemma](../../nonary/mixed.tex#L148-L187) bounds the mean of $K^{2h}$ over $k\le U$ by a constant, uniformly for $U\le2X$. All bounds are independent of the fixed CRT multipliers and the class modulo $b$.

Let $z=X^{1/(\log\log X)^2}$. Except for a proportion $O_A((\log X)^{-A})$ of $k\le U$, every prime factor through $z$ is included. Indeed the product of distinct such prime factors exceeds $X^{1/5}$ on the exceptional event. Markov with $\lambda=1/\log z$ bounds its proportion by
$$
    X^{-\lambda/5}\prod_{p\le z}(1+(p^\lambda-1)/p)
                                  \ll X^{-\lambda/5}.
$$
Off the event the completed factor is bounded by the multiplicative function $f(k)$ with $f(p^j)=1-\delta$ on the saving primes up to $z$, and one elsewhere. For $U\asymp X/b$, the mean of $f^2$ is $\ll(\log X)^{-\gamma_1}$ for some $\gamma_1>0$. Indeed
$$
 \sum_{k\le U} f(k)^2\log k
   \le \sum_{m\le U} f(m)^2\sum_{p^j\le U/m}\log p
   \ll U\sum_{m\le U} f(m)^2/m.
$$
Use the Euler product through $U$ and the positive prime density, which gives $\gg\log\log z$ for the reciprocal sum on the saving primes. Divide by $(\log U)/2$ for $k>\sqrt U$ and bound smaller $k$ trivially. Cauchy–Schwarz with the $K^{2h}$ bound gives the required logarithmic saving on the ordinary factors. This proves (2).

### Summing the real weights

Insert (2) into the [nonary dyadic calculation](../../nonary/circle.tex#L126-L216). In detail write $Q=P^{3/2}$, $Y_0=Q/X$, $T\ge1$ for the real frequency dyad, $V=XT/P$. For $V\ge B$ the bound after summing $T$ is $O_\epsilon(Y_0^{-1/6+\epsilon})$ times the saving in (2), including the small translation growth in the second term by the same box summation. For $V<B$ it is enough to sum
$$
    T^{-5/2}\big((V/B)^9(\log(2X))^{-\gamma_0}+X^{-\sigma'}\big)
                                      \min(1,V)
$$
with a possibly smaller $\sigma'>0$, absorbing the enlargement to $X^{1/4}$ in the power term. The first part sums over $T$ to $O(Y_0^{-5/3}(\log(2X))^{-\gamma_0})$. In both ranges $X\ge P^{1/2}$ gives the desired saving by dyadic summation. For smaller $X$, the $Y_0$ powers save a power of $P$ and in the last term one can use $\min(1,V)\le XT/P$.

The zero frequency also has a power rate of convergence. The singular series has a power margin as in the collision proof, and $J_P(t,0)$ of the cited real calculation decays rapidly in $t$ by the nonvanishing gradient. For $q\le Q^{1/2}$ one may replace the [classical Fourier kernel](../../nonary/circle.tex#L64-L105) by one up to a power error on $|t|\le Q^{1/4}$ by [isolation of one fraction](spacing.md#isolation-of-one-reduced-fraction), including the normalization factor $\gamma_Q=1+O_A(Q^{-A})$. The cutoff is one on the support of the real calculation. The remaining real density differs by $O(P^{-1})$ from its limit by smooth change of coordinates. The identical main term on the ordinary major arcs has power error by the [major arc argument](../../../../research/cubic-norm-strips/bridged.md#major-arcs). Subtracting as in the [collision proof](../noncones/mixed-proof.md#subtracting-the-major-arcs) proves (1).

## Completing the count

The [scalar progressions in the earlier mixed theorem](../noncones/mixed-proof.md#progressions-real-boxes-and-the-decision) apply. The top of $H$ has affine critical dimension at most one since the two $w$ derivatives have no common projective zero at $v=0$. Thus the full top has critical codimension at least six, sufficient for the major arc proof and geometric integrality. Projection to $(x,u)$ is dominant, so smooth local points can be chosen with nonzero $x$ derivative and invertible $x$ Hessian. Translating the coupling contributes only terms in one variable and a constant. In the collision the extra term depending on $u$ cancels.

For the real weights choose $u=v=0$, $w$ as in the [strip estimate](strip.md#the-estimate), and $x$ with $G_3(x,0)\ne0$ and invertible Hessian in $x$, scaling $x$ to match the opposite value. These give a smooth zero and a smooth diagonal point of the leading collision with invertible eight-row Hessian minor. Small product supports now meet both sets of real conditions.

By Cauchy–Schwarz in $(u,\alpha)$ the minor arcs cost at most the square root of the product of (1) and the [ternary bound](strip.md#the-estimate). This gives $O(P^5(\log P)^{-\gamma/3})$. The full major arcs give the positive main term with power saving. Zariski density, finite approximation and the decision follow by the same subprogressions and singular-prime test as in the earlier theorem.

Condition 3 is used only to obtain a logarithmic rate from the ordinary primes. The proof does not cover a general noncone in eight variables or arbitrary bilinear rank.
