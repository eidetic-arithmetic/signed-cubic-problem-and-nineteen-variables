# The Simultaneous Reduction of Two Integral Quadratic Forms

*Equality, the two determinant errors, and the cost of varying the direction*  
24 December 2026 · [Pell guide](PELL.md) · [Earlier sieve and branch descent](PARITY.md)

## 1. Which equality is in question?

Put $X=|x|$, $u=3x-1$, $q=3x+1-9M$ and
$$
 G=\begin{pmatrix}x&y\\y&M\end{pmatrix},\qquad
 K=\begin{pmatrix}u&3z\\3z&q\end{pmatrix}.
$$
The integral cubic $uy^2+xz^2=x^3-2$ is equivalent to $\det G=-2,\det K=53$ with integral entries as displayed. Indeed $M=3y^2+z^2-x^2$ in one direction and $y^2=xM+2$, $z^2=x^2-3xM+M-6$ in the other. Write $H=x^2-3xM+M-6$ even before $z$ is given.

The question is whether at a very late first point the arithmetic complexity of one form must pay for a saving on the other. We first keep all the scales of both reduction problems. This gives an exact conservation formula for the rank-one part of the mixed minimum and a separate volume bound for the full minimum. We then construct equality examples. It matters enormously whether we insist that $3z$ be an integer, that the second determinant be exact, or both.

## 2. A conservation formula across all approximation scales

Write $Y=y/x$, $Z=3z/u$. We use bounded slopes throughout, as holds on the cubic. In the intrinsic coordinates of [Diagonal §1](DIAGONAL.md#1-eliminate-the-bases) put
$$
 \phi(R)=(1,Y)R(-Z,1)^t,\qquad
 L(R)=\max(\|R\|_\infty,X|\phi(R)|).
$$
Changing $Z$ by $O(1/X)$ has bounded cost in this norm. Hence on genuine points this agrees up to constants with the integral basis comparison of [Mixed](MIXED.md), for either sign of $x$. We can evaluate it also on records without integral bases. We denote the four successive minima by $\lambda_i$. The linear map replacing $R_{12}$ by $X\phi(R)$ and keeping the other entries has determinant of absolute value $X$ and gives an equivalent norm. Thus $\prod\lambda_i\asymp X$.

For a slope $s$ and real $t>0$ put
$$
 m_s(t)=\min_{(a,b)\in\mathbb Z^2\setminus0}
       \max(|a|,|b|,t|a-bs|),\qquad
 d_s(t)=\log(\sqrt t/m_s(t)).
$$
Write $L_1$ for the smallest mixed cost among nonzero rank-one integral matrices. Then
$$
 \boxed{\quad\log(\sqrt X/L_1)
    =\sup_{t>0}\{d_Y(t)+d_Z(X/t)\}.\quad}                 \tag{1}
$$
Indeed every such matrix is an integral outer product $(a,-b)^t(d,c)$ by extracting the primitive column. Write $A,B$ for the two vector norms and $e,f$ for the absolute linear errors. Its cost is $\max(AB,Xef)$. This equals the infimum of $\max(A,te)\max(B,Xf/t)$. If $Xef\le AB$ choose $Xf/B\le t\le A/e$, reversing the endpoints otherwise. Zero errors follow directly. Interchange the two infima. Taking logarithms proves (1).

Thus a simultaneous gain has to occur on **complementary scales**. In particular if $\lambda_1\ge c X^{1/4}$, every sum on the right is at most $\tfrac14\log X-\log c$. The converse controls only the rank-one part. A full matrix can mix the two errors additively.

There is also a plane test. Fix $(a,-b)^t$ primitive, of size $A$ and error $e$. On its two-dimensional lattice of outer products the norm is comparable to a planar norm with area of the unit ball comparable to $1/(A\max(A,Xe))$. Indeed the square of radius $1/A$ is intersected with a strip of half-width comparable to $1/(Xe)$ through its center. Minkowski in dimension two gives
$$
 \lambda_1\lambda_2\ll A\max(A,Xe).
$$
The same holds on the other side. Consequently at four-way equality every denominator of size $o(X^{1/4})$ has $Ae\gg X^{-1/2}$ on either side. None of these conclusions assumes a gap between successive minima.

## 3. Equality with one exact integral form

**Theorem.** For every positive integer $D$ there are infinitely many positive integral triples $(x,y,M)$ with $x\to\infty$, $H>0$ and the following simultaneous properties.

1. The first determinant is exact. At every prime of $D$ the second square has a local root to every precision. At a fixed further prime it has none.
2. With the real root $z_*=\sqrt H$ both determinants and both diagonal relations are exact. Both directional minima
$$
 \min_{\gcd(a,b)=1,\ b>0}\max(|a|,b,|(a,-b)F(a,-b)^t|),
 \qquad F=G,K(z_*),
$$
are $\asymp_D X^{1/3}$. All four intrinsic mixed minima are $\asymp_D X^{1/4}$ and $L_1\asymp_D X^{1/2}$.
3. One may replace $z_*$ by an integer $z$ with $D\mid z^2-H$ and $0<|z^2-H|\ll_D X$, retaining the four mixed minima and the rank-one estimate. We make no assertion about the second directional minimum after rounding.

The [previous equality experiment](DIAGONAL.md) obtains smaller simultaneous determinant errors while allowing both to vary. Here the first error is zero. The second real form need not have an integral presentation. The theorem precludes a strict deficit derived from the real shapes, the first integral determinant and finitely many local tests alone.

**Construction.** Take a positive starting triple from [Parity §5](PARITY.md#what-survives-unconditionally) with the required local behavior, including a rejecting prime $\rho$. That progression uses no prime-values hypothesis. Put $C=8M_0-x_0$. On the line $8M=x+C$ the first equation is
$$
 (2x+C)^2-32y^2=C^2-64 .
$$
Multiply $2x_0+C+4y_0\sqrt2$ by powers of $3+2\sqrt2$. Use only multiples of a period modulo a sufficiently high multiple of $16D\rho$, working on the two coefficients. This preserves integrality and any required finite precision because multiplication is unimodular. Local square classes are open at the nonzero starting value. The expanding embedding is positive since $2x_0+C=x_0+8M_0$. We obtain
$$
 Y=\sqrt2/4+O_D(1/X),\qquad 3z_*/u=\sqrt{10}/4+O_D(1/X).
$$
Here and below fix one starting point for each $D$. Choose the nearest integer to $z_*$ in a root class modulo $D$. This changes the second slope by $O_D(1/X)$ and gives the claimed error. Failure at $\rho$ precludes equality.

**The four minima.** For $\alpha=\sqrt2/4,\ \beta=\sqrt{10}/4$ the four entries $1,\alpha,\beta,\alpha\beta$ form a rational basis of a biquadratic field. The norm of the nonzero algebraic number $(1,\alpha)R(-\beta,1)^t$, after clearing a fixed denominator, gives absolute value $\gg\|R\|^{-3}$. The slope changes cost $O_D(\|R\|/X)$. Therefore $L(R)^4\gg_D X$, and the product bound gives all four assertions. For each quadratic slope $s=\alpha,\beta$, $|a-bs|\gg1/A$ by the quadratic norm, so $m_s(t)\gg\sqrt t$ for all $t$. Equation (1) and Dirichlet approximation give the rank-one estimate for the limiting slopes. Equivalence of the mixed norms transfers it to both records.

**Directional costs.** With first entry $v$, slope $s$ and determinant $d$, the value is exactly
$$
 v(a-bs)^2+d b^2/v.                                      \tag{2}
$$
At $A\le X^{1/3}$ the two quadratic irrational lower bounds survive the perturbation, giving absolute value $\gg_D X/A^2$ for large $X$. At larger size the coefficient cost suffices. For the upper bound take a Dirichlet approximant of denominator at most $X^{1/3}$ and linear error $O(X^{-1/3})$, reducing the pair if necessary. This proves the theorem.

**A consequence for the full comparison.** At equality here every matrix in any fixed multiple of the fourth-minimum ball, except zero, has rank two for large $X$. Thus (1) leaves a factor $X^{1/4}$ between the two problems. A conservation law based only on products of individual approximation errors misses every vector of a shortest independent frame.

## 4. A joint height inequality with one parameter cost

What did the example suppress? On the line in §3 the squarefree part of the missing square can be almost as big as the entire value. The following estimate gives a precise sense in which the two square classes share a budget.

Use the effective line inequality of [Shared](SHARED.md#the-line-estimate), derived there from [OpenAI Theorem A](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287). The consequence used here is that for monic separable $P$ of degree $m$, integral $t$ with $P(t)\ne0$ and any fixed rational $\delta>0$,
$$
 (m-1-\delta)h(t)\le\log\operatorname{rad}|\operatorname{num}P(t)|
                       +O_{m,\delta}(1+h(P)).
$$
The coefficient height includes the leading one. The uniformity over coefficients is essential. In what follows all uses of this input are marked **V**. The algebraic assertions and constructions are independent of it.

**Joint estimate (V).** Let $F_1,F_2$ be nonzero rational polynomials of bounded degrees with total coefficient log height $S$ including 1. Let $m$ count the distinct finite roots at which at least one polynomial has odd order. Suppose $F_i(t)$ are nonzero integers at an integer $t$. Write $\Delta_i$ for the positive squarefree kernel of $|F_i(t)|$. Then
$$
 (m-2-\epsilon)h(t)
 \le\log\operatorname{lcm}(\Delta_1,\Delta_2)+O_\epsilon(S).       \tag{3}
$$
Constants also depend on the degree bound. Take the monic product $P$ of the indicated distinct roots, using each **once**, including shared roots. It is rational. Factoring into monic irreducibles costs $O(S)$ by fixed-degree factor height bounds. Outside primes of log mass $O(S)$ the leading scalars and pairwise resultants are units and coefficients integral. At any such prime meeting $P(t)$ only one factor is hit. An odd order in it appears in at least one value. Thus the squarefree kernel of the numerator of $P(t)$ divides the lcm times a squarefree bad-prime product. Its numerator has log size at most $m h(t)+O(S)$. The bound $\operatorname{rad}(n)^2\le |n|\operatorname{sf}(|n|)$ and the line inequality with $\delta=\epsilon/2$ give (3). Degrees below three are trivial. One can apply the identical argument to any bounded list of slots. Taking their product before removing square factors could lose common roots.

### Every affine line in the diagonal plane

For $M=rx+c$ put
$$
 A=rx^2+cx+2,\qquad B=(1-3r)x^2+(r-3c)x+c-6.
$$
These are the two square slots. Their common zero would require $x^3=2$ and $M=-x^2$, impossible on a rational line by degree three. The discriminants, when quadratic, are
$$
 c^2-8r,\qquad (3c+r-2/3)^2+(212/9)(1-3r).
$$
For $A$ a repeated root makes the polynomial twice a rational square, ruling out every nonzero square value. For $B$ a repeated root requires negative leading coefficient, again impossible at a positive value. If $r=0$ a constant $A$ would be 2. If $r=1/3$ a constant $B$ would be $-53/9$. Therefore at an actual hit with nonzero ordinates $m=4$ except for $r=0,1/3$, where $m=3$. The [elementary congruences](POLAR.md#1-exterior-regions) exclude zero ordinates at integral hits.

For general candidates assume the two slots are nonconstant, separable, integral at the level and nonzero. Equation (3) gives
$$
 \boxed{\ (m-2-\epsilon)\log X\le
 \log\operatorname{lcm}(\Delta_A,\Delta_B)+
 C_\epsilon(1+h(r)+h(c)).\ }                                  \tag{4}
$$
For the example of §3, $r=1/8$, the first slot is a nonzero square, and the second is positive. Thus $\Delta_H\gg_{D,\epsilon}X^{2-\epsilon}$. Four-way equality and an almost maximally nonsquare value coexist on this progression. In particular it is impossible to replace the real root by an integer merely by retaining the orders of magnitude of all these minima.

At a genuine hit, uniformly for **every** nonvertical primitive affine equation $l x+j M+k=0$ through the point,
$$
 X\le(2+|l|+|j|+|k|)^C .                                     \tag{5}
$$
Indeed $r=-l/j,c=-k/j$. Vertical lines already bound $X$ directly. There is no isolation assumption. This extends the fixed ratio $q/u$ calculation in [Shared](SHARED.md) to arbitrary intercepts on the exact surface. The two slots also give an unconditional finite algorithm for each fixed line without a uniform exponent. Clear square denominators in $A B$ and use the effective integral hyperelliptic equation theorem of Baker for a polynomial with at least three distinct simple roots. The exceptional lines were handled above. For a bounded list, or a supplied bound on the line coefficients, take the maximum. For comparison, Dirichlet on $M/x$ gives a line of size $O(\sqrt X)$ for free by choosing $j\le\sqrt X$ with $|jM+lx|\ll\sqrt X$. The exponent in (5) does not turn this into an absolute bound.

### Freezing the entire continued-fraction list

In [Parity §7](PARITY.md#7-a-cutoff-for-every-direction-and-norm) the parameter is $T=ax-by$, with $Nx=T^2-2b^2$. The nonsquare estimate there is the one-slot version of (3). To see exactly what is gained by varying the approximant, write $Y=y/x$, choose consecutive convergents $a_i/b_i$ to $Y$, and put
$$
 E_i=a_i-b_iY,\quad N_i=x E_i^2-2b_i^2/x,\qquad
 J_i=xE_i E_{i+1}-2b_i b_{i+1}/x .
$$
The error expressions are integers by expanding and using $y^2=xM+2$. They obey
$$
 N_i N_{i+1}=J_i^2-2,\qquad
 b_{i+1}^2 N_i-2b_i b_{i+1}J_i+b_i^2N_{i+1}=x .             \tag{6}
$$
These identities follow by unimodularity. If the next partial quotient is $k$, the update is
$$
 (N_i,J_i,N_{i+1})\longmapsto
 (N_{i+1},J_i+kN_{i+1},N_i+2kJ_i+k^2N_{i+1}).
$$
Thus the same prime factors and heights cannot simply be charged as independent data. The entire list is reconstructible from **one** consecutive pair of denominators, the three transformed entries, and the original slope's integer part, with the ordinary finite continued-fraction endpoint convention (or keep the two numerators too). In particular (6) implies
$$
 X\le4\max(b_i,b_{i+1})^2\max(|N_i|,|N_{i+1}|,|J_i|).
$$
Even perfect removal of repetitions from this particular record leaves at least one third of a log height in its largest entry.

For §3 the obstruction is stronger. Uniformly up to $b_i\le c_D\sqrt X$ for sufficiently small $c_D$, the quadratic irrational bound gives $|E_i|\gg_D 1/b_i$ and the convergent bound gives $|E_i|\le1/b_i$. Hence $|N_i|\asymp_D X/b_i^2$ there, decreasing $c_D$ to absorb the determinant term. This holds over the entire range, including the balancing scale. The same proof works for the real second form. In particular a monomial estimate $X\ll b^\alpha |N|^\beta$ that is supposed to follow from these relaxed hypotheses must have $\beta\ge1$ by a bounded denominator and $\alpha\ge2$ by taking $b_i\asymp_D c_D\sqrt X$ (the next denominator is $\ll_D b_i$ by the error lower bound). Their sum must be at least three. A strict improvement must use more arithmetic than this record of magnitudes.

## 5. A cubic with no singular rational parameter

The two axes on the definite side give a useful operation at the endpoint of a real arc. Put
$$
 a=2x-3M-2z,\qquad b=2x-3M+2z.
$$
These letters are new parameters in this section. By [Polar §3](POLAR.md#3-the-opposite-end-of-the-conic) one has
$$
 ab=9M^2-4M+24,\quad 4x=6M+a+b.
$$
The product is positive on the entire real line. On eliminating $b$ one gets
$$
 4ay^2=F_a(M)=9M^3+(6a-4)M^2+(a^2+24)M+8a .
$$
The discriminant in $M$ is
$$
 -16(3a^5-a^4-396a^3+204a^2+9376a+30528).
$$
The quintic has no root modulo five and its leading coefficient is a unit there. In particular **every rational nonzero parameter** gives a smooth elliptic double cover, with no exceptional singular pencil members. The same holds with $a,b$ exchanged. This is a different exclusion from a bound on $M$. In particular fixing the smaller factor still allows the larger factor to grow quadratically in $M$ before testing $y$.

For any supplied cap on $\min(|a|,|b|)$ this gives an unconditional effective height cutoff. Apply the classical [Baker hyperelliptic bound][baker] to $(2ay)^2=aF_a(M)$ on each integer parameter, then recover $x,z$. With V, (3) for the single cubic gives $\log(2+|M|)\ll 1+\log|a|$ and the recovery identity gives
$$
 X\le(2+\min(|a|,|b|))^C.
$$
All quantities are computable under the respective inputs. On a genuine hit $|2x-3M|$ is comparable to $X$ for large $X$, by $xM=y^2-2$ and $z^2=x^2-3xM+M-6\ge0$. Thus the smaller factor is comparable to $(1+M^2)/X$. This yields $|M|\gg X^{1/2+\delta}$ for some effective $\delta>0$ under V with **no** exceptional curves. The elementary lower bound from the positive integral factor alone has exponent $1/2$.

### Excluding a whole range of curves at once

Here is an unconditional consequence independent of the numerical height bounds. Consider a rationally defined nonconstant parametrization on the affine line, or on the projective line minus a real quadratic conjugate pair, regular there and containing an integral sample at a rational parameter. Write $n$ for the pole order of $x$ at a mark, and $m$ for the pole order of $M$ (zero for a constant). Then
$$
                       n/2<m\le n,\qquad n+m\equiv0\pmod 2.       \tag{7}
$$
In particular when $m<n$, $m\le n-2$. The assertion holds for the indicated parametrization, even if it is a multiple cover.

Indeed $x$ cannot be constant. A nonzero integer level is definite after division by $x$, so $y,z$ are bounded on the real locus, and a pole at a real mark would contradict boundedness. Zero is excluded by $y^2=2$. In the two-mark case all orders agree at conjugate marks. Near a real pole the equation gives $y,z=O(|x|)$ and hence $M=O(|x|)$. The parity follows from $y^2=xM+2$ since $M$ is not identically zero. If $m<n$, then $z/x$ tends to one of the two signs of 1, the same at conjugate marks. One of $a,b$ has pole order $n$ and the other has order $2m-n$ as a pole, allowing a negative number for a zero. If $2m\le n$, the latter has no poles anywhere, so is a nonzero rational constant. But this gives a nonconstant map from the projective line to the smooth genus-one completion of the cubic above, impossible by Riemann–Hurwitz. If $M$ was constant, the same argument applies with a constant positive product. This proves (7).

Also $n$ is even in the one-mark case, since $x$ divides $y^2-2$ in the polynomial ring and every irreducible factor of $x$ has residue field containing $\sqrt2$. This gives a degree-independent constraint complementary to the finite-degree tests in [Tangent Tensors §9][tt]. It leaves the equal-pole case $m=n$ untouched.

## 6. Counting the available branch points on a mobile curve

Pass now to the normalization $C$ of the image on the original surface and to the normalization $C_0$ of its image in the $(x,M)$ plane, completing both. Both are rational with rational points by the source parametrization. Mark all poles over the affine boundary. The equation of the cover is
$$
 y^2=A=xM+2,\qquad z^2=B=x^2-3xM+M-6 .
$$
The degree $d$ of $C\to C_0$ is 1, 2 or 4. Over the algebraic closure it is determined by the rank of the two square classes. The number of marks upstairs is at most two, and the marks upstairs are exactly the inverse image of the marks downstairs by finiteness over the affine plane. Let $k$ count the latter and $r$ count finite geometric points where either slot has odd order. Inertia at each is of order two, since locally over algebraically closed constants every unit is a square. Logarithmic Riemann–Hurwitz gives
$$
 -2+\#\{\text{marks upstairs}\}=d(-2+k+r/2).              \tag{8}
$$
This is the geometric version of the finite-root cost in (3). With one mark downstairs, $r\le2$. With two, $r=0$.

**No mobile curve of this kind can have degree four over its diagonal image.** If $k=2$, even allowing inertia two at both marks gives at least four marks upstairs. For $k=1$, degree four would require inertia two at infinity and $r=2$. A biquadratic cover of the projective line branched at these three places must have the three distinct nonzero inertia vectors in $\mathbb F_2^2$. Indeed each coordinate sums to zero by parity of the divisor, and the vectors are nonzero. In particular one branch must have odd orders in both slots.

It cannot be a finite branch. A common zero forces $x^3=2$, so its rational conjugacy orbit has size at least three. Nor can both orders be odd at infinity. At the sole downstairs mark the pole orders of $x,M$ are $n_0,m_0$ with $m_0\le n_0$ by the real estimate above. If $m_0=n_0$, $A$ has even pole order $2n_0$. Otherwise $B$ has even pole order $2n_0$. This contradiction proves the assertion.

The argument gives a precise list of the remaining possibilities.

* With one mark downstairs and $d=2$, exactly **one** slot is a square in $\mathbb Q(C_0)$ and the other has one or two finite odd roots. Indeed a diagonal sign involution would give common finite odd roots or an impossible cover branched at infinity alone. A slot fixed by the involution descends over the rationals. With two finite odd roots the covering has two marks and the roots belong to the same slot.
* With two marks downstairs and $d=2$, the cover is branched exactly at the two marks. Both slots have even order everywhere else, and at most one has odd order at the marks by the same pole comparison. The other descends. Constant square-class twists of a geometrically square slot are trivial here because the source is geometrically integral with rational constants.
* For $d=1$ both square roots are rational functions on the plane normalization. There is no branching to charge. This is a genuine remaining case.

In the first case $C_0$ has polynomial coordinates in a rational parameter. On a polynomial presentation with $r\ge3$, (3) also bounds an **integer** parameter at a hit polynomially in the coefficient height in multiplicative notation, for bounded degree. This last arithmetic statement requires the stated integrality of the parameter. Equation (8) needs no such assumption.

[tt]: ../../../research/tensor-galois/diophantine/README.md
[baker]: https://doi.org/10.1017/S0305004100044418

## 7. The other directional pencil

We now interchange the two determinants. The branch calculation on this side is shorter. It also removes one of the possibilities in §6.

### No rational point with zero first ordinate

If $y=0$, then $x\ne0$ and
$$
 (2z/x)^2=(-2/x)^3+4.
$$
The curve on the right is [108.a2](https://www.lmfdb.org/EllipticCurve/Q/108/a/2). Here is a direct descent so no database rank calculation is needed.

Write a finite rational point of $V^2=D^3+4$ with $D=A/B^2$, $(A,B)=1$, $B>0$, using the usual valuation argument. Then $A^3+4B^6$ is a square. With $\theta^3=2$ set $\xi=A+B^2\theta^2$. Its norm is that square. Above every odd prime of the norm, $B$ is invertible, the residue of $\theta^2$ is fixed and nonzero and so is that of $\theta=2/\theta^2$. Hence just one prime ideal divides $\xi$ there and it has degree one. At two there is only the totally ramified degree-one prime. All ideal orders are therefore even. The class and unit calculation of [Parity §7](PARITY.md#a-descent-on-the-branch) gives
$$
 \xi=(\theta-1)^j\beta^2,\qquad j=0,1,\quad\beta\in\mathbb Z[\theta].
$$
Indeed the real sign is positive from the norm. The unit case $j=1$ fails modulo eight. For $\beta=a+b\theta+c\theta^2$ write $U=a^2+4bc,V_1=2ab+2c^2,W=b^2+2ac$. The coefficients of $(\theta-1)\beta^2$ are $(2W-U,U-V_1,V_1-W)$. Among $8^3$ triples none has middle coefficient zero, last coefficient a square, first and last not both even, and norm a square modulo eight. See [the finite check](check_simultaneous.py).

Consequently $D-(-\theta^2)$ is a square in the cubic field. The conjugate square roots give a rational half by the explicit halving formula of Parity §7. Mordell–Weil implies a finite group of odd order. The good reductions at 5 and 7 have orders 6 and 3, so prime-to-characteristic injection leaves order dividing three. The two points $(0,\pm2)$ and infinity exhaust it. Since $-2/x\ne0$, this proves the claim.

### Separability, including degree drop

Take a primitive pair $(p,d)$, $d>0$, and define
$$
 N=p^2u-6pdz+d^2q,\quad s=p/d,\quad n=N/d^2,\quad w=su-3z .
$$
Then $n\ne0$ by definiteness and $nu=w^2+53$. Conversely for any rational $s,n$ with $n\ne0$ put $U=w^2+53$, $u=U/n$, $3z=su-w$, $q=s^2u-2sw+n$, $x=(u+1)/3$, $M=(u+2-q)/9$. This parametrizes the indicated section of the second determinant. The remaining square is
$$
 27n^2 y^2=P(w)=(U+n)((1-s^2)U+2n+2snw-n^2)+54n^2 .
$$
There is no rational root by the preceding descent. At $s=\pm1$ the polynomial is cubic with leading coefficient $2sn$, so is separable. Otherwise set $c=1-s^2$. A repeated root forces $P=c(w^2+lw+b)^2$, since no repeated root can be rational. Matching the top terms gives
$$
 l=sn/c,\qquad b=([w^2]P/c-l^2)/2.
$$
The remaining linear coefficient of the difference is $n^2s(n+s^4-1)/c^2$. At $s=0$ the constant difference is $-n^2(n^2-2n-215)/4$, nonzero over the rationals. Otherwise the only possibility $n=1-s^4$ leaves constant difference
$$
 (s-1)(s+1)(s^2+1)^2(s^6-54),
$$
again nonzero. This proves separability of every member.

Thus the original problem has an unconditional finite search with a supplied cap on $\max(|p|,d,|N|)$ on the definite side too. For each tuple substitute the integer $T=dw$ into $P(T/d)/(27n^2)$, clear denominators by a square and apply [Baker][baker]. Recover the other coordinates by the displayed formulas, retaining only integral points. For uniform polynomial dependence, (3) gives under V
$$
 \log X\ll\log(2+|p|+d+|N|),
$$
since $m\ge3$, $y^2$ has trivial square class, the polynomial coefficients have heights $O(\log(2+|p|+d+|N|))$, and $u=(T^2+53d^2)/N$. The argument works for all points.

### Returning to the two marks

The list in §6 sharpens. In degree two with one mark downstairs, a rational finite branch point has a unique geometric preimage, necessarily rational. At that preimage $y$ or $z$ vanishes. The present descent and Parity §7 exclude both. Hence the option of a single finite odd root is impossible and the two finite odd roots must be a conjugate quadratic pair. In particular **every polynomially parametrized curve with an integral sample is birational to its diagonal image**. The two ordinates are already rational functions of $x,M$ on that curve. For the quadratic case with one mark downstairs and two upstairs the remaining square root has the form $f(t)\sqrt{D(t)}$ with $D$ irreducible quadratic over $\mathbb Q$, for a polynomial coordinate $t$ downstairs. This follows by extracting even powers in $\mathbb Q[t]$ including the scalar in $D$. The real conjugate pair at infinity requires a positive nonsquare leading coefficient of $D$. This gives a Pell equation for the remaining normalization, without claiming its integral points on the original model.

## 8. Simultaneous escape from every budget in the real relaxation

The examples in §3 have bounded affine line height. It is natural to try to repair the conservation claim by adding the line cost. We now remove even that explanation of equality. The price is an arbitrarily small exponent loss at the individual directional minima.

**Theorem.** Fix any finite local tests as in §3. There are arbitrarily large integral $(x,y,M)$, $x>0$, with first determinant exact and the prescribed local square tests, failing at an additional fixed prime, for which the real exact second form $K(\sqrt H)$ satisfies **simultaneously**
$$
 \begin{aligned}
 \lambda_i&\asymp X^{1/4}\quad (1\le i\le4),&
 L_1&=X^{1/2+o(1)},\\
 \text{each directional cost}&=X^{1/3+o(1)},&
 \text{least affine line height}&\asymp\sqrt X,\\
 \min_\pm |2x-3M\pm2\sqrt H|&\asymp X .
 \end{aligned}
$$
The constants can depend on the fixed tests. The $o(1)$ assertions here use classical Roth and need no uniformity in a moving algebraic number. These examples are Zariski dense on the first determinant quadric when the choices below vary.

**Choose the target.** Put
$$
 t=5+\sqrt2,\quad \alpha=(3+t^2)^{-1/2},\quad \beta=t\alpha .
$$
Then $3\alpha^2+\beta^2=1$, and $3+t^2=30+10\sqrt2$ has norm 700, not a rational square. Thus adjoining $\alpha$ doubles the quadratic field. The two entries $1,\alpha\beta$ span that field since $t/(3+t^2)$ is irrational (equality with its conjugate would force $t\bar t=3$). The entries $\alpha,\beta$ span its multiple by $\alpha$. The four-element norm argument in §3 therefore applies even though **the squared slope is now irrational**.

**Realize the target on the exact first determinant.** Choose a starting Gram matrix with the finite conditions as in §3. Express it as $g_0^t\operatorname{diag}(1,-2)g_0$ with $g_0$ unimodular of determinant one by [Parity §2](PARITY.md#the-common-sample-space). Fix a modulus $D'$ preserving all the chosen local conditions, including the failure. For convergents to $\alpha$ take matrices $V_i$ with rows $(q_i,p_i),(q_{i-1},p_{i-1})$, passing to the parity of determinant one. Write $Q=q_i$. Both rows have second entry minus $\alpha$ times the first of size at most $1/Q$. Pass to a subsequence with constant residue modulo $D'$ and $q_{i-1}/Q\to r\in[0,1]$.

Choose a fixed integral unimodular left multiplier $L$ giving $LV_i\equiv g_0\bmod D'$, initially $g_0 V_{i_0}^{-1}$. After a further left shear adding a fixed multiple of $D'$ times the second row to the first, the vector $L(1,r)^t$ has strictly positive norm for $\operatorname{diag}(1,-2)$. Indeed if its second entry is zero this is automatic, otherwise a sufficiently large shear works. Now $g=LV_i$ has first column $v$ of norm form value $x\asymp Q^2$, and second column $\alpha v+O(1/Q)$. Its Gram entries satisfy
$$
 y=\alpha x+O(1),\qquad M=\alpha^2 x+O(1).
$$
Hence $H=\beta^2 x^2+O(x)$, $3\sqrt H/u=\beta+O(1/X)$, and all local conditions hold. These are balanced Pell records since $24\alpha^2<(1-3\alpha^2)^2$. The same construction works for every sufficiently large integer replacing 5 for which the field tests hold. Indeed for $t=k+\sqrt2$ the norm is $(k^2+1)^2+24$, strictly between consecutive squares for $k\ge4$, and $t\bar t=k^2-2\ne3$ there. If a polynomial vanishes on all the resulting records, substitute $M=(y^2-2)/x$ and clear denominators. The top homogeneous part in $x,y$ vanishes at infinitely many $(1,\alpha)$, impossible for a nonzero polynomial. This proves density.

**Verify all the costs.** The field norm gives the four mixed minima exactly as in §3. For the limiting slopes Roth gives $|a-bs|\gg_\epsilon A^{-1-\epsilon}$ for $s=\alpha,\beta$ and $A=\max(|a|,|b|)$. Thus an outer product of vector sizes $A,B$ has limiting mixed cost at least a constant times $\max(AB,X(AB)^{-1-\epsilon})$. Transfer by norm equivalence and use (1) for the upper bound. For individual costs and $A\le X^{1/3}$, the slope perturbation $O(A/X)$ is negligible for $0<\epsilon<1/2$. Equation (2) gives absolute value $\gg_\epsilon X/A^{2+2\epsilon}$ there. Balancing with $A$ and using Dirichlet for the upper bound proves the claimed exponents.

If $lx+jM+k=0$ has coefficient size $B$, then $|l+j\alpha^2|\ll B/X$. The quadratic norm gives the reverse bound $\gg1/B$ when $(l,j)\ne(0,0)$. This proves the affine cost by §4. Finally the product of the two factors is $9M^2-4M+24\asymp X^2$, and each is $O(X)$. Both therefore cost order $X$. This finishes the construction.

The mixed minima, rank-one bound and line cost still hold after the congruent rounding of §3. For the second directional cost the exact real determinant in (2) matters. In particular the example is not a pair of integral Gram bases for the prescribed determinants.

## 9. What is still missing

The unconditional search can use the **minimum** of four budgets. These are the smallest primitive direction and norm cost on each of the two forms, the height of a primitive affine line through $(x,M)$, and the smaller absolute factor in §5. For the first use [Parity §7](PARITY.md#no-singular-directional-quartic) and Baker as in §7 above. For the others use §§4, 5 and 7. Taking the union gives an effective search for any supplied cap. Under V the logarithm of this minimum controls $\log X$ up to an effective factor and an additive constant.

Section 8 shows that even the four escapes together with equality of all mixed minima are consistent with a global first integral basis, both exact real determinants, both affine identities and arbitrary fixed local square requirements. The complementary [Rivals construction](RIVALS.md) has both integral bases but loses the second diagonal. Neither argument permits imposing the missing condition on the other family.

The remaining question can be stated directly on a unimodular frame. For $g=(v,v')$ of §8 one must find **one integral column** $w$ of norm $3x-1$ in a signed reduced form of determinant 53 and a unimodular partner $w'$. Once $w$ is chosen every such partner is $w'_0+jw$. Its norm must be $3x+1-9M$, and the pairing must be divisible by three. In balanced initial coordinates only boundedly many $j$ need testing by definiteness and $|q/u|\ll1$. This follows by shifting the pairing into $[-|u|/2,|u|/2]$ and using the determinant identity. The missing uniform restriction is on the first columns and their simultaneous partner values. A statement about real limiting directions alone has to contend with §8.

Equations (1) and (6) are exact conservation identities. They supply no strict loss for two integral frames. Nor does the curve argument exclude birational diagonal images or all two-mark covers, or decide the existence of an isolated point. A height-independent cap for a first witness and an unrestricted effective height cutoff remain open.

**Reproduction.** Run `python3 -B check_simultaneous.py` in this directory. The finite checks cover the descent, coefficient identities and an exact first determinant approximation. The uniform inequalities and infinite statements use the written arguments.

