# All cubic polynomial selections together still have exponent one third

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Polynomial criterion](../../Simultaneous-Cubic-Fibres.tex#L378-L405) · [Affine norm obstruction](../../Three-Consecutive-Cubic-Norms.tex#L155-L181) · [Height proof](selection-heights.md)

## What is counted

Put $K=\mathbf Q(\rho)$ with $\rho^3=2$. Call a cubic $T\in\mathbf Q[z]$ a selection if, for $i=0,1,2$, each irreducible factor of $T-i$ has root field containing a copy of $K$. By the [Frobenius criterion](../../Simultaneous-Cubic-Fibres.tex#L378-L405) these are exactly the degree-three substitutions avoiding all three inert-prime tests identically outside finitely many primes. The exceptional primes can depend on the polynomial.

**Theorem.** Take the union of $T(\mathbf Q)$ over **all** these cubics, with no height restriction on their coefficients. For the extended class allow also $T-i$ equal to a constant times the cube of a rational linear polynomial. The number of distinct integers $3<t\le X$ in the extended union is
$$
                      c X^{1/3}+O(X^{1/3-\eta})
$$
for constants $c,\eta>0$. This also holds on $t\equiv3\bmod108$ with its own positive constant. All these integer values pass the inert valuation tests. The family $1+2z^3$ alone gives positivity and on the indicated progression gives [full local acceptance](../../Simultaneous-Cubic-Fibres.tex#L54-L112).

For the original class with the **strict** test of no inert factors on any of the three integers, the count is $c_* X^{1/3}+O(X^{1/3}/(\log X)^{1/3})$ with a possibly zero constant. If that constant is zero there are no such integer values at all. Both constants have [convergent series over primitive coefficient vectors](selection-asymptotic.md#the-series). In both counts almost the entire leading term can be supplied by finitely many fixed polynomials.

The bound applies before testing the exceptional primes. It allows changing the polynomial at **every integer**. It rules out reaching $X/\log X$ by combining all such constructions. It gives no comparable restriction on integers admitting three arbitrary norm representations. There the common linear and quadratic coefficients used below are absent.

[The exact checks](check_cubic_selections.py) verify the factor and contact identities, the six-column conic determinant, and the numerical inequalities in the proof through degree 30. The proof covers all degrees of the coefficient curve.

## The surface of coefficients

Translate the parameter to depress the cubic. Each monic polynomial obtained from $T-i$ is the characteristic polynomial, with the sign of the root reversed, of a trace-zero element of $K$, including zero for a cube. Use the trace-zero basis $\rho,\rho^2$. Thus
$$
 \begin{split}
       b_0c_0=b_1c_1=b_2c_2&=h_0,\\
       d_i=2b_i^3+4c_i^3,\qquad d_0+d_2&=2d_1,\qquad s=d_0-d_1\ne0,\\
       t-i&=\frac{x^3-6h_0 x+d_i}{s}
          =\frac{N(x+b_i\rho+c_i\rho^2)}s .                    \tag{1}
 \end{split}
$$
Scale all six coefficients and $x$ together so the coefficient vector is primitive integral. If $t$ is integral then $x$ is integral by the monic equation. Conversely (1) gives a selection of the extended kind. At fixed projective coefficients there are $O_{b,c}(X^{1/3})$ possible values by cubic growth.

Let $S$ in $\mathbf P^5$ be the two quadrics and one cubic of (1). Over the algebraic closure rescale $c_i$ by $\rho$ and suppress the common factor 2 in the cubic. Thus the two entries $B_i,C_i$ of each pair have a common product and the sums $B_i^3+C_i^3$ are in arithmetic progression.

**Lemma.** This complete intersection has only 27 ordinary double points. Its resolution is of general type.

**Proof.** Where the common product is nonzero, locally scale it to one. In the three coordinates $B_i$ the single equation has the form
$$
             \sum_{i=0}^2 a_i(B_i^3+B_i^{-3})=0,\qquad
                  (a_0,a_1,a_2)=(1,-2,1).
$$
The finite local choice of square root acts without fixed points. The critical points have $B_i^3=\pm1$ with all signs equal. The Hessian is diagonal and invertible. Dividing by simultaneous negation gives 27 nodes, all over $s=0$.

At common product zero at most one pair vanishes identically, since a point with just one active pair cannot satisfy the cubic. The two product differences have independent gradients. On each active pair a motion of its nonzero entry preserves both quadrics and changes the cubic to first order. These strata are curves or points. This gives the expected dimension everywhere. The complete intersection is connected, and normal by the isolated singularities, hence geometrically integral. Adjunction gives $K_S=\mathcal O_S(1)$ and the ordinary double points are crepant. $\square$

Apply [OpenAI, effective truncated Vojta, Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L251-L280) with empty boundary on the resolution. Its canonical class is big. Take the pullback of the hyperplane class as the big bundle and tolerance $1/2$. Thus the rational coefficients in (1) lie in a fixed finite set and finitely many curves. Normalize the curves, keeping singular points separately. Curves of genus at least two give only finitely many points by the same theorem. A geometric component not defined over $\mathbf Q$ contributes only its intersections with conjugates. Hence it suffices to deal with smooth projective curves $B/\mathbf Q$ of genus $g=0,1$ with a rational point and a nonconstant map to $S$ generically in $s\ne0$.

Write $L$ for the pullback of $\mathcal O(1)$ and $d=\deg L$. The entries $b_i,c_i$ are sections of $L$ and $s$ is a section of $L^3$. At any zero of $s$ all three $d_i$ are equal. If the common product is also zero, this common value is nonzero. Indeed otherwise all six entries vanish. If $h_0$ is identically zero, choose one coordinate from each pair. The coefficient curve then lies on a plane diagonal cubic with all three coefficients nonzero, so $g=1$. In this case every polynomial in the numerator of (1) has distinct roots at every zero of $s$.

## Measuring coincident roots

For a geometric zero $P$ of $s$ on $B$ let $m_P=\operatorname{ord}_P(s)$. Write $\delta_P=0$ off the nodes. At a node let
$$
       \delta_P=\min_i\operatorname{ord}_P(b_i^3-2c_i^3).
$$
Orders of sections use local nonvanishing frames. Put
$$
 w_P=m_P-\delta_P,\qquad
 \nu=\sum_P\delta_P,\qquad C=2d-\nu,\qquad W=\sum_P w_P P.
 \tag{2}
$$
These sums include every conjugate. We give the geometric interpretation and the bounds needed for [counting the integers](selection-heights.md).

Suppose $h_0$ is not identically zero. For any pair $i\ne j$ use the two rational maps
$$
              u=b_i/b_j,\qquad v=b_i/c_j.
$$
The four coordinates $b_i,c_i,b_j,c_j$ have no common zero. They give a map to the smooth quadric $b_ic_i=b_jc_j$ in $\mathbf P^3$, and $u,v$ are its two rulings. Their degrees $e,e'$ add to $d$, allowing degree zero for constants. On the quadric the difference $d_i-d_j$ factors, as a section, into the two cubics
$$
                           u^3=1,\qquad v^3=2.                    \tag{3}
$$
Indeed in Segre coordinates $(b_i,b_j,c_j,c_i)=(R P',S' P',R Q',S' Q')$ it is $2(R^3-{S'}^3)({P'}^3-2{Q'}^3)$. Pulling back gives the divisor of $s$. No constant ruling lands on its three marks because $s\ne0$ generically.

At a point over both marked sets all entries are nonzero and the first two cubics have repeated roots. To see the exact multiplicities, use
$$
   (b_i^3-2c_i^3)^2=(d_i/2)^2-8h_0^3 .
$$
At a common mark the difference of two such squares has order $m_P$, since the common value of the $d_i$ is nonzero. All three squares vanish there. Conversely if any square vanishes over $s=0$, the three do and the point is over a node. The two orders for (3) at a node are the orders of the difference and the sum of the two unsquared expressions. This follows by subtracting and adding in the Segre coordinates, where the complementary factors are units. The minimum of the two orders equals the smaller of the two orders of the individual expressions. It is independent of the pair. Indeed two orders strictly above $m_P/2$ are impossible and an order below $m_P/2$ forces all three to agree. Thus at each $P$ the two multiplicities in (3), including zeros, are exactly $\delta_P,w_P$ in some order. In particular
$$
              \nu\le3d/2,\qquad C\ge d/2>0,\qquad
                  \deg W=3d-\nu=d+C .                            \tag{4}
$$
At a node the three roots of the numerator for $i=0$ are regular in a local frame over the normal closure of $K$. Two meet and the third stays distinct. The order of contact of the two is the order of $b_0^3-2c_0^3$ by the cubic discriminant. It is exactly $\delta_P$ if $w_P>\delta_P$, and at least $\delta_P$ otherwise. This distinction will allow a congruence of length $w_P$ even at a multiple zero.

## Rational coefficient curves

We prove the stronger bounds required when $B=\mathbf P^1$. Write $a_P=1$ for rational $P$ and $a_P=2$ otherwise. Only real $P$ are needed for the second assertion:
$$
 \boxed{\quad C\ge5,\qquad
       3(C-2)-2(w_P-1)a_P>3(2-a_P).\quad}                         \tag{5}
$$
The factor $2$ for an irrational point is the rational approximation exponent. The loss at a rational point is different because a nonzero integer numerator has absolute value at least one.

### No constant ruling and no conic

Every ruling for every pair is nonconstant. Otherwise writing $b=b_i,c=c_i$ and $p,q$ for the remaining pair, the equation becomes
$$
        pq=bc,\qquad p^3+2q^3=A b^3+2B' c^3 ,
$$
with $A=\alpha+(1-\alpha)\lambda$, $B'=\alpha+(1-\alpha)/\lambda$ for some $\alpha\in\mathbf Q\setminus\{0,1\}$ and $\lambda\in\mathbf Q^\times$. Indeed the second pair has cubic $\lambda b^3+2c^3/\lambda$ by the constant ratio or the swapped ratio. Here $\lambda\ne1$ since equality would force $s=0$. Consequently $AB'\ne1$. If $AB'\ne0$, this is a smooth intersection of type $(2,3)$ in $\mathbf P^3$. On the torus set the common product to one and compare the two critical values, whose squares are $8$ and $8AB'$. At product zero both pairs are active and the gradient test above applies. The curve has genus four by adjunction. If exactly one of $A,B'$ is zero, projection omitting the corresponding coordinate lands on a smooth plane cubic, and is nonconstant since the omitted entry is recovered on the torus. If both vanish, $p^3+2q^3=0$ is impossible at a rational torus point. None permits a rational parameter curve.

Thus $e,e'\ge1$. For $d=2$, the three pairs of binary quadratics factor the same binary quartic into two quadratics, giving three different unordered partitions up to scalars. Repeating a partition would give a constant ruling. This forces four distinct linear factors and uses all six products in pairs. Their cubes are linearly independent. In the coordinates $1,x,x-1,x-a$ with $a\ne0,1$ the minor of their six cubes on powers $1$ through $6$ of $x$ has determinant up to sign $162a^2(a-1)^2$ by expansion. This contradicts the progression. Hence $d\ge3$.

### The nodes use both rulings

Each point in the divisor $\sum_P\delta_P P$ has degree divisible by three since $v^3=2$ there. Thus $3\mid\nu$. If $\nu>0$, every $e$ is at least three, since in a fibre of $u$ over a cube root of unity a node still costs degree divisible by three over that field. For each pair $\nu\le3e'$. At a point with $\delta_P>0$, if $u=1$ and the residue field has degree three, every other $u$ also has value one. More generally, at a real node every $u$ has value one.

We record a small rigidity argument. When $d\le6$, the two maps $b_0/b_1,b_0/b_2$ cannot both have degree three with identical inverse divisors of $1$ and identical inverse divisors of the union of the other two cube roots. Indeed write the maps as $R_j/S_j$ with coprime binary cubics scaled so $R_j-S_j=G$ is common. Then with $A_j=R_j+S_j$,
$$
                   3A_1^2+G^2=\lambda(3A_2^2+G^2)
$$
for a nonzero constant $\lambda$. If $\lambda\ne1$, the product of $A_1\pm\sqrt\lambda A_2$ is a constant times $G^2$. These factors are coprime since $G,A_1$ are coprime. They would each be squares up to a constant, impossible for cubics. If $\lambda=1$, the maps agree or are reciprocal. The first forces $s=0$, and the second makes $b_1/b_2$ of degree six, impossible in the applications below with $d\le6$ since $e\le d-1$.

For $d=3,4$ we get $\nu\le0,3$ respectively. For $d=5$ a value $\nu=6$ forces $e=3,e'=2$ for each pair. The node divisor cannot contain a cubic orbit twice or two cubic orbits, since each such orbit is over $u=1$ for **every** pair. Thus it is a single orbit of size six. No point of that orbit can be over $1$ by degree. It exhausts the degree six over the other two cube roots for each $u$, and also the entire degree six of $v^3=2$. Hence for every pair the divisor over $u=1$ is the same remaining part of the divisor of $s$. The rigidity argument excludes this.

For $d=6$ a value $\nu=9$ forces $e=e'=3$ for every pair, with the entire divisor of $u^3=1$ equal to $\sum_P\delta_P P$. Its part over $1$ has degree three, hence is a single cubic orbit, common to all pairs by the degree-three observation. Again use rigidity. For $d=8$, $\nu=12$ would similarly force $e=e'=4$ and every point over $u=1$ to be over a node. Their degrees with multiplicity cannot sum to four. This proves $C\ge5$ for all $d$, using $3\mid\nu$ and (4) for $d=7$ and (4) for $d\ge9$.

### The cost at the real point

Put $w=w_P,\ \delta=\delta_P$. Always $w\le d-1$. At an orbit of size $a$ the degree of the divisor of $s$ left over after removing twice the node divisor gives
$$
                     C\ge d/2+a(w-\delta)/2.                      \tag{6}
$$

For an irrational real point off the nodes, $3C-2-4w$ is at least $3d/2-2-w>0$ since $a\ge2$. At a real node $a\ge3$ and $3\delta\le e\le d-1$ by the fibre of $1$. Thus
$$
        3C-2-4w\ge 3d/2-2+w/2-9\delta/2
                         \ge d/6-2/3>0
$$
for $d\ge5$. For $d=4$ use $C\ge5$ and $w\le3$, and for $d=3$ there are no nodes. This proves the strict assertion.

At a rational point $\delta=0$. We need $3C-7-2w>0$. Equation (6) gives this for $d\ge7$ using $w\le d-1$. For $d=3,4,5,6$ we have respectively $C\ge6,5,7,6$, which suffices directly. This proves (5).

The [remaining proof](selection-heights.md#the-count-on-the-base) uses (5) to pay for all coefficient heights, including those where the integer denominator $s$ is small relative to the coefficients.
