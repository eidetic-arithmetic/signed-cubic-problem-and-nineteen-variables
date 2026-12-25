# Arbitrary mixed determinants at a single conic witness

[Two bases, Tangent §17](../../../research/tensor-galois/diophantine/Tangent-Tensors.tex) · [Exact checks](mixed_check.py) · [Pell guide](PELL.md)

## Result

Use the presentations of Tangent §17 for $(3x-1)y^2+xz^2=x^3-2$. Write $M=(y^2-2)/x$, $X=|x|$, $q=3x+1-9M$ and
$$
 g^t A g=\begin{pmatrix}x&y\\y&M\end{pmatrix},\quad
 h^t B h=\begin{pmatrix}3x-1&3z\\3z&q\end{pmatrix},\quad
 A=\operatorname{diag}(1,-2).
$$
Here $g=(v,v'), h=(w,w')$ are integral of determinant one. Take $B$ from the fixed list of signed reduced definite integral forms of determinant 53. Every point admits such a presentation with $\|v\|_2\le20\sqrt X$ by §17.

For **any nonsingular integral** $Q$, put $R=g^{-1}Qh$. There is no condition on the primes of $\det Q$.

1. Given $K$, one can unconditionally list all points admitting $\|Q\|_\infty,\|R\|_\infty\le K$. The list is finite. No balance assumption is needed here.
2. Using [OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287) in the rational form V, there is a computable absolute $C$ with
$$
 X\le (2+\|Q\|_\infty+\|R\|_\infty)^C .
$$
3. In either statement, for balanced $g$ replace $\|R\|_\infty$ by $|\det(v,Qw)|$, adjusting the budget or exponent by an effective constant. This follows from (17.3), which uses no prime restriction. Indeed each second column is a bounded multiple of the first plus an error $O(X^{-1/2})$, so all four cross determinants are bounded by $O(\|Q\|_\infty+|\det(v,Qw)|)$.

The assertions include mobile points. The new step is to retain the plane conics that can arise if the pencil rank argument in §17 is used without its prime restriction. We do not assume a rank bound for that pencil.

## Reduction to one curve

Set $C_0=Q^{-t}B Q^{-1}$, $A'=G^t A G$, $B'=R^tG^t C_0 G R$. In $\mathbb P^3$ of matrices $G$ use (17.4):
$$
 3A'_{11}-B'_{11}=\det G,\qquad
 3A'_{11}-9A'_{22}-B'_{22}=-\det G .
$$
Here $\det R=\det Q$. The open $\det G\ne0$ maps to the smooth quartic model by
$[A'_{11}:A'_{12}:B'_{12}/3:A'_{22}:\det G]$. The fibers are finite, since after scaling to determinant one the two Gram matrices are fixed and the common isometry group preserves the two distinct eigenlines of $A^{-1}C_0$. They are distinct by the opposite signs of the two determinants.

Write $R=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ and $p=as+ct$, $l=bs+dt$. At rank one $G=u(s,t)$ the left sides become
$$
 F=3s^2 A[u]-p^2 C_0[u],\quad
 J=3(s^2-3t^2)A[u]-l^2 C_0[u].
$$
Thus the slope satisfies
$$
 P=(s^2-3t^2)p^2-s^2l^2=0 .
$$
Indeed $p^2J-l^2 F=3A[u]P$ and $(s^2-3t^2)F-s^2J=-C_0[u]P$. The two forms have no common projective zero since one is definite and the other has two real zeros. The slope quartic is nonzero and at each root the ratio $C_0[u]/A[u]$ is determined as in (17.5). Hence there are only finitely many points at infinity, and the intersection is a complete intersection curve of degree four.

A rationally defined line would give an image curve of degree at most two on the quartic, impossible by Tangent Lemma on the rational Picard group (§1, label `lem:pic`). A rationally defined geometrically integral degree-three component would leave a rational residual line. The geometrically integral degree-four case has arithmetic genus one and at least three distinct points at infinity by the **first part** of the proof of the marks lemma in §17, before the pencil calculation. That part uses only definiteness, the determinants and nonsingularity. Points on components not defined over the rationals lie at intersections of conjugates. It remains to handle a rationally defined geometrically integral plane conic.

## The plane conic

Write its plane as a single linear equation on $G$. If the coefficient matrix has rank one, that equation says $Gv_0$ is parallel to $w_0$ for fixed primitive integer columns $v_0,w_0$. At an integral determinant-one representative, $Gv_0=\pm w_0$ by primitivity. Each sign imposes an affine line of matrices after also requiring determinant one (complete the two primitive columns to unimodular bases). Its projectivization cannot be contained in the intersection, by the line exclusion. Thus there are at most two parameters per sign, obtained by solving quadratics. If the plane has logarithmic coefficient height $H_0$, these solutions have logarithmic height $O(1+H_0+\log(2+\|Q\|+\|R\|))$ by the Euclidean algorithm and the elementary root bound.

If the coefficient matrix has rank two, the rank-one locus in the plane is a smooth conic parametrized by $G=u(s,t)(s,t)$ with $u(s,t)$ an invertible linear change of the column $(s,t)^t$. Indeed the plane equation at a given slope is a nonzero linear equation on $u$ with coefficients independent as linear forms in $s,t$. On the plane both quadrics restrict to scalar multiples of the given plane conic equation, with at least one nonzero multiple. Evaluate that equation on this rank-one parametrization to get a nonzero binary quartic $J_0$. The two identities above show that $J_0$ divides both $A[u]P$ and $C_0[u]P$. Coprimality gives
$$
                          J_0=\mathrm{constant}\cdot P.
$$
This keeps intersection multiplicities, which would be lost by just counting possible slopes.

If $c\ne0$, put $s=1$ and $L=a+ct$. Then
$$
 c^2 P(1,t)=(c^2-3(L-a)^2)L^2-(dL-\det R)^2.
$$
There is no root at infinity. The constant-to-leading coefficient ratio $(\det R)^2/3$ is not a rational square. Thus there cannot be just one geometric root or two double roots, since in either case the monic polynomial would be a square over $\mathbb Q$. With just two distinct roots they have multiplicities one and three, so both are rational. If $c=0$, then $P=s^2(a^2(s^2-3t^2)-(bs+dt)^2)$ with $-3a^2-d^2\ne0$. There is a rational root at infinity and at least one finite root. Again two distinct roots must both be rational. Consequently the plane conic has at least three marks or exactly two **split** marks.

## Effectivity, including moving matrices

For the first claim use the integral Veronese coordinates $G_iG_j/\det G$ of §17 on the determinant open. Every marked branch has a pole among them, since some $G_i$ is nonzero. The genus-one and at-least-three-mark cases use precisely the effective Baker–Coates and Poulakis–Voskos procedures of §17 after a generic integral plane projection retaining all poles. In the split two-mark case send the marks to zero and infinity by a rational parameter $t$. Both $t$ and $1/t$ are integral over the rational affine coordinate ring by finiteness of normalization. Evaluating their monic equations at integral Veronese coordinates bounds both denominators by fixed computable integers, leaving a finite list. Invert the map and test primitive representatives and the original equations. Enumerate $Q,R,B$ under the supplied bounds.

For clarity about the uniform power in the second claim, take $u_0=1+\log(2+\|Q\|+\|R\|)$, $h_0$ the logarithmic projective height of the matrix. Work over the parameter space of nonsingular pairs with equal determinants, for each fixed $B$. Use the [moving curve argument](../descent/mixed.tex) with the integral Veronese coordinates. The following details explain why it has no unpriced exceptional fibers here.

* Stratify by components, degrees, smooth normalizations and marks over the generic parameter fields, spreading out over good opens and repeating on proper closed complements. The initial family and its fibers have bounded degree. Component data, plane coefficients and normalization maps on each stratum have logarithmic heights $O(u_0)$ after specialization, by fixed algebraic maps over a finite cover of the base, shrinking again to its finite locus. A component uniquely containing a rational point is rationally defined. Intersections and singular points have bounded finite fibers and hence $h_0=O(u_0)$ by elimination. One may retain the component as a Chow coordinate on the base, rational whenever it is unique. The pointwise Picard argument excludes rational line and degree-three cases also on lower strata.
* In the split two-mark case the marks can be included as ordered rational data on a finite cover. The monic equations just used can be chosen on the generic curve and spread out, with specialized coefficient log heights $O(u_0)$. For the smooth plane conic the rational marks themselves give a parametrization. Hence $h(t)=O(u_0)$ by the two denominator bounds, giving $h_0=O(u_0)$. The rank-one plane case has already been priced directly.
* For positive log degree, on a smooth projective total resolution include the reduced inverse determinant boundary. The truncated count is $O(u_0)$: at good primes the projective integral matrix of determinant one avoids that boundary, and bad parameter reductions cost $O(u_0)$ by evaluating fixed equations. The generic log canonical class restricts to the canonical class plus the marks. Take a fixed multiple large enough to dominate the matrix polarization on the generic curve by positive degree. Clear vertical poles by a fixed base twist. Thus $h_0\le m h_{K+G}+O(u_0)$ off proper subsets, with $G$ the boundary. Apply V with big height from the matrix and base of size $O(h_0+u_0)$ and tolerance small after fixing $m$. This gives $h_0=O(u_0)$. Each exception either has finite generic fibers over its parameter image, or contains components of the same curve family over a smaller parameter set. Repeat by dimension. All steps use effective algebraic operations and V.

Finally $X\ll\|g\|^2$ and $g$ is primitive. This proves the asserted power bound. In particular a first point with comparison cost $(2+\|Q\|+|\det(v,Qw)|)=X^{o(1)}$ with an effective rate would give a stopping rule. The argument does not produce that comparison.

## Singular comparisons and the automatic scale

In fact all three conclusions extend to **every nonzero** integral matrix $Q$. For rank one there is the unconditional bound $X\ll K^9$ for
$$
 K=\max(2,\|Q\|_\infty,\|R\|_\infty).
$$
This time no conjugate pair of marks has to be analyzed.

Write $Q=p b^t$ and $R=(s,t)^t(i,j)$ with $p,b$ nonzero integral columns, $(s,t)^t=g^{-1}p$ and $(i,j)=b^t h$. Take $p$ primitive by using the common line of the columns. Then $(s,t)$ is primitive and
$$
 \|p\|\|b\|\ll K,\quad \max(|s|,|t|)\max(|i|,|j|)\le K.
$$
Put $N=A[p]$ and $W=b^t\operatorname{adj}(B)b$. Inverting the second change of basis gives
$$
 N=xs^2+2yst+Mt^2,\quad W=qi^2-6zij+uj^2,\quad u=3x-1.
$$
The determinant identities now give
$$
 (xs+yt)^2=xN+2t^2,\qquad (uj-3zi)^2=uW-53i^2.
$$
If $t=0$ or $i=0$, these equations give $X\ll K^2$ immediately. Otherwise
$$
 |y/x+s/t|\ll K/(|t|\sqrt X),\qquad
 |z/x-j/i|\ll K/(|i|\sqrt X)+1/X,
$$
using $|z|\ll X$. Assume $X>K^2$, so both slopes are bounded. As $3(y/x)^2+(z/x)^2=1+O(1/X)$ and $|ti|\le K$, the integer
$$
 3s^2i^2+j^2t^2-t^2i^2
$$
is $O(K^3/\sqrt X)$. Nonzero gives $X\ll K^6$.

In the remaining case $(j/i)^2=(t^2-3s^2)/t^2$. The integer $t^2-3s^2$ is a positive square since $\sqrt3$ is irrational. Since $(s,t)$ is primitive, the reduced denominator of $j/i$ is $|t|$: any common prime of $t$ and the square root would be 3, but then $t^2-3s^2$ has order one at 3. Hence $t^2\le |ti|\le K$. Apply [the split estimate](SPLIT.md) to the reduced slope $-s/t$ with this very $N$, obtaining
$$
 X<10002 |t|^6 |N|^3\ll K^9.
$$
All constants are effective from the finite list of $B$. Enumeration of bounded $x$ and its bounded $y,z$ suffices for existence. To test the exact presentation budget as well, for each factorization of the bounded nonzero $Q,R$ solve $g(s,t)^t=p$ and $b^th=(i,j)$ with the two Gram constraints. The definite isometry group is finite. The indefinite isometries fixing a nonisotropic vector form a finite group too, or solve directly by completing the primitive column and using its pairing to fix the shear. For a balanced minor budget one can just enumerate the bounded columns and their partners by (17.3).

### How much does a point give for free?

Minimize $\max(\|Q\|_\infty,|\det(v,Qw)|)$ over nonzero $Q$ and balanced presentations. Call the minimum $L$. Then
$$
                  (X^{1/C}-2)/2\le L\ll X^{1/4},
$$
increasing the effective exponent if necessary. The lower estimate uses V above. For the elementary upper estimate choose any one balanced presentation. The $(n+1)^4$ matrices with entries in $[0,n]$ give integer readings in an interval of length $O(nX)$ since $\|v\|,\|w\|\ll\sqrt X$. Take the difference across a shortest gap, allowing repeated readings. This costs at most $\max(n,O(X/n^3))$. Set $n=\lceil X^{1/4}\rceil$. Including singular differences is essential for this proof.

For comparison, on unrestricted real coefficient vectors of size $X$ the exponent $1/4$ cannot be improved uniformly, **even for a rank-one outer product**. With $n\ge2$, the dot product of $(1,n)$ with $Q(1,n^2)^t$ reads four digits with weights $1,n,n^2,n^3$. Multiply the reading by $n$. A nonzero matrix with entries of absolute value less than $n$ gives a nonzero multiple of $n$ by reduction successively modulo $n$. The largest coefficient is $X=n^4$. One can rescale the two real vectors reciprocally after this multiplication so both have size comparable to $\sqrt X$. These vectors need not be primitive integral columns satisfying either Gram identity. The example pinpoints why an improvement must use more than the real size and outer product shape.

The gap is now explicit. A supplied bound on $L$ at one point suffices for finite search. The automatic estimate still grows with the unknown height, and the two inequalities do not give a last height.
