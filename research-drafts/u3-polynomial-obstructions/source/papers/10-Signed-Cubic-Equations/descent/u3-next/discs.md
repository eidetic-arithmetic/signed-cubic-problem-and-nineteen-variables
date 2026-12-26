# Integral discs of the level polynomial

## A degree bound without an integral sample

There is no rational polynomial image of degree at most nine on $U_3$. In particular every nonconstant rational polynomial level in a polynomial solution has degree at least nine. This statement does not require an integral sample or any height theorem.

By the [degree and flex argument](../extrema.tex#L120-L149), on the affine normalization we may write
$$
    y z(y+z)=F(x),\qquad F(x)=6x^3+x^2+1,\qquad
    (\deg x,\deg y,\deg z)=(u+2v,3u,3v),\qquad 0<u<v .
$$
There is no nonconstant parametrization with constant rational $x$ since $F$ has no rational zero. A polynomial parametrization with nontrivial covering degree only multiplies the degrees on the normalization. The argument below uses just $\deg z\le9$, $\deg x<\deg z$, $\deg y<\deg z$ and divisibility of $\deg z$ by three. The [cubic cut](degree7.md) gives a separate elimination for $(7,3,9)$.

## Components at seven

Work over $\overline{\mathbb Q}_7$, using the absolute value $|7|=1/7$. On any closed disc of radius in the value group, write $\|f\|$ for the Gauss norm, the largest absolute coefficient after translation and scaling to the unit disc. Its degree on the disc is the largest index attaining the norm, equivalently the number of roots on the disc with multiplicity. Indeed the rule is additive for products by reduction and immediate for linear factors.

On every disc with $\max(\|x\|,\|y\|,\|z\|)>1$ one has
$$
                  \|z\|>\max(\|x\|,\|y\|).
$$
As in the [reduction lemma](flex7.md#a-reduction-lemma-for-arbitrary-degree), increase the radius to infinity. Whenever the joint norm exceeds one, common rescaling and reduction put the projective direction on the smooth boundary cubic. It must be constant as a function of the reduced parameter, hence agrees across every break and equals $[0:0:1]$ as at infinity. This argument also applies to points by taking small discs.

Partition $\{|x|\le1\}$ into its maximal closed discs $C_i$. They are disjoint, contain all roots of $x$, and $\|x\|=1$ with positive degree on each. To obtain them, around each root grow the radius up to Gauss norm one. These discs cover the set since any point with $|x|\le1$ lies in the disc around a closest root, by the product formula for the linear factors. Any two of the constructed discs meeting coincide by strict increase in radius of the norm around a root. All roots of $z$ also lie in this set by the norm inequality. Write
$$
        k_i=\deg_{C_i}x,\qquad d_i=\deg_{C_i}z .
$$
Thus $\sum k_i=\deg x$ and $\sum d_i=\deg z$.

Call a component integral if $\|z\|\le1$. Then $\|y\|\le1$ by the same inequality, and the reduced tuple has nonconstant $X$. Just above that radius the norm exceeds one, so the leading direction on reduction is $[0:0:1]$. In particular $d_i>k_i$ and $Y$ is a nonzero polynomial of degree
$$
                         \ell_i=3k_i-2d_i\ge0 .
$$
In particular $d_i\ge3$. If $\ell_i=0$, then $Y=c$ with $c^3=3$ or $5$. Otherwise $c(2Z+c)^2=c^3+4F(X)$ would give a nonconstant map from the projective line to a smooth genus-one curve, as in the [fixed-slot calculation](flex12.md#four-residual-degree-patterns).

## Integral components and their common parent

The absolute Galois group of $\mathbb Q_7$ permutes the discs. An integral component in an orbit of size $m$ has a center in the fixed field $K$ of its stabilizer, of degree $m$. Indeed one of $k_i,d_i$ is prime to seven here, so the average of the corresponding roots inside the disc belongs to the disc and to $K$. To reduce, take a radius scale in a totally ramified extension by a root of a uniformizer of $K$. Thus the reduced polynomials are over its original residue field.

* Orbit size one gives an integral parameter in $\mathbb Q_7$, excluded by the [test at seven](flex7.md#a-finite-test-on-the-correct-flex).
* For size two, $d_i\le4$. The residue degree is at most two, hence $F$ stays irreducible and neither 3 nor 5 becomes a cube. Thus $\ell_i>0$, and $d_i,\ell_i$ must both be multiples of three by factorization of $F(X)$. This is impossible with $0<\ell_i<k_i<d_i\le4$.
* The only remaining possibility is a single orbit of size three with $d_i=3,k_i=2,\ell_i=0$. Here $K$ is the unramified cubic extension, since it must supply a cube root of $3$ or $5$ in its residue field.

In that last case choose conjugate centers in $K$. All three pairwise distances are equal by cyclic symmetry. Their smallest common disc has rational center, given by the average, and radius in $|\mathbb Q_7^\times|$. Normalize the parameter on this disc over $\mathbb Q_7$. The three center residues are the roots of an irreducible cubic $S$ over $\mathbb F_7$. Each component has smaller radius. Let $X_0,Y_0,Z_0$ be the nonzero polynomials obtained by reducing $x,y,z$ after separately dividing each by a power of seven of the same norm. The norm of $x$ exceeds one by maximality of the components. Consequently the leading relation is
$$
               Y_0 Z_0^2 \ \propto\ X_0^3
$$
by strict dominance of $z$, where the scalar is in $\mathbb F_7^\times$. All nine roots of $z$ are accounted for, so $Z_0\propto S^3$. Hence $X_0=S^2H$ and $Y_0\propto H^3$ with $\deg H\le2$. Thus $Y_0$ is nonzero at each center residue. In particular the norm of $y$ on the common disc is one, as it is one at a center. At a center residue $\gamma$ we get
$$
                   c=Y_0(\gamma)=b H(\gamma)^3,\qquad b\in\mathbb F_7^\times .
$$
Its norm to $\mathbb F_7$ is a cube. But $c^{57}=(c^3)^{19}=c^3$ is $3$ or $5$, a contradiction.

## The derivative and its first lift

Suppose therefore all components have $\|z\|>1$. On each, after normalization and reduction, the identity takes the form
$$
                         F(X)=Y Z^2 .
$$
Here $X$ is the reduction of $x$ and $Y,Z$ have been scaled inversely in the product, since $\|y\|\|z\|^2=1$. If $X'\ne0$, each root of $Z$ of multiplicity $a$ gives a root of $X'$ of multiplicity at least $2a-1$, by separability of $F$. Thus $d_i\le k_i-1$. This cannot hold on every component.

As $\deg x\le8$, a component with zero derivative has $k_i=7$ and $X=A T^7+B$. The polynomial $F(X)$ has three distinct roots of multiplicity seven, so $d_i\le9$. All other components together have level degree at most one, hence $z$-degree zero. Since $\deg z>7$ is divisible by three, the exceptional component has $d_i=9$. Thus $Z$ has multiplicity three and $Y$ multiplicity one at each of the three roots.

The exceptional disc has a rational center by averaging the nine roots of $z$. Its radius belongs to $|\mathbb Q_7^\times|$. Indeed the exponent of the radius in base seven has denominator dividing seven by the coefficient of $T^7$ in the reduction of $x$. If that denominator were seven then only exponents congruent to nine modulo seven could survive in $Z$, giving a polynomial of the form $T^2(aT^7+b)$ with at most two distinct roots. We may therefore normalize over $\mathbb Q_7$.

Write $z=7^{-h}Z_1,\ y=7^{2h}Y_1$ on that disc with $h\ge1$ integral and $Z_1,Y_1$ integral polynomials reducing to $Z,Y$. Thus
$$
               F(x)=Y_1 Z_1^2+7^{3h}Y_1^2 Z_1 .
$$
At an integral lift of any of the three roots in an unramified extension, the Taylor coefficients through degree three on the right vanish modulo 49. Indeed each coefficient of $Y_1$ below order one and of $Z_1$ below order three vanishes modulo seven. A product with fewer than two such low-order factors has degree at least four. Since $F'$ is a unit there at the value of $x$, the Taylor coefficients of $x$ of orders one through three vanish modulo 49 as well.

But $x'/7$ is integral and has nonzero reduction, by the nonzero coefficient of $T^7$ in $X$. Its degree is at most seven. Its reduction has three zeros of multiplicity at least three, which is impossible. This finishes the proof.
