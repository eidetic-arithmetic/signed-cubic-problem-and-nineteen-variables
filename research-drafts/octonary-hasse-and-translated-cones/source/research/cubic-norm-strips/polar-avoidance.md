# Uniform avoidance for the polar sections of every smooth cubic in eight variables

## Theorem

Let $C=0$ be a smooth cubic in $\mathbb P(M)$,
$\dim M=8$, over an algebraically closed field of
characteristic zero. Use the symmetric trilinear form
$T$ with $C(x)=T(x,x,x)$. In the Grassmannian of
two-spaces $U$, of dimension twelve, the following
two bad sets each have closure of dimension at most ten.

1. $C|_U$ is zero or the cube of a linear form up to scale.
2. $C|_U$ is separable and there is a two-space $V$ with
   $T(U,U,V)=T(U,V,V)=0$ and $C|_V=0$.

This is the avoidance needed in the
[eight-variable theorem](eight-section.md#a-first-point).
When $C|_U$ has one simple and one double root, the simple
root lifts by itself and no condition on the second form
is needed. Thus one can replace test 3 there by the union
of the two closures here. The distinction includes primes
of bad reduction of the pencil, where one should allow
*all* possible isotropic two-spaces. The bounds here hold
for every smooth $C$.

## Triple contact

In case 1 the projective line has intersection multiplicity
at least three at some point $P$ of the hypersurface,
allowing lines contained in it. Its direction in the
projective tangent quotient $\mathbb P^5$ is killed
by the second fundamental form. At general $P$ this
form is nonzero. Indeed the Gauss map is finite by
ampleness and generically separable, with differential
given by the second fundamental form. Hence the incidence
has dimension at most $\max(6+4,5+5)=10$.

## A four-space and its radical

In case 2 the two spaces are disjoint, since an intersection
vector would be a missing direction of the separable binary
form. On $A=U+V$ the cubic is exactly the binary form on
$A/V$, with radical $V$. Thus $A$ determines $V$ uniquely.
The choices of complement $U$ have dimension four.
We prove the bound **six** for the family of all such $A$.

Use coordinates $x,y$ on $U$ and $s,t$ on $V$, choosing
the first pair so that the binary cubic is $x^3+y^3$.
At a fixed $A$ let $q_w=T(w,-,-)|_A$ for $w$ in a
chosen complement of $A$ in $M$. The derivative as $A$
varies gives the span of $q_w$ times all four linear
coordinates, up to an invertible constant. The tangent
space to forms in two essential variables consists here
of the binary cubics and
$$
                        \langle x^2,y^2\rangle\langle s,t\rangle.
$$
Indeed the separable binary forms in four variables with
radical of dimension two are parametrized by the radical
and a separable form on the quotient. The radical is
recovered regularly on the constant-rank locus by the
directional derivative map. This proves the tangent
description by varying that quotient.

Write $r$ for the rank of $w\mapsto q_w|_V$. The image
on $V$ is base-point-free by smoothness of $C$ along
$\mathbb P(V)$, so $r=2$ or $3$. In the normal quotient,
multiplication by $s,t$ fills all four pure cubics on $V$.
For two coprime binary quadrics this follows because
there is no linear syzygy. Multiplication by $x,y$ gives
a further $2r$ dimensions by the leading terms of
degree two on $V$. At $r=3$ this already gives rank
ten, so the family has dimension at most $16-10=6$.

### Rank two with a mixed term

Suppose $r=2$. We can take the two leading quadrics to
be $s^2,t^2$. In fact the missing functional on binary
quadrics has rank two, since rank one would be evaluation
at a base point. The two leading quadrics and the four
variables give eight independent products in the normal
quotient, seen in degrees three and two on $V$.

Suppose some other $q_w$, with vanishing restriction to
$V$, has nonzero mixed term $R\in\langle x,y\rangle
\langle s,t\rangle$. A product by $s$ or $t$ has nonzero
$st$ coefficient linear in $x,y$, giving a ninth dimension.
A product by $x$ or $y$ has nonzero $xy$ coefficient
linear in $s,t$ and no higher degree on $V$, giving a
tenth. Neither can cancel using the first eight products,
by their leading terms. This proves the same bound here.

### Rank two without mixed terms

Put
$$
 D=\{w:T(V,V,w)=0\},\qquad N=D^\perp\subset M^*
$$
where the perpendicular denotes the annihilator.
Then $\dim D=6$, $\dim N=2$, and $A\subset D$.
On $D/V$ of dimension four consider the two forms
$T(v,-,-)$ for a basis of $V$. Write $R$ for their
common radical, of dimension $h$. The case left by
the preceding proof is exactly
$$
                               A/V\subset R .
$$
Indeed $T(V,A,D)=0$ on $A$ by the binary restriction,
and on the remaining vectors of $D$ the vanishing
says precisely that the mixed term is absent.
In particular $h\ge2$.

We claim the family of such $V$ with $h$ fixed has
dimension at most $2(4-h)$. Consider the map $V\mapsto N$.
It has finite fibers. The ambient polar map
$[v]\mapsto[T(v,v,-)]$ is a morphism on the full projective
space by smoothness and finite by ampleness. For fixed
$N$ the preimage of its projective line has dimension at
most one. Thus any line $\mathbb P(V)$ inside it is a
component, and there are only finitely many.

For a tangent motion of $V$ let $\delta v$ be a lift
of the variation of each $v$, chosen linearly in $v$.
Differentiating $C|_V=0$ gives $T(v,v,\delta v)=0$
as a cubic identity on $V$. Write $T(v,v,-)$ in a
basis of $N$. Its two coefficients are coprime
binary quadrics by base-point-freeness. The absence
of a linear syzygy shows $\delta v\in D$ for every $v$.
Consequently the derivative of $T(v,v,-)$, namely
$2T(v,\delta v,-)$, vanishes on the inverse image
$\widetilde R$ of $R$ in $D$. These squares span $N$
before differentiation, so the derivative of $V\mapsto N$
takes values in
$$
              \operatorname{Hom}(N,\widetilde R^\perp/N)
$$
of dimension $2(4-h)$. On each irreducible stratum
the map is generically finite onto its image, hence
has generic rank its dimension in characteristic zero.
This proves the claim.

For fixed $V$ the choices of $A/V\subset R$ have
dimension $2(h-2)$. Adding gives at most four,
even stronger than required. This completes the proof.

## Reduction at primes

For a fixed form over a number field, spread out both
closures and the inclusion of the corresponding
constructible incidences into the inverse images of
these closures. The inclusions still hold at all but
finitely many places by constructibility of the image
of the excluded differences. Thus in the local step one
can use these smaller closures and still cover every
unwanted reduction. No assertion about the dimension of
a special fiber in small characteristic is required.

[The checks](single_place.py) compute the normal
ranks $10,8,10,12$ in the indicated examples and
the dimension sum at each possible common radical rank.
