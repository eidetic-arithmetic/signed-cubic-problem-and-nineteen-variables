# When can a higher dimensional cubic supply the integral point?

## The obstruction

Write $X=(F=0)$ in affine eight-space over $\mathbf Q$. Assume its
leading cubic $C$ has no nonzero rational zero. Equivalently some
finite completion has no such zero, by the
[octonary theorem](../cones.md#theorem-2). Let $Y=(G=0)$ be a
geometrically integral affine cubic in $n\ge9$ active variables over
$\mathbf Q$, with top $A$. A polynomial map has degree at most $d$
if its coordinate functions admit polynomial representatives of
degree at most $d$ on $Y$.

1. Every regular map $Y\to X$ is constant if $n\ge10$ or if $A$
   has a nonzero rational zero. More precisely, a nonconstant map
   requires $A$ to be anisotropic **at every prime where $C$ is
   anisotropic**.
2. Suppose $C=0$ is smooth projectively and $Y$ is not a translated
   cone. **Every polynomial map $Y\to X$ of degree at most two is
   constant.** In particular this holds for every source of the
   [nonary affine theorem](../../affine-nine/affine.tex#L28-L37)
   with the translated cones removed.

These restrictions include maps with image of any dimension.
There is also an [arithmetic version](#finite-choices-of-rational-maps)
for finitely many rational maps chosen after seeing a source
solution, allowing products of sources and any finite local requests.
The key case is a quadratic map on nine variables. Its highest
terms can factor through a composition of two anisotropic cubics.
In the last possible case the degree-five identity forces the
linear correction to be a translation, and then the source has
to be a cone.

The target of these results is a transfer of integral witnesses
from an equation of known local solubility. The obstruction leaves
arbitrary decision reductions open. In particular it does not
exclude using extra inequalities on the witness or a different
map at every height.

## A leading term argument

It suffices first to work over the completion $k=\mathbf Q_p$
where $C$ is anisotropic. Whenever the top $A$ is squarefree with
$k$-points dense on its zero set, choose representatives of a
nonconstant regular map minimizing their maximum degree $d$.
Write $H$ for their vector of degree-$d$ terms. Comparison in the
principal ideal of $G$ gives
$$
                         A\mid C(H).
$$
On every $k$-zero of $A$ the vector $H$ vanishes. Thus $A$
divides all its entries. Subtracting multiples of $G$ decreases
$d$, a contradiction. This works also for positive integral
weights if we take the highest weighted parts throughout. It
proves constancy over $k$, and hence over $\mathbf Q$.

First suppose $A$ has a radical vector, meaning a nonzero $y$-axis
along which $A$ is independent of $y$. If $G$ includes $a y^2$,
$a\ne0$, use weight three for $y$ and two for the other variables.
The new top $A(x)+a y^2$ is geometrically irreducible by odd degree
and has a smooth $k$-point. Indeed choose $u$ with $A(u)\ne0$ and
put $x=t u$, $y=t$, $t=-a/A(u)$. If there is no square then
$G=y L(x)+R(x)$ with $L$ a nonzero affine linear polynomial by
activity. Over $L\ne0$ this is affine space or the product of
affine space with the multiplicative group. A polynomial or Laurent
polynomial curve in $X$ over $k$ is constant, by the leading terms at
each possible pole. Vary the parameters one at a time on the dense
set of $k$-points to get constancy.

With zero radical, a geometrically integral $A$ having a nonzero
$k$-zero has a smooth one. A singular zero gives coordinates
$A=x_1 Q(x')+R(x')$ with $Q$ nonzero, so solve for $x_1$.
Smooth points in a local open are Zariski dense. In the remaining
case $A$ must be a linear form times a quadric of rank at least
$n-1$ over $k$, since three geometric linear factors would leave
a radical and the rank bound follows by intersecting the radicals.
Both factors have dense $k$-points by
[local isotropy in rank at least five](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
(VIII, Corollary 3.10). This proves the local claim.
The [Artin–Davenport theorem](https://arxiv.org/abs/2610.08226v2)
gives a rational point on $A$ for $n\ge10$.

In particular the only case left has $n=9$ and $A$ anisotropic
over $k$, hence over $\mathbf Q$. Its radical is zero. A linear
map cannot work. The identity would read $C(H)=bA$ for a linear
map on nine variables with nonzero kernel. This forces $b=0$,
then $H=0$ by anisotropy.

## The radical in the cubic quotient

Suppose now that the degree is two. Write the leading identity as
$$
                         C(H)=A R                              \tag{1}
$$
where $H$ is an eight-tuple of quadratic forms and $R$ a nonzero
cubic. We show that $R$ has nonzero rational radical.

We need the following local fact, with an argument including two
and three. An anisotropic cubic over a finite extension of
$\mathbf Q_p$ stays anisotropic over extensions of degree prime
to three. Normalize the valuation $v$ to have value group
$\mathbf Z$ on the base. As in the
[three-grade argument](../finite-singular.md#a-bound-over-the-unramified-union),
$h=v(A)/3$ satisfies the ultrametric inequality, since every
independent pair restricts to a binary cubic irreducible over the
field and its roots have equal valuation. Use a basis lifting the
three graded pieces $0,1/3,2/3$ of the full lattice $h\ge0$
modulo its uniformizer multiple. On this basis of weights $h_i$
the height is $\min_i(v(x_i)+h_i)$, by passage to the first
nonzero grade.

The valuation of every monomial coefficient is at least the sum
of its weights. For clarity, anisotropy survives any quadratic
step by the conjugate chord. Thus the ultrametric bound remains
valid on the basis in extensions of arbitrarily large ramification
index and residue degree both powers of two. Scale each coordinate
to order just above $-h_i$, as close as desired. The polynomial
now has integral values on the whole valuation ring. Its
coefficients are integral by interpolation in each variable over
a residue field of size greater than three. Passing to the limit
gives the coefficient bound.

In a single grade the cubic after division by the corresponding
power of the uniformizer is anisotropic on reduction, by the basis
choice. Each grade therefore has size at most three by
Chevalley–Warning. An anisotropic binary or ternary cubic over a
finite field splits into three conjugate linear forms over the
cubic extension, independent in the ternary case. Indeed a smooth
plane cubic has a rational point by Hasse, an absolutely irreducible
singular one has a unique singularity, and a rational linear factor
already gives a point. These forms stay anisotropic over residue
extensions of degree prime to three. In an extension of degree
prime to three the heights in distinct grades cannot tie, by the
ramification index. Only the grade of minimum height contributes
to the leading value by the coefficient bound. This proves the fact.

The eight quadrics $H=0$ in projective eight-space have a common
zero over an extension of $k$ of degree prime to three. Indeed
deform them in a pencil to general quadrics. Over $k((t))$ the
intersection has degree $2^8$ by Bézout, so some closed point
has degree prime to three. Its specialization by properness has
residue degree prime to three by the degree formula for complete
discretely valued fields. This argument allows any excess
intersection for the original quadrics. At that zero $A\ne0$
by the local fact, while $C(H)$ vanishes to order at least three.
Hence $R$ has a triple point. Its Hessian there is zero, so its
linear Hessian matrix has a nontrivial kernel as a map from vectors
to matrices. This condition descends to $\mathbf Q$, giving the
claimed radical.

## A bilinear composition

Let $Z$ be the radical of $R$, let $W$ be a rational complement
and put $r=\dim W$. At every rational $z\in Z$ we have $H(z)=0$
by (1). In these coordinates
$$
 H(z,w)=M(z,w)+J(w),\qquad C(M(z,w))=A(z,0)R(w),                \tag{2}
$$
with $M$ bilinear, $J$ quadratic. The second identity is the
coefficient of degree three in $z$. The restriction of $R$ to
$W$ is anisotropic. In fact for fixed rational $z\ne0$ the
kernel of $M(z,-)$ is in the radical of $R$, by (2), and any
rational zero of $R$ maps to zero by anisotropy of $C$. Thus
both factors on the right of (2) are anisotropic.

We use the following properties of the smooth cubic $C=0$
in projective seven-space.

* Every geometric vector zero space has dimension at most four,
  and there are only finitely many of dimension four. Indeed the
  normal partial derivatives on such a space have no common
  projective zero. This gives the dimension bound. For a
  four-space the four normal quadrics form a regular sequence,
  with no syzygy of degree one. Differentiating the condition
  that the cubic vanish on the space therefore gives zero
  tangent space in the Grassmannian.
* The gradient map on projective space is finite since the
  pullback of a hyperplane is ample.

For any anisotropic cubic in $m=5,6,7$ variables the dimension of
its affine singular cone is at most $2,2,3$ respectively. These
are the [singular dimension bound](../../eight/ranks.tex#L17-L28)
and the [six-dimensional endpoint](../../eight/ranks.tex#L51-L121).

Temporarily call the larger and smaller factors in (2) $D(u)$
and $E(v)$ on vector spaces of dimensions $m$ and $9-m$.
Write $M$ in this order. At any smooth geometric projective
zero $v$ of $E$ put
$$
                  L_v=M(-,v)(\overline{\mathbf Q}^m),\qquad
                  K_v=\ker M(-,v).
$$
Then $L_v$ is a zero space of $C$, and $K_v$ lies in the singular
cone of $D$. Indeed at $(u,v)$ with $u\in K_v$ the left side
of (2) vanishes to order at least three, while $E$ has a simple
zero. Hence
$$
                   4\ge\dim L_v\ge m-\dim\operatorname{Sing}_{\rm aff}D.
                                                                    \tag{3}
$$

For $m=7$ there are three distinct projective zeros of the
binary $E$. Two different kernels $K_v$ have zero intersection,
since a common vector would annihilate the whole smaller space
and then be radical for $D$ by (2). Each has dimension three by
(3). The cubic $D$ vanishes on the sum of two of them by
polarization at singular vectors, giving a hyperplane, impossible.
Here and below anisotropic cubics in at least four variables are
geometrically irreducible, since three conjugate linear factors
leave a rational radical.

For $m=5$ the projective surface $E=0$ is geometrically integral.
If $L_v$ has dimension four generically, its constancy by finiteness
gives a rational zero space of $C$. Otherwise $K_v$ has dimension
two generically by (3). It is a whole component of the singular
cone of $D$, so again constant on a dense open, hence rational.
This contradicts anisotropy of $D$.

For $m=6$ we must have $\dim L_v=4$, $\dim K_v=2$ at every
smooth zero. Again geometric irreducibility of $E$ is impossible.
Work over the algebraic closure. We can take
$E(v)=v_1v_2v_3$ after normalization. On the general point
of each plane $v_i=0$ the spaces $L_v,K_v$ are fixed, say
$L_i,K_i$. Consequently $M(K_i,v)=0$ whenever $v_i=0$.
The $K_i$ are pairwise disjoint off zero by (2). Their span
has dimension six. Otherwise it would be a rational space
of dimension four or five, with each pair sum a zero
four-space of $D$. Dimension four is impossible by anisotropy.
In dimension five these give three distinct hyperplanes,
since equality of two would give span four. Their product
would leave a rational radical on the span, again impossible.

Therefore $u=(u_1,u_2,u_3)$ in the direct sum of the $K_i$, and
$$
              M(u,v)=\sum_i v_i U_i(u_i)
$$
for injections $U_i$, by testing (2) at a point with all
$v_i\ne0$. The images $P_i$ of $U_i$ form a direct sum $U$
of dimension six by the same test, and $L_i=P_j+P_k$ for
$\{i,j,k\}=\{1,2,3\}$. Identify the three summands via $U_i$.
On $U$ the cubic $C$ is $D$, a trilinear form $T(u_1,u_2,u_3)$
by its vanishing on pair sums. It is geometrically irreducible.

### The one-dimensional factor

For $m=8$, if $r=1$ then $H$ is a scalar variable times a
linear map to eight-space. Canceling its cube in (1) forces $A$
to have a radical. If $r=8$ normalize (2) using the isomorphism
$M(1,-)$, so that
$$
              C(t w+J(w))=C(w)\, A(t,w)/A(1,0).
$$
The coefficient of $t^2$ gives $dC_w(J(w))=C(w)\ell(w)$
for a linear form $\ell$. Subtract $\ell(w)w/3$ from $J$ by
translating $t$. The gradient quadrics form a regular sequence
by smoothness. Their quadratic syzygies are the constant skew
combinations, so now $J=B\nabla C$ for a skew matrix $B$.
The constant coefficient forces $C(B\nabla C)=0$ on $C=0$.
The image of $C=0$ under the finite gradient map is a hypersurface
of degree $3\cdot 2^6$. Indeed the map is generically one-to-one
there. At a general smooth image the tangent hyperplane is
annihilated by the original point by Euler and differentiation,
so it recovers the point. The degree follows by pullback.
No nonzero cubic vanishes on this image. Thus $C$ vanishes
identically on the rational image of $B$, forcing $B=0$.
Again $A$ would have a radical.

## The last composition and the lower terms

It remains to check the two orders of the six and three factors
above. If $Z$ has dimension six then $w=(w_1,w_2,w_3)$ consists
of scalars. On $w_i=0$, with the other two entries nonzero, (1)
places $J(w)+L_i$ on $C=0$. Homogeneity and maximality of $L_i$
give $J(w)\in L_i$. Hence $J$ takes values in $U$ and its
$P_i$ component is divisible by $w_i$. Thus $J(w)=M(Bw,w)$
for a linear $B$. Changing $z$ removes $J$ from (1), forcing
$A$ to depend only on six variables.

In the remaining order use scalars $z_i$ and pairs $w_i$, so
$$
       R=T(w_1,w_2,w_3),\qquad H=(z_i w_i)_{i=1}^3+J(w).
$$
Choose a complement $N$ to $U$ in the target of dimension two.
On $P_i$ the gradient of $C$ has only the two normal entries
$q_i(w_i)$ in $N^*$. These two binary quadrics are coprime
by smoothness. Denote normal components by a subscript $N$.

Taking the coefficient of $z_i^2$ in (1) gives
$$
                  q_i(w_i)J_N(w)=T(w)\,a_i(w)
$$
for linear $a_i$. The right side, if nonzero, must have degree
at least two in $w_i$ in each monomial, forcing $a_i$ to involve
only $w_i$. Thus $J_N$ has only multidegrees of types $w_j w_k$
and $w_i^2$, since a syzygy of the pair $q_i$ requires degree
at least two in $w_i$. Intersect these restrictions for all
$i$ to get $J_N=0$. In particular the entire quadratic part
of the map lands in $U$.

Write the full map as $H+B+b$, where $B$ is linear. Write the
full identity on the ambient affine space as
$$
              F(H+B+b)=G\,(R+R_2+R_1+R_0)
$$
with homogeneous parts indexed by degree. This uses geometric
integrality of $G$ and the degree bound. In degree five,
$$
          dC_H(B)=R G_2 + A R_2 .                              \tag{4}
$$
Here $A$ has leading term $z_1z_2z_3$ in the $z$ variables.
The left side has $z$-degree at most three, so $R_2$ depends
only on $w$. Coefficients of $z_i^3$ give
$q_i(w_i)B_N(e_i)=0$, with $e_i$ the $i$-th scalar axis.
Thus the $z$-part of $B$ lands in $U$. The coefficient of
$z_i^2 z_j$ for $j\ne i$ now says
$$
                 T(w_i,w_j,B_k(e_i))=0
$$
in the designated slots, since the restriction to $U$ is
trilinear. There is no radical in any slot. Therefore
$B(e_i)\in P_i$. Translate $w_i$ by a constant to remove this
term from $B$, for each $i$. The $w$-terms introduced from $J$
are still in $U$. Recompute (4) in these new coordinates.
Its left side now has $z$-degree at most two, forcing $R_2=0$.

The coefficients of $z_i^2$ in the new (4) are
$q_i(w_i)B_N(w)=c_i T(w)$ with constants $c_i$. Degrees in
$w_i$ and coprimality force $B_N=0$. Those of $z_jz_k$ give
$$
                 T(B_i(w),w_j,w_k)=b_i T(w)
$$
in the designated slots with constants $b_i$. The two bilinear
coefficients of $T$ in the $i$-th slot are coprime by geometric
irreducibility. They admit no linear syzygy, hence $B_i=b_i w_i$.
Translate $z_i$ by constants to remove $B$ completely.
Now (4) gives $R_2=G_2=0$ by coprimality of $A$ and $R$.

Absorb the constant of the map in the target coordinates.
In degree four we have
$$
                  F_2(H)=R G_1+A R_1 .
$$
Again $z$-degree gives $R_1=0$. Comparing the quadratic
terms in $z$ shows $F_2((z_i w_i)_i)=0$, so $F_2|_U=0$ and
$G_1=0$. In degree three we obtain $R G_0+A R_0=0$,
forcing $G_0=0$. Thus the source is a translated cone.
Although the calculations were geometric, the translating
center is rational. Its Hessian must vanish, a rational linear
system with unique solution since the top has zero radical.
This finishes the obstruction.

## Finite choices of rational maps

Suppose a source above has a nonempty set of integral points on
a fixed lattice coset, Zariski dense after any prescribed finite
list of smooth local integral approximations outside a fixed
finite set of primes. It suffices that these approximations can
be made independently in open sets. This is exactly the freedom
provided in the anisotropic nonary case by the
[affine criterion on all cosets](../../affine-nine/affine.tex#L28-L37),
outside translated cones. One may also take finite products of
such sources.

Allow a finite list of rational formulas over $\mathbf Q$.
Suppose at every integral source point in a dense open at least
one formula is defined and gives an integral point of $X$.
Then some formula mapping to $X$ must extend to a regular map
on the whole affine source. Indeed the sources are normal.
For a geometrically integral cubic, nonnormality gives a double
linear space of codimension two in the ambient projective space,
by cutting with a general projective plane and using the unique
singularity of an irreducible singular plane cubic. The whole
homogenization would have the form $l^2 a+lm b+m^2 c$ with five
linear forms, contrary to activity. Apply Serre's criterion and
use geometric normality for products.

Discard formulas not mapping into $X$ by avoiding their proper
closed success sets. For every nonregular formula choose a
divisor where a coordinate has a pole. Near a smooth algebraic
point of the divisor in the smooth source this coordinate is
a unit divided by a positive power of a local parameter. Choose
a separate arbitrarily large prime split in a number field of
definition of each such point, using Chebotarev. All points are
integral there and the local coordinates have good reduction
after finitely many exclusions. A sufficiently close punctured
local neighborhood has nonintegral value. The local requests can
be imposed simultaneously while avoiding any proper closed set,
so all the nonregular formulas fail at once.

Consequently under part 1, some **constant** formula already
gives an integral point in the requested lattice. The same holds
under part 2 if each formula extending regularly can be represented
in degree at most two. For products use these hypotheses on each
factor and restrict to a single factor through a dense set of
rational points of the others, using the degree bound separately
on the factors. If every restriction is constant then the map
is constant. Hence even a choice among finitely many formulas
depending arbitrarily on the witness cannot supply a new point
by these operations.

## A quadratic map exactly in the cone exception

Let $K=\mathbf Q(\theta)$ for $\theta^3+\theta^2-2\theta-1=0$.
This is an unramified cubic at two. Write $N,\operatorname{Tr}$
for norm and trace, and $x^\#=N(x)/x$ for the quadratic adjoint,
extended by its polynomial formula. Put $x,y,z\in K$,
$u,v\in\mathbf Q$ and
$$
\begin{aligned}
 A&=N(z)+2\operatorname{Tr}(zxy)-2N(x)+4N(y),\\
 C&=N(x)+2N(y)+4N(u+v\theta)+8(uQ_1+vQ_2).
\end{aligned}
$$
Here $Q_i$ are general integral quadrics in the eight target
coordinates. Both forms are anisotropic at two. In $A$ the pure
term orders are distinct modulo three when present, and the
trace term has order at least their mean when all are present.
In $C$ first take primitive coordinates and use the same
valuation separation on the first three terms. For general
$Q_i$ the top $C$ is smooth. Bertini applies off $u=v=0$.
On that subspace the fixed cubic has singular locus a union of
nine projective lines in split coordinates, and two independent
general normal quadrics have no common zero there.

Now even the noncone $F=C+u$ admits a nonconstant quadratic
map from $A=0$, since
$$
 F(zx+2y^\#,zy-x^\#,0,0)
                =A\,(N(x)+2N(y)).
$$
Expand after splitting $K$ to check the identity. The quadratic
coefficient in the $z$ coordinates vanishes, the linear part
gives $2\operatorname{Tr}(zxy)(N(x)+2N(y))$, and the constant
part is $8N(y)^2-2N(x)^2$. The map is nonconstant geometrically
since a nonzero quadratic cannot vanish on this integral
cubic. The source has just the origin rationally.

## Scope

There is a genuine difference in dimension nine. For a division
algebra $D$ of degree three over $\mathbf Q$, a nonscalar
trace-zero element $a$ gives a nonconstant regular map
$$
    \operatorname{Nrd}(g)=1\quad\longrightarrow\quad
    \{x\in D : \operatorname{Trd}(x)=0,\quad
                      \operatorname{Nrd}(x)=\operatorname{Nrd}(a)\},
             \qquad g\longmapsto g a\operatorname{adj}(g).
$$
It is cubic and preserves integral orders containing $a$, by
the reduced characteristic polynomial. The target top has no
nonzero rational zero but is geometrically singular. See the
[trace and norm theorem](trace-norm.md#integral-theorem).
For a smooth anisotropic target the remaining regular transfer
would have to use at least degree three on a nonary factor.
A source yielding just one point subject to a height or sieve
condition can also fall outside the finite-choice hypothesis.

[Exact checks](check_transfer.py) verify the last composition,
the degree-five rigidity on an explicit smooth model, and the
division-algebra formulas in split coordinates.
