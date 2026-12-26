# Every split of five and three

## Theorem

Let a cubic in eight active variables over $\mathbf Q$ have a
rational affine coordinate system in which
$$
                   F=G(x)+H(y),\qquad \dim x=5,\quad\dim y=3 .
$$
**Integral solubility on every full rational lattice coset is
decidable.** No further hypothesis on either polynomial is needed.

There is also a local principle. Write $C=G_3$, $D=H_3$,
$g=\nabla C$, $\Sigma=\{g=0\}$, and let $k(C)$ denote the maximum
dimension of a rational zero subspace. Assume

* the translation radical of $C+D$ is zero,
* $k(C)\le2$, and
* $G_2$ is nonzero on every nonzero rational vector of $\Sigma$.

Smooth local integral points at all finite primes then suffice
for Zariski dense integral solutions, retaining arbitrary simultaneous
approximation to such points. In a suitable subprogression there is
an asymptotic of order $P^5$ in boxes of scale $P$, with positive
constant and power saving.

This removes the remaining qualification in
[the singular quinary theorem](five-three.md#the-decision).
For the decision use [the missing-direction decision](one-square.md#decision-theorem)
if the first hypothesis fails. A witness against the second
supplies a [zero three-space](../../../../research/cubic-norm-strips/infinite-plane.md#theorem).
One against the third gives an
[active linear direction](../../../../research/cubic-norm-strips/status.md#one-linear-variable).
Run these searches alongside the integral-point and singular-prime
searches in [the earlier decision](five-three.md#the-decision).
A promised splitting itself can be found by enumeration.

The new case is $k(C)=2$ with rational singular directions, including
an entire rational plane of them. For instance take $p=7$ and let
$N$ be the norm in the power basis of $\sqrt[3]2$. Put
$$
  G_3=N(z)+p^2(u z_1^2+v z_2^2),\qquad
  H_3=pN(y),\qquad G_2|_{z=0}=u^2+v^2 .
$$
All remaining lower coefficients within the blocks are arbitrary.
Here $z,y$ are triples and $x=(u,v,z)$. The partial derivatives
in $u,v,z_3$ give $\Sigma=\{z=0\}$. The leading radical is
zero by the two independent quadratics and nonzero cubic on the
last $z$ axis, and by the three independent geometric factors of
the norm in $y$. Every integral local zero of the top at $p$ has
$z\equiv y\equiv0\bmod p$, by the residue field norm first modulo
$p$ and then modulo $p^2$. A rational zero space of dimension
three would reduce to one of that dimension by taking its saturated
lattice, impossible. Thus even the full top has $k=2$.

## A rank lemma for affine gradients

Here is a general observation, in any dimension $m$. For a rational
cubic polynomial $G$ let $C=G_3$, $M=\nabla^2 C$, $B=\nabla^2 G$,
and $g=\nabla C$. Suppose $C$ has zero translation radical and
$$
              \{[w]:g(w)=0,\ G_2(w)=0\}
                     \text{ is geometrically finite}.          \tag{1}
$$
Then the affine rank-$u$ locus of $B$ has dimension at most $u$.
Moreover on any subspace $W$ of a kernel of $B$,
$$
                    \dim\langle g(W)\rangle\ge\dim W-1 .        \tag{2}
$$
The bounds hold geometrically in characteristic zero and at every
sufficiently large prime. Thus on restriction to any previous
kernel in the [successive Hessian digits](one-square.md#a-shorter-period-at-fifth-powers),
an updated corank $d$ costs codimension at least $d-1$ in the
new variables. This also holds for a constant shift of the lower
block.

Indeed the zero set of $g$ on $W$ lies in the cone of (1), since
$w^t B(a)w=2G_2(w)$ for $g(w)=0$. Counting the equations for
the image span gives (2), also in all good characteristics.
Differentiating the rank equations makes the tangent to a lower
rank stratum annihilate $g$ of its kernel, giving the digit bound.

For the first assertion every affine gradient fibre of $G$ has
dimension at most one. On an irreducible component with
$\nabla G(x)=b$ the function $G(x)-b\cdot x$ is constant by
differentiation. Euler's identity therefore makes $G_2(x)$
affine linear there. At infinity its closure lies in (1).
Work in characteristic zero and take an irreducible rank stratum
of dimension $s>u$ and general rank $u$. At a general smooth
point $a$ let $T$ be the tangent and $K=\ker B(a)$. The restricted
gradient map has kernel of its differential $W=T\cap K$.
By generic smoothness and the fibre bound,
$$
                    1\ge\dim W\ge s-u>0 .
$$
Thus $W$ is a line and $T+K$ is the whole space.

Use the [moving-kernel argument][kernel] with the affine matrix.
Extend a generator $w$ to a local section of the kernel line and
differentiate $B(a)w(a)=0$ along $w$. Then
$$
                    M(w)w=-B(a)D_w w .
$$
The left side annihilates $T$ by differentiating the rank condition
on $K\times K$. The right side annihilates $K$, so both are zero.
Hence $W$ lies in (1) projectively. It must be fixed on the stratum.

The closure of the stratum is invariant under translation by $w$,
because the directional derivative preserves its ideal and one
can use Taylor expansion in characteristic zero. Also $B(a)w=0$
identically there, so $M(w)T=0$. Split the space as $T_0\oplus K$,
where $T_0$ complements $W$ in $T$. In this decomposition
$B(a+t w)$ has diagonal blocks $B(a)|_{T_0}$, $t M(w)|_K$ and
zero off-diagonal blocks. The first block is nonsingular of size
$u$ and the rank stays at most $u$. Thus $M(w)=0$, a contradiction.
Spreading out the fixed rank loci proves the assertion.

## Which singular curves meet the quadratic part identically?

Return to dimension five. It suffices to consider $k(C)=2$ and
at least one rational projective singular point. As in
[the quinary Hessian bounds](five-three.md#the-quinary-hessian),
$C$ is absolutely irreducible, $\det M\not\equiv0$ and
$\dim\Sigma\le2$. We show that (1) holds.

We give the part of the singular-curve argument needed here.
Compare [Yokoyama, *Stability of Cubic 3-folds*, (4.2)(ii) and (3.9)](https://projecteuclid.org/journals/tokyo-journal-of-mathematics/volume-25/issue-1/Stability-of-Cubic-3-folds/10.3836/tjm/1244208939.pdf#page=13).
Every secant joining two singular points lies on the cubic.
Consider an irreducible projective curve of singular points
over the algebraic closure.

If the curve spans $\mathbf P^4$, it contains **every** singular
point. Otherwise project from a singular point off the curve,
writing $C=x_0 Q(y)+R(y)$ with $Q,R$ coprime of degrees two
and three. Here $Q\ne0$ by zero radical. The projected curve
spans $\mathbf P^3$, so $\nabla Q$ does not vanish generically.
The identity $x_0\nabla Q=-\nabla R$ therefore recovers $x_0$
at a general point. This projection is birational and preserves
degree since its center misses the curve. But on the projected
curve $Q=R=0$ and the two gradients are dependent. The complete
intersection has multiplicity at least two there, by the
Jacobian criterion at a general smooth point of the curve.
Bézout gives degree at most three, whereas a curve spanning
$\mathbf P^4$ has degree at least four. This proves the claim,
which supplies a rational singular point on any such component.

The curve cannot span a hyperplane. Its secants would fill
that hyperplane, contradicting irreducibility. Indeed in
$\mathbf P^3$ two general tangent lines of a nonplanar curve
are skew, so the differential of the secant parametrization
has full rank. Otherwise the tangent lines are coplanar or
concurrent. Concurrence would make projection from the common
point constant by differentiation in characteristic zero.
If the span is a plane, the secants cover the plane. At least
one normal derivative restricts to a nonzero quadratic since
there is no singular surface. The curve is then a conic.
It remains to handle lines and conics.

Any two singular lines meet. Otherwise their join is a hyperplane
in the cubic, since every line through two singular points lies
on it. A rational singular line already contains a rational point.
For a nonrational one its conjugates are pairwise incident and
therefore concurrent or coplanar. In the coplanar case their span
is a rational plane on the cubic by the same join argument,
contradicting $k(C)=2$. Thus the common point is rational.
There is at most one rational projective singular line, by the
same argument.

For clarity we rule out even a conjugate pair of singular conics.
The plane of a conic lies on the cubic by secants, so a plane
defined over $\mathbf Q$ is impossible. Take two distinct conjugate
planes. They cannot meet along a line. Otherwise the join of
their conics fills the spanned hyperplane. Indeed a general
tangent line of one conic and one of the other meet the common
line at different points, so span that hyperplane. Apply the
differential of the join parametrization.

Write coordinates $(a,y,z)$ with $y,z$ pairs, so the two planes
are $z=0$ and $y=0$. Every monomial contains a $y$ and a $z$.
Along each plane the two normal derivatives are multiples of
the conic equation, with at least one nonzero since no surface
is singular. The conic contains the common point and is irreducible,
so the term $a T(y,z)$ has $T$ of rank one. Taking $T=y_1z_1$
therefore gives
$$
             C=a y_1z_1+q(y)z_1+r(z)y_1,
                \qquad q(0,1)r(0,1)\ne0 .
$$
The derivative in $a$ shows that a singular point has $y_1=0$
or $z_1=0$. In the first case the $z_1$ derivative forces $y=0$,
and in the second the $y_1$ derivative forces $z=0$. Hence the
two conics are the only singular curve components. Their pair
is Galois invariant. The two lines of normal derivatives on their
planes, generated by the covectors $z_1,y_1$, are intrinsic and
therefore invariant as a pair. Their common kernel is a rational
zero three-space, a contradiction.

Every geometric singular curve consequently has a rational point,
so $G_2$ cannot vanish identically on it. This proves (1).
In particular the first and later digit costs for the
[collision of two copies](five-three.md#higher-powers) hold
unchanged.


## Extra levels on a frequency subspace

Use the ten-variable collision $R=G(x)-G(x')$, frequencies
$v=(v_1,v_2)$ and normalization of
[the common prime and square estimate](five-three.md#contacts-for-a-collision).
That argument through the geometric bounds is unchanged, giving
$$
   A_{p^e}(v)\ll p^{ei/2}\quad(e=1,2),\qquad
   (c_0,\ldots,c_5)=(0,1,2,3,4,6).                              \tag{3}
$$
Here $i$ is the level on reduction, given by the cone dimension of
the contact, and $c_i$ bounds its frequency codimension from below.
At zero reduction take level five.

We can improve the estimate on any fixed rational subspace
$W^\perp$ where $W$ is a singular space of $R_3$ of even dimension
$b=2$ or $4$ and $R_2|_W$ is nonsingular. There are conical
levels of codimension at least $i$ **inside $W^\perp$** giving
the same estimate at both exponents. Only use this extra list
when the rational frequency belongs to $W^\perp$, and cap its use
by the original estimate.

To see this, complete the square along $W$. There is no cubic
term involving two directions of $W$, by polarization. The
result is $Q(t)+A(z)$ with $\dim t=b$, $\dim z=10-b$, $Q$
nonsingular and $A$ nonconstant by irreducibility of $R$.
The shift in $t$ may be quadratic in $z$. At a nonzero reduction
$(0,w)$ the prime sum is, up to sign, $p^{1+b/2}$ times the
additive sum with phase $w\cdot z$ over $A=0$. Indeed the Gauss
sum is independent of the unit scalar in even dimension, and
the missing zero scalar gives no contribution after summing in
$z$. Apply [the finite-map levels][finite] to the inclusion of
this hypersurface of dimension $9-b$. This is exactly (3) with
the new codimensions. At the square, stationarity modulo $p$
requires
$$
                   t=0,\quad A=0,\quad \alpha\nabla A=-w .
$$
The shifted derivatives give these equations since the $t$
derivative vanishes. Including the unit scalar, the domain has
dimension $10-b$, so fibre dimensions give the required conical
levels, using closures of the jumping loci. These bounds spread
out as in [the one-coordinate proof][finite]. Take the union
of the two lists at each level, including the origin.

We also use [the common vertical drop][vertical] on a fixed
rational singular space of dimension one or two, even with
degenerate quadratic part. This gives level at most $b-1$
off a proper exceptional cone of its annihilator. All these
improvements are valid on the prescribed reduction without
conditions on the lift. We use only finitely many such spaces.

## The rational counts

For an integer frequency, take the smallest available level from
(3) and the extra lists applicable to that rational vector. Call
this $J$ in characteristic zero. After reduction take the minimum
over the very same lists. For $v=v_0+m z$ in a box of radius
$Y\ge1$ in the ten integer variables $z$, the number at rational
level at least $i$ is
$O_\epsilon(L^\epsilon Y^{10-\rho_i})$, where $L$ bounds the
scale and all coordinate magnitudes and
$$
              (\rho_0,\ldots,\rho_5)=(0,3/2,8/3,9/2,6,15/2).
                                                                    \tag{4}
$$
These bounds summarize the full loss from allowing a rational
singular plane. We prove them next.

Use the Zariski closures of the rational points, component by
component. At a general rational point of a component of codimension
$c$ the tangent annihilator $U$ is rational of dimension $c$ and
contains the original contact. Use also the rank-ten argument
after [the geometric contact bound](five-three.md#contacts-for-a-collision).
If $c=i\ge2$ that contact must be entirely singular. Otherwise
the family fills the smooth leading hypersurface and bounds its
generic Hessian rank by $11-i$.

At $i=1,2$ remove the general parts of the rational linear components
with $c=i$ by the common vertical drop. Indeed the contact fills
the fixed annihilator, which is singular, also at level one because
the gradients lie on every general frequency line. For nonlinear
components use [Pila and the homogeneous quadric count][pila].
They give saving $3/2$ at level one and $8/3$ at level two.
Smaller dimensions throughout use finite linear projection.

Write $A$ for the rational singular two-space of $C$, if any,
unique as proved above. Its quadratic restriction is nonsingular
since $G_2$ has no rational zero there. Use the extra lists for
$A\oplus0$, $0\oplus A$ and $A\oplus A$ when they exist. We use
the following fact repeatedly. If a two-dimensional irreducible
subcone of $\Sigma$ lies in a rational space of dimension at most
three, then it is $A$. Indeed in dimension three the restricted
cubic is nonzero by $k(C)\le2$. A singular divisor in it forces a
repeated rational linear factor, and the subcone fills that plane.
The dimension-two assertion is immediate.

### Level three

Consider first $c=3$ and next $c=4$ linear components. A smooth
contact of dimension at least three is impossible in the first
case by rank ten. In the second case it would give a family of
projective dimension at least $(9-4)+(3-1)=7$ inside the fixed
projective three-space of $U$, since each smooth point determines
its frequency. Thus take a three-dimensional cone of singular
contacts. One block projection has dimension two, and lies in a
rational space of dimension at most three, since otherwise projection
on $U$ is injective. So it is $A$.

If the other projection has dimension one, the contact fills
the product, and $v$ annihilates one of $A\oplus0$, $0\oplus A$.
By the extra levels the remaining frequencies have full codimension
at least $2+3=5$. If both projections have dimension two,
the contact lies in $A\oplus A$. At $c=3$ this puts $U$ inside
$A\oplus A$, so the frequency component is linear. Indeed its
tangent contains the fixed six-space $(A\oplus A)^\perp$.
Projection modulo this six-space has generic rank one and hence
one-dimensional image closure in characteristic zero. This
irreducible cone is a line. Its inverse image has the same
dimension as the component.

In either linear case $U\cap(A\oplus A)$ has dimension at least
three. It contains a rational two-space $W$ with nonsingular
quadratic restriction, since the restriction of a nonsingular
four-dimensional form to a hyperplane has rank at least two.
Use the extra list on $W^\perp$ for saving at least five.
There are only finitely many choices needed. First take the
components of codimension three in the original rational closure.
The reductions just made leave codimension at least five on
those components. Then consider the linear components of codimension
four in that closure. On the nonlinear ones Pila gives $9/2$,
as required.

### Levels four and five

A four-dimensional contact entirely in $\Sigma\times\Sigma$
fills a product of two components of dimension two. Thus $v_i$
annihilates the corresponding projection for each $i$. If either
projection is $A$, the extra levels give codimension at least
$2+4=6$. Otherwise both rational spans have dimension at least
four, giving at least eight since there are only finitely many
such products. Singular contact of dimension five is impossible.

Take now a contact component of dimension $j=4$ or $5$ with
general point smooth. The projection bounds in
[the high-level argument](five-three.md#the-two-high-levels)
apply. A nonzero block frequency has projection dimension $r\le3$,
and when $r\ge2$ the possible block frequencies lie in a cone
of dimension at most $5-r$. These statements use just (1) of
that proof, namely $\dim\Sigma\le2$ and nonvanishing of the
ambient leading Hessian determinant. A zero block frequency
therefore gives total codimension at least seven for $j=4$,
eight for $j=5$. With both frequencies nonzero the projection
dimensions add to at least $j+1$, by the common gradient scalar.
Thus one is three, and both are three if $j=5$.

Here is the key observation for a three-dimensional projection.
On its closure write
$$
         g(z)=\lambda(z)v_i,\qquad f(z)=v_i\cdot z.
$$
The scalar $\lambda$ is a homogeneous quadratic on this cone,
not identically zero. On the smooth open, $3C=\lambda f$ and
$dC=\lambda\,df$. Thus
$$
                       f\,d\lambda=2\lambda\,df .
$$
The quotient $f^2/\lambda$ is constant by characteristic zero.
Consequently the whole zero set of $\lambda$ is in $v_i^\perp$.
It has dimension two and lies in $\Sigma$. If a component
there is $A$, then $v_i$ annihilates $A$. Otherwise $v_i$
annihilates the rational span of one of finitely many cones
of dimension two in $\Sigma$, of span dimension at least four.
In this latter case there are only finitely many possible
frequency lines for that block.

For $j=4$ the first alternative gives full codimension at least
six by the extra levels. A fixed frequency line in one block
leaves at most three dimensions for the other block, again enough.
For $j=5$ two copies of the first alternative use the extra
list on $(A\oplus A)^\perp$ and give at least nine. Otherwise
one fixed frequency line leaves at most two dimensions in the
other block, giving at least seven.

Finally equality at codimension seven on a linear component
of level five would give a family of smooth projective contacts
of dimension at least $(9-7)+(5-1)=6$ inside the fixed projective
six-space of $U$, by uniqueness of the gradient direction.
Thus $R_3$ vanishes on a rational seven-space. Each projection
kernel then has dimension at most two by $k(C)\le2$, so each
projection is surjective. A nonzero kernel vector for one
projection makes $C$ invariant under a translation on the other
whole block, impossible. Pila on nonlinear components now gives
$15/2$. This proves (4).


## The estimates and decision

Use [the sieve on two equal copies](five-three.md#a-sieve-on-the-two-equal-copies)
with (3) and (4). For a rational frequency of effective level $J$,
choose a list attaining that minimum. A prime at which the
effective level rises divides a nonzero defining value of the
next level in that list. For a vertical drop off an exceptional
cone, use a defining value of that cone. All these values have
polynomial height after clearing fixed denominators. Hence the
same divisor bound applies, while every reduced level still
imposes at least the original geometric codimension $c_i$ in
ten variables. The progressions used in the rational counts may
always be counted by containing algebraic components as above,
including the cases distinguished by membership in extra subspaces.

The only changes in (5) of that sieve are as follows.

* At $J=5$ the saving $15/2$ still pays $D_0^{5/2}$ when
  $Y\ge D_0^{1/3}$.
* At $J=2$ the cost is at most $D_0d_5^{1/2}$. If $R_5>Y$
  use $Y^5$ as before. Otherwise the saving from counting the
  actual progressions is
  $Y^{8/3} R_5^{6-1-8/3}\ge D_0^{8/9}d_5^{1/2}$.
  This costs $D_0^{1/9}$ overall.

Here $D_0$ is the scale of the cube-free modulus, $d_5$ the
product of its powers of reduced level five, and $R_5$ the
radical of $d_5$. Thus for $Y\ge1$ the normalized bound becomes
$$
      \ll_\epsilon L^\epsilon D_0^{1/9}
                          \max(1,(D_0/Y^3)^{10/3}).
$$
For the other powers use [the same period table](five-three.md#higher-powers)
by (1) and (2) above. In (8) of that calculation replace
$X^{1/16}$ by $X^{1/9}$. Indeed $D_0\asymp X/r$, so extracting
$X^{1/9}$ leaves still better Euler exponents at powers in $r$.

The [positive minor arc calculation](five-three.md#minor-arc-bound)
therefore applies with loss $1/9$ in place of $1/10$. To spell
out the final margin, the two radii there now cost, up to epsilon
powers,
$$
      X^{-1/18} U^{-4},\qquad
      P^{-1}X^{11/18}\ll P^{-1/12},
$$
respectively, since $XU\ll P^{3/2}$ and $X$ or $U$ is at least
a constant times $P^\delta$. Hence the power saving survives.
The [ternary collision, major arcs and approximation](five-three.md#returning-to-eight-variables)
need no further change. In particular their use of
[OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf)
through the uniform counting theorem is unchanged.

Run [the split checks](check_split.py) and
[the digit checks](check_five_three.py). The splitting in the
theorem concerns the full polynomial. Unrestricted mixed terms
between the five and three blocks remain outside this argument.

[kernel]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/zeroplanes.tex#L29-L92
[finite]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/passiveprojection.tex#L11-L104
[vertical]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/verticallevels.tex#L1-L137
[pila]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/strictcontact.tex#L65-L110
