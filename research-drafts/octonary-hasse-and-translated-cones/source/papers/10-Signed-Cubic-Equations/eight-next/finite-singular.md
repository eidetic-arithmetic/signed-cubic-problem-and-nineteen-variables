# Finite weak approximation with a singular boundary

## Theorem 1

Let $F$ be a number field and $X=(C=0)\subseteq\mathbf P^{n-1}_F$
a cubic, with $n\ge7$. Assume

* $\dim\operatorname{Sing}(X_{\bar F})\le n-6$,
* the Gauss map on the smooth locus has generic rank $n-2$,
* $X$ has a smooth $F$-point.

In the closure of the smooth rational points in **any finite product
of smooth local loci**, one can change any nonarchimedean component
arbitrarily, preserving the others. In particular the smooth rational
points are dense in every finite product of smooth finite local loci.

For a residual octonary translated cone the rank hypothesis is automatic
by [Pencils §16](../pencils/gauss.tex#L4). Thus **the only projective
question needed for these cones is existence of a rational point**.
There is no extra local line or field-of-definition condition on a
singular curve or surface.

The proof adapts the [smooth finite-place argument](../../../research/cubic-norm-strips/finite-seven.md#an-ordinary-chord).
We give the changes to the geometry and to both arithmetic cases. In
particular the use of compactness in enlarging a plane needs a replacement
over the unramified union. The [example below](#three-separate-regions)
has neither a line nor a singular point over any local quadratic tower
at two.

## The starting point and the tangent sections

Work in characteristic zero except in the indicated residue calculations.
Write $H_A=\ker dC_A$ for a projective tangent hyperplane,
$Q_A(w)=dC_w(A)$, and $T$ for the symmetric polarization of $C$.
The singular dimension bound gives geometric integrality, and full
Gauss rank excludes a nonzero translation radical. Every positive
dimensional component of a Gauss fiber has dimension at most $n-5$.
In its projective closure the gradient is one fixed row times a
quadratic. The zeros of this quadratic are singular points, giving
the bound. Consequently **every** smooth point $A$ has a geometrically
integral tangent section. Its singular set is in the union of the
singular locus and that Gauss fiber, whereas a reducible or nonreduced
section in $\mathbf P^{n-2}$ would have singular dimension
at least $n-4$.

For general $A$ the second form on $H_A/A$ is nonsingular by
the differential of the Gauss map. At any smooth point where this
form is nonzero, the third point on a general tangent line parametrizes
the tangent section. Its local image is dense at all smooth local
points of the section. Indeed the inverse projection is rational,
and every nonempty smooth local open is Zariski dense.

The [conjugate tangent parametrization](../../../research/cubic-norm-strips/smooth-secants.md#conjugate-tangent-sections)
is dominant here as well. For a smooth rational starting point $O$,
the two residual points $x,y$ on a general chord through $O$
are distinct and separately dominant since both polar tests are
proper. For general $x$ the tangent section meets the full Gauss
rank open. Otherwise an infinite family of distinct integral
divisors would lie in a fixed proper closed set. Thus its Gauss
image has dimension $n-3$. The same holds at $y$, and the
normals at $x,y$ are already distinct by transversality.
For independent general points $r,s$ of their tangent sections,
the four normals at $x,y,r,s$ are independent, and the chord
$rs$ is ordinary by spanning of the sections. The projection
modulo that chord of the two section tangents has annihilators
in the two disjoint pairs of normal spans. Hence their sum fills
the quotient, and the differential of third intersection is onto.
Interpolation independently in the two residual roots gives the map
over $F$. This is also the [argument for singular cubics](../pencils/secants.tex#L48).

A smooth rational point $O$ has a local neighborhood in the image
of some such dominant rational map followed by a reflection. Choose
a submersive rational parameter with output $B$ making an ordinary
chord with $O$, and reflect in its third point. This is a local
isomorphism there. In particular we may replace a rational seed
by a nearby rational seed with **full second rank**, simultaneously
at the finitely many places under consideration, by approximation
on the parameter space. We use such a seed throughout. A tuple
only in the rational closure can first be approximated by such
seeds. It suffices to reach a general smooth local target $P$
with $OP$ ordinary, by density and closure.

### Two local operations

We record explicitly which versions of the smooth operations apply.

1. **Quadratic descent of open sets.** The
   [coalescence construction](../../../research/cubic-norm-strips/tower-lines.md#coalescing-conjugate-intersections)
   applies to general smooth targets $A$. The nonsingular second
   form on the tangent quotient has at least five variables, so it
   has a smooth isotropic direction over every finite completion.
   One can require $C(w)\ne0$ there by density and integrality of
   the tangent section. In the step $K(\sqrt d)/K$ the equations
   $Q_A(h)=0, dC_A(h)+d\rho^2C(h)=0$ have independent derivatives
   near $w$ for small $\rho$. The conjugate points
   $A\pm\rho\sqrt d\,h$ return $A$ by third intersection.
   Thus the third-intersection map on the restriction of scalars
   descends any open set in the upper image closure to its lower
   smooth points, using density at the nongeneral ones. The same
   map works for every target in that open set. Throughout, finite
   local towers are realized by number field towers by approximation
   to square classes and by lifting irreducible residue polynomials.
2. **A line with nonconstant normal.** It suffices at an upper
   local stage to have a line $L\subset X$ whose smooth part has
   nonconstant Gauss map. Indeed the normal quadratics on $L$
   contain a squarefree member, since a linear system of binary
   quadratics of dimension at least two cannot consist of squares.
   For general $P$, $dC_B(P)=0$ on $L$ therefore has two
   simple roots. Its discriminant is a nonzero quadratic on the
   ambient space and cannot vanish on $X$. At most one root is
   fixed by a base point. Choose a moving root away from any fixed
   finite exceptional set, over one fixed quadratic tower obtained
   by adjoining square roots of representatives of all local square
   classes. At a general smooth point of $L$ the second form is
   nonzero by separability of its normal map. The normal at $P$
   avoids the normal curve. For a general starting output $R$
   of the dominant parametrization, $A=H_R\cap L$ varies
   dominantly on $L$ by zero radical and degree. Choose it smooth,
   of nonzero second form, with normal different from that at
   $B$. The normal at $R$ also avoids the curve. The three
   tangent steps $R\to A\to B\to P$ now reach $P$ in local
   image closure, since each arrival is smooth on the preceding
   section. The simple root persists on a neighborhood. Descending
   the added quadratic steps gives a map dense on the smooth local
   locus at the original stage. This proves the required variant of
   [the line argument](../../../research/cubic-norm-strips/tower-lines.md#three-tangents-over-the-larger-field),
   including a line through one singular point.

In particular **any line through our seed** works in operation 2.
For $L=\langle O,u\rangle$, the polar $T(O,u,-)$ is independent
of $T(O,O,-)$, since the class of $u$ is a nonzero tangent
direction and the second form at $O$ is nonsingular.

## A bound over the unramified union

Here is a replacement for the use of ambient smoothness at
[the graded lattice step](../../../research/cubic-norm-strips/visible-plane.md#at-least-one-direction).
Let $K$ be any henselian discretely valued field of characteristic
zero, $V$ finite dimensional, and $D$ a cubic form with no
nonzero zero over $K$. Then the function $v(D(y))$ is bounded
above on the unit sphere for an ordinary basis norm.

First, $D$ stays anisotropic over the completion. Indeed any
point of the projective zero locus over the completion belongs
to a smooth locally closed $K$-stratum, by recursively taking
the smooth open of the reduced scheme and its complement in
characteristic zero. Near such a point choose an affine chart and
local equations with invertible Jacobian in the dependent coordinates.
Approximate all coordinates by $K$-coordinates to arbitrary
precision, hold the independent ones fixed, and use the multivariate
Hensel lemma. The determinant has fixed finite order and the errors
can have arbitrarily high order. The resulting point stays in the
chosen open, a contradiction.

On the completion, $|D(y)|^{1/3}$ is a nonarchimedean norm. On
any independent pair the binary cubic is irreducible and its roots
have equal valuation, giving the ultrametric inequality by taking
the product of the three linear factors. Equivalence of norms on a
finite dimensional space over a complete valued field gives the
claimed uniform bound. This last fact needs no local compactness.
One proves it inductively by completeness of the subspace on the
first coordinates, hence its positive distance from the last basis
vector, which bounds the last coordinate and then all the others.

In particular the bound holds on the union of the unramified
extensions of degrees $2^i3^j$ of a finite local field. This union
is henselian and discretely valued. If $h=v(D)/3$ on $V$ there,
$h\ge0$ is a full lattice by the bound. Each of its three grades
modulo one has dimension at most one over the residue field.
For two vectors at the same grade the reduced binary cubic at
that grade has nonzero constant and leading terms and a nonzero
root over this residue field, whose finite extensions of degrees
two and three are trivial. This gives a linear dependence of the
leading classes. Thus $\dim V\le3$, or $\dim V\le2$ if the
integral grade is absent.

## The ordinary chord and visible planes

Use [the normalization of the chord](../../../research/cubic-norm-strips/finite-seven.md#an-ordinary-chord)
with the seed and target as axes. Over the union of quadratic
towers, whose value group is $\Gamma=\mathbf Z[1/2]$, write
$$
 C=XY(X+Y+L(u))+XQ(u)+YR(u)+D(u),\qquad
 h(u)=\min\{v(L(u)),v(Q(u))/2,v(R(u))/2,v(D(u))/3\}.
$$
If $h(u)=\infty$ off zero, the line through $O,u$ works
by operation 2. If some finite height in $\Gamma$ has a leading
term among $Q,R,D$, scaling gives the
[visible plane](../../../research/cubic-norm-strips/binary-plane.md#theorem).
Here are all the modifications to that proof.

* The plane through the chord can still be perturbed to have
  smooth characteristic-zero section while keeping its reduction.
  The chord is transverse and disjoint from the singular set.
  A general plane through it misses that set by dimension, and
  Bertini applies on the smooth open off the chord. The seed remains
  fixed.
* In [enlarging the plane](../../../research/cubic-norm-strips/visible-plane.md#measuring-one-direction)
  over the union allowing unramified cubic steps first, every current
  space $W$ contains $O$. Infinite height for $u$ in its
  complement means $C(x+tu)=C(x)$ on $W$. Stop enlargement
  immediately and use the line $Ou$, even if $u$ is singular.
  This gives a dense map on the smooth locus at the unramified
  cubic stage after quadratic descent. The same rule applies in the
  [pure-cube case at three](../../../research/cubic-norm-strips/binary-plane.md#enlarging-the-reduction).
  When the one-direction argument or its characteristic-three variant
  forces $h=v(D)/3$ on the whole complement, the preceding
  uniform bound supplies exactly its grade dimension estimates.
  All other steps of the two-direction proof are valuation
  inequalities and identities on the restriction. They give the
  same vertex-free five-variable reduction. At two the exceptional
  cusp or tangent-conic alternative still uses only its plane
  reduction.
* For a line avoiding the singularities of the threefold reduction,
  the Hensel lift in [the two line cases](../../../research/cubic-norm-strips/good-planes.md#the-two-types-of-lines)
  has nonconstant normal since two coprime quadratics survive
  there. Use operation 2. For a line meeting a singularity the
  three Hensel solves in that proof supply smooth arrivals and
  varying normals upstairs. Our tangent sections are integral at
  every smooth center, and general starting lifts have nonzero
  second form by full Gauss rank. This applies also to the
  [hyperplane times quadric calculation](../../../research/cubic-norm-strips/binary-plane.md#a-hyperplane-times-a-quadric).
  The residual chord and final reflection tests there use the
  reduction alone. An open disk of smooth lifts is Zariski dense
  on the characteristic-zero cubic, so the general choices of
  starting lifts remain available. These arguments provide the
  same ambient neighborhoods of all lifts of smooth plane residues.
* [Descent on the component of the seed](../../../research/cubic-norm-strips/component-trace.md#what-a-single-map-can-supply)
  uses a smooth generic plane section. In the ambient variety the
  four-point operation is a rational formula tested on that plane.
  The ranks, projection and trace calculation are unchanged.
  The extra triple-contact tangent in the
  [second map](../../../research/cubic-norm-strips/plane-trace.md#the-trace-and-the-missing-factor-of-two)
  exists at a general point of the plane section, since it contains
  $O$ of full second rank. This also holds on every nearby smooth
  section through $O$. The open-set arguments in this descent
  use compactness of the plane curves and local smoothness at the
  points used, all in the ambient smooth locus. Operation 1 supplies
  the quadratic descents. The result is one rational map whose local
  image closure contains neighborhoods of $O,P$.

Here is the precise field bookkeeping in this branch. One may take
finite local towers
$$
 K=F_v\ \subseteq\ K_1\ \subseteq\ K_2\ \subseteq\ K_3,
$$
where the steps to $K_1$ are quadratic, those from $K_1$ to $K_2$
unramified cubic, and those to $K_3$ quadratic. They are matched
by number field towers $F\subseteq F_1\subseteq F_2\subseteq F_3$,
with the same degrees at the specified places. The smooth elliptic
section and the original three chord points are available over
$K_1$. Only $O$ is required over $F$. The line or the residual
choices in the enlargement are local tests over $K_3$ of a
map defined over $F_3$. In particular a formula with a center
supplied only by the local field is used by varying the center
in a previous image closure.

For each quadratic step the parameters of the upper map are
expanded in a field basis over the lower number field. Its two
conjugate outputs then have a third intersection given by rational
functions over that lower field. Operation 1 proves the local
image assertion for this map. At $F_2$ we therefore have a
map whose $K_2$-image closure contains ambient neighborhoods
of all smooth plane residue lifts, including the subgroup $J(K_2)$
reducing to the smooth part of the component of $O$. If a line
supplied the map, this follows by density. When
$K_2=K_1$ this already includes neighborhoods of $O,P,R$,
where $R$ is the third chord point.

For one cubic step $L/K'$ inside $K_2/K_1$, expand the upper
parameters similarly and take the three conjugate outputs and
$O$ as inputs to the
[four-point formula](../../../research/cubic-norm-strips/plane-trace.md#pulling-the-equation-back-to-four-coordinates).
The symmetric formula with its auxiliary linear kernel parameters
is over the lower number field even if the global cubic extension
is nonnormal. Only the image test takes place on the elliptic
section over $K'$. With $b$ the plane class minus $3O$, the
lower image closure contains $3b-2\operatorname{Tr}_{L/K'}J(L)$.
The independent conjugate-tangent operation over the lower
number field supplies $3E(K')+\mathbf Z b$, as in the component
proof. The chord and neighborhood calculation there gives the
next lower hypothesis on $J$ as well as neighborhoods of $O,P,R$.
Iterating produces the map over $F_1$. In the cusp or tangent-conic
case at two, case 2 of the component proof starts directly over
$F_1$. Finally quadratic descent through $F_1/F$ gives the map
over $F$ itself. These are descents of rational formulas on
affine parameter spaces. Neither descent of a chosen local plane
nor weak approximation over an upper number field has been assumed.

In the infinite-height and visible cases this finishes the local
construction. It remains to consider the case where only $L$ can
lead at finite heights belonging to $\Gamma$.

## The two fractional grades

The [weighted reduction](../../../research/cubic-norm-strips/finite-seven.md#the-two-nonzero-valuation-classes)
is unchanged. On the complement or on $\ker L$, of dimension at
least $n-3$, all nonzero heights are $v(D)/3\notin\Gamma$.
At a finite stage the two grades have dimensions at most three by
Chevalley–Warning and are both nonempty. The coefficient bounds
come from evaluating at tail scales approaching the two grade
boundaries. Without a third main coordinate the block sizes are
$(2,3)$ or $(3,3)$. With a third main coordinate the triangle
calculation also allows $(1,3)$ or $(2,2)$. This exhausts the
possibilities up to interchanging blocks.

The [six Hensel equations](../../../research/cubic-norm-strips/weighted-twist.md#the-six-coefficients)
and the [two exceptional block calculations](../../../research/cubic-norm-strips/finite-seven.md#chords-in-the-triangle)
use only the weighted coefficients. They produce the same chains
of twisted cubics with four independent columns and surjective
differential of the ten coefficient equations. The endpoints
are smooth by their binary projections. In particular solvability
persists for endpoints varying in smooth ambient neighborhoods.

The relevant issue is whether a nearby span can cut a smooth
cubic surface. A general four-space still does so by Bertini,
since its projectivization misses the singular set by dimension.
In the [smoothing argument](../../../research/cubic-norm-strips/weighted-twist.md#smoothing-the-span)
the other smoothness conditions concern **the restrictions to
nearby four-spaces**. The weighted comparison on them excludes
a singular point over every extension of degree prime to three,
using only the two binary derivatives. Thus every singular surface
occurring there is integral with exactly three conjugate singularities,
and the same calculation with the normal bundle bounds its family
of relevant twisted cubics by two dimensions. Consequently matrices
with such singular spans have dimension at most
$4(n-4)-1+2+4=4n-11$, strictly below the smooth local dimension
$4n-10$ of the lifted matrix. Hence the lifted curves can be
approached by ones spanning smooth sections.

Now use the [four-input operation on a twisted cubic](../../../research/cubic-norm-strips/twisted-net.md#local-theorem)
on those smooth sections and take limits, just as in
[the passage to neighborhoods](../../../research/cubic-norm-strips/finite-seven.md#finishing-the-approximation).
The initial neighborhood at $O$ was proved above. At each link
the four inputs can be varied independently in the previous image
closure, and one map covers all ordinary parameter charts using
linear combinations of maximal-minor relations. This supplies
neighborhoods at the two ends, also for the two links through a
third side of the triangle. Quadratic descent by operation 1
again gives neighborhoods of $O,P$ over the desired completion.

Finally the ordinary chord and its two centers $P,O$ take $O$
to $P$ in two reflections. Approximate these centers independently
by the rational map just constructed. At all other specified places
use the same general parameter for both centers, so the reflections
cancel. Weak approximation on the parameter spaces and passage to
the limit prove Theorem 1.

## Consequence for octonary cosets

Let $C$ be a rational form with eight variables, zero translation
radical and $k(C)\le1$, where $k$ is the maximum rational
vector dimension of a zero space. Suppose $\dim\operatorname{Sing}X\le2$
and $X$ has a rational point. Then the smooth rational points are
dense at every finite list of smooth local loci. For a rational
singularity, projection from it gives this directly since the
quadratic coefficient is nonzero by zero radical. Otherwise
[Pencils §16](../pencils/gauss.tex#L4) gives full Gauss rank, and
Theorem 1 applies.

For $C(x-b)=0$ with rational $b$ on a full rational lattice
coset, translate the coset back and clear common denominators.
If there are smooth integral zeros in this coset everywhere locally,
approximate the finitely many required directions. A rational
representative can be rescaled simultaneously to approximate the
chosen local vectors. Multiply by an integer clearing its remaining
denominators and close to one at the prescribed primes, using CRT.
This gives an integral solution in the coset. As in
[the cone decision](../radial/endpoint.tex#L199), interleave enumeration
with a search for a prime without a smooth integral solution, using
the singular-prime decision there in the latter case. This is a
decision whenever the rational seed is guaranteed on the everywhere
smoothly soluble branch. In particular it decides the singular-curve
cases of [Pencils §17](../pencils/low.tex#L4), with the arithmetic
inputs of that first-point theorem. No assertion about the first
rational point in the other cases has been used.

## Three separate regions

Let $K=\mathbf Q(\theta)$, $\theta^3+\theta^2-2\theta-1=0$,
and $N$ its norm in the power basis. Consider the octonary form
$$
          XY(X+Y)+2N(z)+4N(w).
$$
Its seed $X=-1,Y=-2,z=w=1$ has nonsingular ambient Hessian,
hence full tangent second rank. Over the splitting field the singular
locus has $X=Y=0$, with at most one surviving coordinate in
each of the two triples of conjugates. It is the union of nine
lines. At two the defining polynomial is irreducible and separable
in reduction. Over every finite local extension of degree prime
to three the cubic field remains unramified of degree three and the
two nonzero norm terms have valuations $e,2e\bmod 3$, with
$e$ the ramification index. Thus the singular set has no point
over any such extension. A line on the cubic would project
isomorphically to the binary coordinates, since its kernel would
require cancellation between these norm terms. After enlarging the
residue field quadratically if necessary, choose on this line
$X,Y,X+Y$ all units. Their product has order zero, distinct
modulo three from the other two orders, which makes cancellation
impossible. This excludes a line even over any quadratic tower.

Theorem 1 gives approximation through all three binary residue
regions. The [exact check](check_finite.py) verifies the norm,
inert reduction, seed, full rank, and singular support, and exhibits
representatives of the three regions. The proof above
provides the approximation and the exclusion over entire towers.
