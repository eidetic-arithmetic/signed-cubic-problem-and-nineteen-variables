# Local replacement along a good plane, without a line assumption

## Theorem

Let $D:C=0$ be a smooth cubic in $\mathbb P^{n-1}$
over a number field $F$, $n\ge7$, and $k=F_v$
a finite completion. In the closure of rational
points in any finite product of local point sets,
suppose the component at $v$ is $O$. It can be
changed to $P\in D(k)$, fixing all other components,
whenever the following holds.

Over **some tower of quadratic extensions of $k$**
there is a plane through $O,P$ whose restriction
of $C$ in suitable linear coordinates, up to a scalar,
is integral with smooth plane cubic reduction.

The plane need only be local. The tower may be
empty. The criterion can be iterated along a
finite chain of such pairs, with different planes
and different towers. The whole cubic may have
arbitrarily bad reduction. All residue
characteristics are included.

The point is to remove the line assumption in
[elliptic trace descent](plane-trace.md#replacement-theorem).
A line appearing in a reduction can be singular
there and need never lift as a line over the
permitted fields.

## The two types of lines

First take $O\in D(F)$ and suppose the given
plane, with equation $G=0$ on it defining $E$,
is already over $k$. By
[enlarging the plane](visible-plane.md#theorem)
there is a five-dimensional restriction over
an unramified extension of degree $3^a$ followed
by a quadratic tower, with geometrically integral
cubic threefold reduction $Y$, without vertex and
with singular locus of dimension at most one.
Scale the remaining basis vectors sufficiently
small to make the full reduction a cone over
$Y$. Its reduction on the original plane remains
$\bar E$. Over the union of residue extensions
of degrees $2^i3^j$ choose a
[line with varying tangent](residue-lines.md#lemma)
on $Y$, say $\ell$. All choices can be made at
a finite stage, still of the stated form by
[the common tower property](visible-plane.md#theorem).
Every local tower used here can be matched by
a number field tower by lifting irreducible residue
polynomials and approximating square classes.

If $\ell$ avoids the singularities, the normal
quadratics on it have no common zero. Two linear
combinations have no common zero after at most a
further allowed residue extension. Indeed first
choose one nonzero member and then avoid the
hyperplanes given by its geometric roots.
Their products by varying linear forms span the
four binary cubics by coprimality. This is exactly
the derivative of the four line equations on a
Grassmannian chart. Hensel lifting gives a line
on $D$ at the upper stage. By
[quadratic descent for lines](tower-lines.md#replacement-theorem)
at the unramified stage there is a dominant rational
map from affine space over the corresponding number
field with dense local image. The argument there
works over any number field. We may pass directly
to [the descent below](#descending-the-neighborhoods).

Otherwise $\ell$ passes through a singular point
$S$. The gradient on it is one linear factor
vanishing at $S$ times a linear pencil, with two
independent coefficient vectors. Write $H_U$ for
a tangent hyperplane at a smooth point of $Y$ and
$F_0$ for its cubic equation. For general $U\in Y$,
$$
                 A=\ell\cap H_U
$$
is a single smooth point. Indeed
$d(F_0)_U(S)$ is a nonzero polynomial in $U$
since $S$ is no vertex. Its degree is two so
it cannot vanish on $Y$. At $A$ the hyperplane
$H_A$ contains $\ell$, so is distinct from $H_U$.

For general $Z\in Y$ the equation in $B\in\ell$
$$
                         d(F_0)_B(Z)=0
$$
has a simple root $B$ different from $S,A$.
The varying linear factor evaluated at $S$ or
$A$ gives a nonzero linear polynomial in $Z$,
and $Y$ spans the ambient space. Require also
$d(F_0)_Z(S)\ne0$. Now $H_A,H_B$ are independent
by the pencil description, and $H_Z$ does not
contain $\ell$ while $H_B$ does.

Use arbitrary local lifts of $U,Z$ on $D$ with
the indicated smooth projections. All residue
tests hold for the cone, since they use only
projected coordinates. First lift $A$ by
$C(A)=dC_U(A)=0$, using the two independent
rows just found. Next lift $B$ by
$$
                 C(B)=dC_A(B)=dC_B(Z)=0.
$$
The first two derivative rows in $B$ are
independent and annihilate the line. The third
does not, by simplicity. Thus Hensel works for
both steps. Each endpoint is smooth on the
preceding tangent section. Moreover the second
forms at $A,B$ are nonzero. The projective Gauss
map already has nonzero differential on the
residue line there, hence its differential on
the ambient tangent is nonzero upstairs. Choose
the lift of $U$ general so its second form is
also nonzero. The
[three successive tangent operations](tower-lines.md#three-tangents-over-the-larger-field)
from $U$ therefore reach $Z$ in local image
closure. In particular the argument does not
require the line $AB$ to lift.

## One map for all the residue disks

Here are the initial and final points needed for
the second case. For every $R\in\bar E$ reflection
$\tau_R$ on $Y$ is birational. Both polars are
nonzero, as can be checked on the smooth plane
using [independence of the partials](visible-plane.md#measuring-one-direction).
On the complement of the two polar sections
ordinary chords give the involution.

Choose $U$ as above with $V=\tau_{\bar O}(U)$
also general. This uses only an open condition
on $Y$. Lift $U$ generally with other coordinates
reducing to zero, and use the line joining that
lift to $O$. It has residual pair the lift and
the reflection of the lift, reducing to $U,V$.
Choose both lifts outside the exceptional
second-form locus by birationality.

For any $R\in\bar E$ choose $Z$ good for $U$
with $\tau_R(Z)$ good for $V$ and with ordinary
chord. A single sufficiently large residue field
works for **every** $R$ in that field. Indeed
the failures are proper closed conditions of
bounded degree on the threefold, after clearing
the bounded reflection denominators. They cost
$O(q^2)$ points against $q^3+O(q^{5/2})$ by
[Ghorpade–Lachaud, Theorem 11.1](https://arxiv.org/abs/0808.2169)
and the elementary degree bound. Thus no limit
of infinite field extensions is needed.
For every lift $\widetilde R$ on $D$ with that
smooth projection, take a lift $\widetilde Z$
reducing to $Z$ and reflect it in $\widetilde R$.
Both points are available in closure from the
two starting points, by the three tangent steps.
Their chord gives $\widetilde R$.

Use the [conjugate tangent construction](smooth-secants.md#conjugate-tangent-sections)
with **three** successive tangent operations
on each of the two residual points of a line
through $O$, followed by the last chord. Each
free parameter on the two branches is a linear
polynomial in the respective residual root with
two independent coefficients. At the locally
split pair this allows independent prescriptions
by interpolation. Taking limits on ordinary
chords gives precisely the preceding inclusion
in the image closure. This is a single rational
map over the upper number field. It is dominant,
since its local image closure contains open
neighborhoods of every point of $E$ over that
completion.

## Descending the neighborhoods

We record two details about openness. Suppose the
upper map has local image closure containing an open
set $\Omega$ in the upper completion.

* In descent through a quadratic extension the
  lower image closure contains **all** lower points
  of $\Omega$. Indeed at general such points use
  [coalescing conjugate intersections](tower-lines.md#coalescing-conjugate-intersections)
  inside $\Omega$. These general points are dense
  in its intersection with the lower point set by
  smoothness. The map is fixed independently of
  those choices.
* At an unramified cubic step suppose $\Omega$
  contains the entire lifted $E$. By
  [the elliptic trace and the second map](plane-trace.md#the-trace-and-the-missing-factor-of-two)
  the lower image closure contains the lower $E$.
  In fact it contains a neighborhood of that $E$.
  All nearby planes through $O$ still have good
  reduction, and all their upper points are still
  in $\Omega$, by compactness. Use the same map
  for all of them. The finitely many nonvanishing
  rank and chart tests in
  [the four-point construction](plane-trace.md#pulling-the-equation-back-to-four-coordinates)
  persist at a nearby test triple by smoothness,
  hence generically on each such plane section.
  The second-form genericity used in the second
  map holds on a dense open of planes through $O$,
  and taking limits recovers the remaining nearby
  sections. Their union contains a neighborhood
  of each point $P'\ne O$ on $E$. In a basis of
  the plane beginning $O,P'$ simply vary $P'$.
  Finally take the chord of two independent copies
  of the map. Every point of $E$, including $O$,
  is the third intersection of two other distinct
  points of $E$ different from $O$, by choosing
  a general line through the desired point via
  a general second point on the elliptic curve.
  Reflection in one of these points is a local
  isomorphism on the ordinary chord, giving the
  neighborhoods as claimed.

These two facts give a dominant rational map
over $F$ with local image closure containing
neighborhoods of $O,P$ even if the initial plane
is defined only over a quadratic tower. Indeed
first carry out the whole construction over the
matching number field extension for that tower,
then descend once more by the first fact.

For distinct $O,P$ with ordinary chord, take
successive centers $P,O$. The first sends $O$
to $O*P$ and the second sends this to $P$.
For any nearby general target the same argument
works with that target in place of $P$.
At all other specified places use two equal
general parameter sets so the reflections cancel,
as in [the two-center argument](good-secants.md#replacing-one-component).
By weak approximation of the parameters this
proves the replacement, including the limit
at nonordinary chords. For $O=P$ do nothing.
Finally when $O$ is only a component of a tuple
in the closure, first approximate by rational
seeds, varying the plane through the new seed
and the same $P$. For $O\ne P$ this again uses
a basis beginning $O,P$, and preserves smooth
reduction by openness. This proves the theorem.

## Integral consequence

In [the integral criterion](tower-lines.md#an-integral-criterion)
for arbitrary lower terms one can now also use,
at each specified finite prime, any direction
joined to the starting one by the chains in the
theorem. The conditions on the real component,
lattice coset and transverse local solutions
are unchanged. Indeed every chain gives exactly
the replacements in the rational closure needed
before applying the moving tangent argument.
This still requires a starting rational direction.

The supporting calculations are
[the residue lines and ranks](residue_lines.py),
[the valuation and reduction tests](visible_plane.py)
and [the coplanar trace calculation](plane_trace.py).
