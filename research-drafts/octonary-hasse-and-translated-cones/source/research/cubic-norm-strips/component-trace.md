# Descent when two of the three points share a component

## The setup

Let $D$ be a smooth cubic over a number field $F$
in $n\ge7$ variables. Let $K$ be a finite completion
and $O\in D(F)$. On a local plane through $O$ let
$E$ be the smooth plane cubic cut out by $D$.
Choose local coordinates and scaling giving an
integral plane equation whose special fiber $E_s$
is reduced. We will use the cases

* a geometrically integral cubic,
* a line and a smooth conic, both defined over the
  residue field.

Require $O$ to reduce to a smooth point. Let
$P,R$ be two other $K$-points on the section
making an ordinary chord with $O$ and reducing to
smooth points. The hypothesis we use is that
**two of the three reductions lie on the same
geometric component**, automatic in both cases.

Use additive notation on $E$ with origin $O$ and
write $b$ for the plane class minus $3O$, so
$P+R=b$. Write $J(K)$ for the set of points
reducing to the smooth part of the component of
$O$. There are two sufficient conditions for
a single dominant rational map from affine space
over $F$ to have local image closure containing
neighborhoods in $D(K)$ of $O,P,R$.

1. At the top of a tower of unramified cubic steps
   there is such a map over the matching number field
   with local image closure containing a neighborhood
   of **all points of $J$** at that stage. If there
   are zero cubic steps, require instead neighborhoods
   of $O,P,R$ themselves.
2. Multiplication by three is surjective on $J(K)$
   and remains so for nearby sections through $O$
   with the same reduction.

This will be applied to
[plane reductions along a binary chord](binary-plane.md#theorem).
Keep the plane generic fiber smooth throughout.
The plane and the two other points need not be
defined over the number field.

## The group used in the trace

Here are details accounting for singular reduction.
In the smooth locus of the given integral plane model
take the open obtained by keeping only the component
of $O$ in the special fiber, with the singular points
removed. This is a smooth group scheme over the
valuation ring with generic fiber $E$. Its points
over the ring are precisely the indicated subgroup.

For a direct construction, for two sections $U,V$
of this open use the line bundle of $U+V-O$ and
take its unique effective representative. This
construction works in families, including the two
universal sections on the product of the opens.
On each geometric fiber the bundle has degree one,
concentrated on the chosen component. Its inverse
has no section since it has negative degree there
and degree zero on the other component if present,
with agreement required at the intersection.
The dualizing sheaf is trivial by plane adjunction.
Duality and Riemann–Roch therefore give zero first
cohomology and one section up to scalar. For an
integral fiber the length-one zero divisor of a
nonzero section has to lie in the smooth locus,
since a principal maximal ideal at a curve point
implies regularity. For the reducible fiber the
section on the other component must be nonzero.
Otherwise a degree-one section on the first would
vanish on the length-two intersection. Thus its
one zero is smooth and on the first component.
By cohomology and base change the pushforward
is a line bundle and evaluation gives the relative
divisor, finite flat of degree one, hence a section.
The same construction for $2O-U$ gives inversion.
The group identities follow by uniqueness or
agreement on the dense generic fiber. Two smooth
sections with reductions on the same component
have difference in $J$ by the same argument for
the divisor of their difference plus $O$.

For an unramified cubic step $L/K$ the trace
$J(L)\to J(K)$ is onto. On the smooth connected
one-dimensional residue group the morphism
$1+\phi+\phi^2$, with $\phi$ the Frobenius,
is surjective geometrically. Its differential
is the identity, and the image is an open subgroup.
A preimage of a rational point is killed by
$\phi^3-1$ as before. On the formal kernel use
the finite-field trace successively as in
[the good reduction proof](plane-trace.md#the-trace-and-the-missing-factor-of-two).
This works also at three.

We will also use that for residue characteristic
two and the smooth part of the chosen component
isomorphic geometrically to an affine line,
multiplication by three is surjective on $J(K)$.
Indeed a group law on the affine line with origin
zero has translations affine linear. Their slopes
are invertible regular functions of the translating
point, hence one by constancy. Thus the residue
law is additive and multiplication by three is the
identity. On the formal kernel it is invertible
by the unit derivative. This only uses the fixed
special fiber.

## What a single map can supply

The conjugate tangent construction from
[the two-multiplier argument](plane-trace.md#the-trace-and-the-missing-factor-of-two)
starts with a line through $O$ with residual pair
$U,V=b-U$. For general such pairs on $E$ one
may independently return either the same point by
triple contact or the plane tangent third point.
The choices are independent parameters over the
locally split quadratic algebra. The last chord
has three possible kinds of values
$$
                  0,\qquad b,\qquad 2b-3U.
$$
For the middle choice take both plane tangents.
All are in the local image closure of the **same**
map. Taking a chord of independent copies with
at least one moving input therefore gives the
whole subgroup
$$
                         W=3E(K)+\mathbb Z b.                  \tag{1}
$$
Indeed one gets each of the cosets of $3E(K)$
represented by $0,b,2b$. Limits suffice wherever
one of the ordinary chords degenerates, by varying
the moving parameter and using the continuous
group law on $E$. The triple-contact step is
justified at a general point of a general section
through $O$ as in the cited proof. For any special
section, use nearby general sections with the
same reduction and take limits. Points vary by
smoothness. The formulas use all parameters so the
maps are independent of this perturbation.

In case 1, at one unramified cubic descent apply
[the coplanar four-point map](plane-trace.md#pulling-the-equation-back-to-four-coordinates)
to the upper outputs with $O$ fixed. Its local
image closure contains $3b-2J(K)$. The upper
inputs restricted to $J(L)$ still constitute an
open in $E(L)$, so general triples in the restriction
of scalars suffice, including for all rank conditions.
The chord with (1) gives
$$
                      W+J(K),
$$
since $2J(K)+3J(K)=J(K)$. In case 2 the group
(1) itself already includes $J(K)$. All maps
using a final chord with a dominant independent
input remain dominant by the reflection involution.

In the quotient by $W+J(K)$ each element has
exponent dividing three, and the classes of $P,R$
are opposites. If either shares a component with
$O$ both classes vanish. If they share one with
each other, the classes are equal as well as
opposite and again vanish. This proves the assertion
on points of the section.

## Neighborhoods and iteration

The conclusion holds for all nearby sections
through $O$ in the fixed coordinates, with the same
reduction. In case 1 the upper hypothesis persists
by compactness of the inverse image of the selected
set of residue points in the proper plane equation.
The rank chart used in the coplanar calculation
continues to work at a general triple by openness
and the local implicit function theorem. As in
[the good plane argument](good-planes.md#descending-the-neighborhoods)
the maps can thus be fixed over the number fields.

This gives ambient neighborhoods of all points in
$J(K)$ except possibly $O$, by varying a plane
basis beginning with the seed and a second point.
It also gives neighborhoods of the other two chord
points. Indeed for a nearby target vary the plane
through the target and $O$. The third intersection
still reduces to the same smooth point. The argument
also supplies neighborhoods of general points in
$b+J(K)$, from (1) and the same group calculation
on nearby planes. A point in that coset can be
written $b+Z$ with $Z\in J(K)$ and deformed with
the plane by deforming $Z$. To see the full open
assertion, for a nearby point on a nearby plane
subtract the varying $b$ by the continuous group
law on the smooth generic fibers. The result still
lies in the prescribed open reduction set.

Finally use the chord of two independent copies.
For each desired point $T$ of $J(K)$ or either
other chord point take a general $Z\in J(K)$ and
$b-T-Z$. Both are in $W+J(K)$, and their chord
is $T$. The same nearby-plane argument gives
neighborhoods for $b-T-Z$, since translating
by a varying $b$ and the varying chord point
leaves an open condition in $J(K)$. More explicitly
for a deformed plane take the other two chord
points on a nearby line in it through $O$, with
the same smooth reductions, and use the continuous
subtractions just described. Avoid $O$ in the two
inputs and avoid coincidences and tangencies by
varying $Z$. Reflection in one input is a local
isomorphism there. This gives all the claimed
neighborhoods, including at $O$, and allows
iteration at every cubic step.

[The finite calculation](component_trace.py)
checks the coset identities in 22,140 configurations
and the exceptional residue computations used in
the plane argument.
