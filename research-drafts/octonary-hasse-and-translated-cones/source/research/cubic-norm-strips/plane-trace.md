# Descent along a local elliptic section

## Replacement theorem

Let $D$ be a smooth cubic hypersurface in
$\mathbb P^{n-1}$ over a number field $F$, $n\ge7$,
with $O\in D(F)$. At a finite place let $k=F_v$.
Let $E$ be a smooth **plane section over $k$** through
$O$ with good reduction as an elliptic curve. There is
no condition on the reduction of $D$ or on the residue
characteristic.

Suppose $D$ contains a line over a tower of quadratic
extensions of an unramified extension of $k$ of degree
a power of three. Then in the closure of rational points
in any finite product of completions, the component of
$O$ at $v$ can be replaced by **any point of $E(k)$**,
fixing the other components.

Here and below rational means over $F$. The
[quadratic tower theorem](tower-lines.md#replacement-theorem)
does this for all local targets if no cubic extension
is needed. The new statement allows arbitrary depth of
unramified cubic extensions. The same proof gives
replacement whenever at some unramified stage of
degree $3^a$ a rational map from affine space, over a
corresponding number field, has local image closure
containing a neighborhood in $D$ of every point of
the lifted section. A line is just one way to get
this starting property.

The main observation is that the
[four-point formula](cone-descent.md#the-projection-formula)
works for **coplanar inputs** on a smooth cubic.
This produces an elliptic trace in characteristic zero.
In particular it keeps every digit in the original
local field.

## Pulling the equation back to four coordinates

Use a single cubic step $L/K$ of local fields. Write
$E$ also for the section over $K$, with group origin
$O$, plane divisor $H$ and $b=H-3O$. For $A\in E(L)$
take $P_0=O$ and $P_1,P_2,P_3$ the three conjugates
of $A$. In an **abstract** four-space use the cubic
$$
                     C\left(\sum_{i=0}^3 z_i P_i\right) ,
$$
where $C$ defines $D$. With local choices of vector
representatives the four coordinate points are
independent on this cubic. When the $P_i$ span the
plane, this is the cone over $E$ with the kernel of
the linear map as vertex.

Solve the skew equations and the linear system for
the three linear forms as in
[the net construction](cone-descent.md#the-net-and-its-domain),
using Alexeev–Schreieder,
[The Cassels–Swinnerton-Dyer conjecture, §4, Lemmas 4.2, 4.5 and 4.6](https://arxiv.org/abs/2609.15930).
For a general triple with $O$ fixed and general skew
parameter, the ranks there hold and the output misses
the vertex. Mapping back by the displayed linear map
gives
$$
                        3b-2\operatorname{Tr}_{L/K} A          \tag{1}
$$
in the elliptic group, by the
[projection calculation](cone-descent.md#computing-the-projection).

These same formulas give a rational operation on
the ambient cubic. The required nonzero minors and
nonzero output are open conditions that already hold
on the coplanar test, and the cubic belongs to the net
ideal by the regular sequence argument whenever the
net cuts out the four tangent double points. One can
choose vector representatives by working in a fixed
affine chart near each point of a general input. For
the triple use a common linear normalization defined
over the ground field. The construction descends for
a conjugate triple by permutation of the three indices.

More explicitly, given a rational map at the upper
number field, expand its parameters in a field basis,
then take its three conjugates and the constant $O$.
Use the kernel of the skew system with independent
parameters. A rational basis in a rank chart suffices,
or one can project arbitrary vectors onto the kernel
using a complementary subspace. Such a subspace
over the lower number field can be chosen to work at
a general local coplanar test by density. The varying
kernel has rank two. The three quadratic generators
are treated by the same linear algebra. When upper
outputs only approximate the desired inputs, perturb
the skew solution continuously by the kernel chart.
If an auxiliary chart is defined on a dense open
only, the bad parameters can be avoided by limits.
Consequently, if the local upper image closure
contains $E(L)$, the lower image closure contains
the entire coset in (1) as $A$ varies. Indeed
$\operatorname{Res}_{L/K}E$ becomes $E^3$ geometrically,
and every open neighborhood of a local input is
Zariski dense by smoothness. There is no need to
realize the plane itself over a number field.

## The trace and the missing factor of two

For unramified $L/K$ of degree three and good
reduction the trace $E(L)\to E(K)$ is onto. On
reduction $1+\phi+\phi^2$ with $\phi$ the residue
Frobenius is a nonzero isogeny since multiplication
by $\phi-1$ gives $\phi^3-1$. Any preimage of a
rational residue point is killed by $\phi^3-1$.
Lift the residue preimage using smoothness. At every
step of the formal group filtration the induced map
is the ordinary finite field trace, since the group
law starts with addition and the uniformizer is
unchanged. This trace is onto by separability, also
in residue characteristic three. Successive
corrections converge by completeness.

Thus (1) gives the coset $3b+2E(K)$. A second
rational map gives $2b+3E(K)$. We may first take
$E$ general enough that its points generically have
nondegenerate second form on the ambient tangent
quotient. Indeed the good reduction property persists
for nearby elliptic curves, by choosing a good integral
Weierstrass equation and varying its coefficients
continuously near the given section. To see this
in the plane model, the spaces of functions with
poles at $O$ up to orders $2,3,6$ vary in vector
bundles by Riemann–Roch and base change, since the
positive degrees have vanishing first cohomology.
Choose local bases extending the functions of that
Weierstrass equation and use the single relation
among the seven monomials through order six. Both
smoothness and the condition of containing a point
where the second form is nonsingular are open on
the planes through $O$, the latter dense by the
finite separable Gauss map. Nearby points of the
original section are approximated on nearby sections
by smoothness. If using the neighborhood version
of the input hypothesis, all the lifted sections
sufficiently close to the original still lie in the
given open by compactness.

Use the [conjugate tangent map](smooth-secants.md#conjugate-tangent-sections).
A line through $O$ has two further intersections.
Take an arbitrary tangent third point from each,
then the third point between those two outputs.
At a locally split residual pair the choices are
independent by interpolation. Take the pair
$U,V=b-U$ on $E$ with $U$ general. At $U$ take
a triple contact tangent on $D$, returning $U$.
Indeed the nondegenerate second form on the
$n-2\ge5$ dimensional tangent quotient is isotropic
over $K$, and a null direction can be chosen with
nonzero cubic term, as in
[the coalescence argument](tower-lines.md#coalescing-conjugate-intersections).
At $V$ use the plane tangent giving $b-2V$.
The last chord gives $2b-3U$. Ordinary and nonflex
requirements exclude finitely many $U$, since
each bad equality on $E$ uses a nonzero multiplier.
Take limits for those exceptions. This second
map is dominant by the cited construction.

The chord of independent outputs of the two maps
now covers all of $E(K)$ in closure, since
$2E(K)+3E(K)=E(K)$. One may always avoid coincidence
and tangencies by varying a decomposition by
$6R,-6R$ with $R\in E(K)$, an infinite group.
This combined map is dominant since one input
is dominant and reflection in any smooth point on
$D$ is birational.

## Iteration

Realize the unramified local tower by successive
number field extensions of degree three, lifting
irreducible residue polynomials. At the top the
line hypothesis gives a map with dense local image
by [the quadratic tower construction](tower-lines.md#descent-of-the-map).
This works over any starting number field since
it uses rational operations and approximation.
In the neighborhood version use the given map.
Apply the last construction once per cubic step,
always with the same plane and origin, to get a
single dominant map whose bottom local image
closure contains $E(k)$. When the tower has
length zero and the given map needs dominance,
use a chord with an independent copy of the
second map above. The full elliptic image of the
first map suffices.

For $P\in E(k)$ insert a general intermediate
point $S\in E(k)$ and use centers $O*S,P*S$.
These two reflections send $O$ to $P$. At the
other specified places take identical general
parameters for the two centers so the reflections
cancel. Weak approximation of the parameters
proves the theorem by [the two-center argument](good-secants.md#replacing-one-component).
The same applies to a starting tuple in the
rational closure with component $O'$ on a smooth
good plane section, provided the initial hypothesis
is retained for nearby rational seeds. Approximate
the tuple first, vary the section through the nearby
seed and take limits.

[The characteristic-zero check](plane_trace.py)
uses the cyclic cubic field $r^3-3r-1=0$ and six
curves. The three conjugate points have $x=r$,
$y=r^2+s r-(s^2+3)/2$. The fourth intersection with
that parabola gives the negative trace, providing
an independent rational check on the projected
four-coordinate output. See also
[the finite residue tests](cone_descent.py).
