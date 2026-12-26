# A visible direction beyond an ordinary binary chord

## Theorem

Let $D:C=0$ be smooth projective cubic in $n\ge7$
variables over a number field $F$. At a finite
completion $k$ let $O,P,R$ be the three distinct
points of an ordinary chord. In the closure of
$D(F)$ in any finite product of completions the
component $O$ at this place may be replaced by $P$
or $R$, preserving all other places, under the
following local hypothesis.

Over a tower of quadratic extensions there is
a plane containing the chord on which, in
suitable coordinates and up to a scalar, the
equation has form
$$
             G=XY(X+Y)+a XYt+(bX+cY)t^2+d t^3,              \tag{1}
$$
the chord being $t=0$. All coefficients must be
integral and the reduction must be **geometrically
integral or a line times a smooth conic**.

In particular if $a=0$ and at least one of $b,c,d$
is a unit, this suffices. Indeed three geometric
linear factors would restrict to distinct linear
factors of the binary part. The factors lifting
$X,Y$ could have no $t$ term by the vanishing of
the $Y^2t,X^2t$ coefficients. The third factor
would then have none either. More generally
(1) with a nonzero reduction coefficient among
$b,c,d$ always suffices, by the same argument.

We use [trace on one component](component-trace.md#the-setup).
We may assume the seed rational by approximating
the initial tuple and varying the plane through
the new seed and the fixed target. The third
intersection varies continuously. We may also
assume that the plane cubic in characteristic
zero is smooth. A general plane through an
ordinary chord is smooth on the chord by simplicity
and elsewhere by Bertini. Small variations preserve
the reduction, and we may remove any new square
times $t$ terms by shifting $X,Y$ by small multiples
of $t$. Work first over the number field realizing
the specified quadratic tower, with its prescribed
completion. As usual we descend the resulting
neighborhoods by [quadratic coalescence](good-planes.md#descending-the-neighborhoods).

## Enlarging the reduction

If the three derivatives in (1) are independent
on reduction use [the two extra directions](visible-plane.md#adding-two-directions)
over an unramified tower of cubic steps followed
by quadratic steps. The proof of vertex freeness
there uses precisely this independence. Smoothness
of the plane reduction in that theorem supplied
independence and gave the subsequent assertions
on the singular locus. Here we give separate
arguments about that locus.

The binary derivatives are independent. Dependence
of all three therefore forces the $t$ derivative
to vanish by restriction to $t=0$ and comparison
of the two squares. Only two cases remain.

* At two the form reduces to
  $XY(X+Y)+(bX+cY)t^2$ with $(b,c)\ne(0,0)$.
  The geometric singularity is unique, at
  $(\sqrt c,\sqrt b,1)$. Its tangent cone there
  is a double line since the quadratic terms are
  two squares. In the integral case this is a
  cusp. In the reducible case the conic is tangent
  to the line. In either case each component with
  the singular point removed is geometrically an
  affine line, by projection from the cusp or the
  conic parametrization. Apply case 2 of
  [component descent](component-trace.md#the-setup).
* At three the reduction is $XY(X+Y)+dt^3$,
  $d\ne0$. Here we still get a five-variable
  restriction with no geometric vertex as follows.

Use the field, heights and complements in
[the enlargement proof](visible-plane.md#measuring-one-direction).
Keep a space $W$ of independent reduced derivatives
and an extra direction $t$ giving just a nonzero
pure cube on reduction. Initially $W$ is the
binary space. Project the extra vector into the
chosen complement of $W$ by subtracting a small
vector in $W$, possible since its mixed coefficient
linear in $t$ disappears on reduction.
While $\dim W\le3$ the complement has dimension
at least four. If an infinite height occurs we
already have a line on $D$ over the upper field,
by joining this direction to a point of the
binary chord. This suffices by
[quadratic descent for lines](tower-lines.md#replacement-theorem)
at the unramified stage and component descent.

Otherwise choose a vector $u$ normalized to
height zero for which either $A_u$ or $B_u$ of
the cited proof survives. If impossible, the
height of every vector would be one third of
the valuation of its pure cubic, since the
linear and half-quadratic valuations always lie
in the dyadic value group. The
[dimension bound of three](visible-plane.md#at-least-one-direction)
excludes this. This $u$ is independent of $t$
modulo $W$ by their different leading terms.
If needed shrink $u$ just enough to ensure
integrality of all coefficients mixed with $t$,
using that these have $u$ degrees one and two.
If any mixed term survives, the enlarged reduction
has independent derivatives. To verify this,
a dependence first restricts on $W$ to a relation
between its partials and a complementary quadratic,
so the $W$ coefficients vanish. A term $tuL(W)$
with $L\ne0$ then forces both remaining coefficients
to vanish by the $tL,uL$ comparisons. Without
such a term, a nonzero mixed binary part
$ct^2u+etu^2$ has two independent derivatives
in characteristic three. If no mixed term survives,
no shrinking was needed, and $W$ with $u$ has
independent derivatives by construction, with
$t$ still an extra pure cube. Repeat in this case
until dimension five counting $t$. An independent
four-space with the extra pure cube is vertex
free. If we reached four independent derivatives
instead, add one direction by
[the one-direction argument](visible-plane.md#at-least-one-direction),
which only needs a complement of dimension three.
This completes the enlargement at three. Throughout,
the plane spanned by the original binary space
and extra vector is retained in the integral
lattice with the same reduction, since only
small integral shears were made.

## The threefold

Denote the reduced five-variable restriction by
$Y:F_0=0$. Scale the remaining vectors down so
the full reduction is a cone over $Y$. As in
[the residue line argument](residue-lines.md#lemma)
use the union of residue extensions of degrees
$2^i3^j$, with all data eventually at one finite
stage. We must reach lifts of **all smooth points
of the plane reduction**, in ambient neighborhoods.

Suppose first that $Y$ is geometrically integral.
For singular dimension at most one there is a line
with varying tangent by the cited lemma. For
singular dimension two a geometric singular surface
must be a plane. Indeed any two of its points
are joined by a line in $Y$. If nonplanar, the
join from a general one of its points with the
surface has dimension three and equals $Y$, giving
a vertex. To see the dimension assertion, otherwise
the surface itself would contain the join from
each of its general points and would be linear.
There is just one such plane since two would span
a three-space or more by taking their join.
Thus it is defined over the residue field.
In coordinates with plane $x=y=0$ the equation
is a binary cubic plus
$x^2 l_1+xy l_2+y^2 l_3$ with the $l_i$ linear
in three further variables. Vertex freeness
forces the three linear forms to be independent.
Absorb the binary cubic by shifting them. Setting
the shifted forms to zero gives a line avoiding
all singularities.

In the integral case apply
[the two types of lines](good-planes.md#the-two-types-of-lines)
and [the single map on the residue disks](good-planes.md#one-map-for-all-the-residue-disks).
The only polar tests for a projected smooth point
$Z$ of the plane are that $d(F_0)_Z$ is nonzero
and $d(F_0)_V(Z)$ is not identically zero in $V$.
Both follow on the plane itself by independence
of its partials or, in the extra case at three,
since its sole missing derivative is in a direction
whose point is off the plane cubic. This proves the
required coverage for an integral $Y$.

## A hyperplane times a quadric

If $Y$ is reducible its factors are defined over
the residue field by the binary restriction.
Three linear factors leave a vertex. Hence
$F_0=H Q$ with $H$ linear and $Q$ a geometric
integral quadric. Write $\mathcal H,\mathcal Q$
for the two components. The geometric vector
space of vertices of the quadric has dimension
at most one since it must meet $\ker H$ only
in zero. Thus $\mathcal Q$ is smooth or a cone
over a smooth quadric surface. Its polar form
$B$ has rank four, except that it can have rank
five in odd characteristic. In the rank-four
case the radical may be anisotropic in characteristic
two.

We first give three tangent steps starting at a
general smooth lift of $U\in\mathcal Q\setminus
\mathcal H$ and reaching any general residue disk
on **either** component. One can use any fixed
such projected $U$ by the following choice.
Choose $S$ general in $\mathcal Q\cap\mathcal H$
with $B(U,S)\ne0$ and $B(S,-)$ not proportional
to $H$. The intersection spans $\mathcal H$
since the restricted polar has rank at least two,
so it cannot be a repeated hyperplane. Moreover
$B(U,-)$ cannot be proportional to $H$ by evaluation
at $U$. The condition of proportionality for $S$
cuts a projective space of dimension at most one.
If the section splits into two planes either one
works unless contained in $B(U,-)=0$, and they
are available after quadratic residue extensions.

Choose a line $\ell$ on $\mathcal Q$ through
$S$, transverse to $\mathcal H$ and avoiding
the vertex. Indeed the quotient quadratic on
$S^\perp/S$ has dimension three with polar rank
at least two. Its zeros span the quotient,
and $H$ is nonzero on that quotient by choice
of $S$. Avoid also the projected vertex when
present. This only requires a split conic or
two lines over the indicated residue field.
On $\ell$ the normal is $H$ times the varying
linear pencil $B(V,-)$, since $\ell$ avoids
the vertex and hence also the polar radical.
Its only zero is $S$.

Put $A=\ell\cap U^\perp$, a smooth point
of $Y$ as $S$ is excluded. For a general target
$Z$ on either component the equation
$H(V)B(V,Z)=0$ on $\ell$ has a simple root
other than $S,A$. Indeed $B(S,-),B(A,-)$
are nonzero on the span of either component
by the choices above and $H(A)\ne0$.
The tangent hyperplane at $Z$ does not contain
$\ell$, immediate on the linear component and
by $B(S,Z)\ne0$ on the quadratic one. All
derivative tests for [the three Hensel lifts](good-planes.md#the-two-types-of-lines)
are therefore unchanged. This gives the asserted
three tangent steps. Choose the starting lift
general in its disk to have nonzero second form
in characteristic zero.

If the seed reduces to $\mathcal Q$ use the
[map through the seed](twisted-moves.md#the-first-open-set)
to supply such a starting lift near the seed.
If it reduces to $\mathcal H$, take a general
line through the seed having two further distinct
residual points on $\mathcal Q$. One can do this
over the residue field by starting with a general
point of $\mathcal Q$ and reflecting it in the
seed. Indeed for any smooth point $Z$ of the
plane on $\mathcal H$, $Q(Z)\ne0$ and
$B(Z,-)\ne0$. The latter follows from independence
of the plane partials since the derivative of
$H Q$ in direction $Z$ is $H B(Z,-)$.
The reflection is the linear involution
$V\mapsto V-B(V,Z)Z/Q(Z)$. Lift as in the
[split residual pair construction](good-planes.md#one-map-for-all-the-residue-disks)
with three independent tangent steps on each
branch. The two starts may use different lines
$\ell$, since those lines enter only the tests
of the image.

In both cases use a last chord of two independently
available outputs. For a target on $\mathcal H$
use the two general points of $\mathcal Q$ just
described. For a target on $\mathcal Q$ outside
$\mathcal H$ projection from that point is a
birational map between $\mathcal Q$ and $\mathcal H$,
by the ordinary chord, since $B(Z,-)$ does not
vanish identically on $\mathcal H$. This gives
one general point on either component. These
choices work uniformly in all the required
smooth projected targets by the bounded-degree
point count in the same split pair argument.
For any actual target lift choose a lift of
the first point, and use reflection in the
target for the second. This proves coverage of
all the claimed neighborhoods with one map.

## Conclusion

Descend through the upper quadratic steps as in
[the neighborhood argument](good-planes.md#descending-the-neighborhoods).
The open sets include all lifts of smooth plane
residues and hence all required $J$ points at
the highest unramified stage. In the case of a
lifted line we already have a dense map at this
stage. Apply [component descent](component-trace.md#the-setup)
and descend any initial quadratic tower. Use
[the two centers](good-planes.md#descending-the-neighborhoods)
to finish the proof.

The checks for [the small characteristics and
components](component_trace.py) supplement those for
[the two extra directions](visible_plane.py) and
[the threefold lines](residue_lines.py).
