# A first rational point on a singular octonary cubic

## Theorem 2

Let $F$ be a number field without a primitive cube root of
unity, in particular $F=\mathbf Q$ is allowed. Let $C$ be
a cubic form in $n\ge8$ variables over $F$. Then $C$ has
a nonzero $F$-zero if and only if it has a nonzero zero over
every finite completion. No smoothness or nondegeneracy
hypothesis is required.

For zero translation radical and maximum rational zero-space
dimension $k(C)\le1$, the smooth rational points are then dense
at every finite list of smooth finite local points. Rational
means over $F$ throughout the geometric proof.

Over $\mathbf Q$, every translated cone with at least eight
active variables is decidable on every full rational
lattice coset. For one affine cubic over the rationals the
unrestricted decision problem is Turing equivalent to that in
six variables.

The arithmetic inputs for the first assertion are those of
[the smooth eight-variable theorem](../../../research/cubic-norm-strips/smooth-eight.md#proof-in-eight-variables),
including [OpenAI, *Finiteness of Tate–Shafarevich groups of abelian varieties over number fields*, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf)
in the two-binary theorem. The
[finite-place proof](finite-singular.md#theorem-1) does not
require an initial point of bounded degree on any singular
component.

Three changes allow the singular locus to have arbitrary span,
including a singular surface.

* In a weight-zero degeneration a rank-three singular surface
  already consumes at least four units of length per point of a
  general section. The second derivatives already force the
  surface to span at least a five-space projectively. Together
  these give an effective cycle of degree exactly four.
* On a plane containing a general line of the cubic, **each**
  linear syzygy of the polar quadrics on the line must extend
  to the plane. When there are just three plane quadrics,
  the whole base scheme of this net has length three.
* At a prime of bad reduction of the pencil it suffices to
  control its projection onto the **first** two-space. Even
  there a divisorial exception is harmless if the first binary
  cubic acquires a root over an extension of degree at most two.

All dimensions below are geometric. A $j$-space means vector
dimension $j$, and lines and planes in projective space have
their usual projective dimensions.

## Reduction and the singular flag

First take $n=8$. Assume for contradiction that $C$ has no
nonzero rational zero.
Write $X=(C=0)\subset\mathbf P(M)$, $\dim M=8$,
$T(x,x,x)=C(x)$ for the symmetric polarization,
$g(x)=T(x,x,-)$, $q_a=T(a,-,-)$ and $K_a=\ker q_a$.
The radical is zero. The form is geometrically integral,
since a rational linear factor or a product of three conjugate
linear forms would give a rational zero. Write $S$ for the
reduced geometric singular locus of $X$.
At every finite completion take a projective zero by hypothesis.
If singular, use it as the first axis to write
$C=xQ(y)+P(y)$. Here $Q$ is nonzero since the radical remains
zero after scalar extension. Taking any $y$ with $Q(y)\ne0$ and
solving for $x$ gives a smooth local point. Each real place is
automatic by odd degree, with smoothness supplied in the same
way. The converse implication in the theorem is immediate.

We use [the weight descent and dimension bounds](../eight/ranks.tex#L8)
and [the endpoint theorem](../radial/endpoint.tex#L9).
In any geometric basis, weights giving nonnegative weight to
each occurring monomial have nonnegative sum. In particular
no six-space is killed by $C$ (use $-1$ there and $2$ on the
remaining two coordinates). The projective singular dimension
is at most three, with equality excluded by the endpoint
theorem and local solubility. The [Gauss theorem](../pencils/gauss.tex#L4)
gives full generic Gauss rank six.

Here are the details of the ground field transfer for these
inputs, also covering the approximation assertion when $k(C)\le1$
and there is no rational singularity. If there were admissible
weights of negative sum, normalize the sum to $-1$ and minimize
the sum of squares over geometric bases. This exists since
there are finitely many possible monomial supports and the
weight conditions are closed. A weighted basis is used via
its increasing filtration by vectors of weight at most $t$.
Admissibility is intrinsic to this filtration, since it is
exactly vanishing of the polarization on all triples of filtered
spaces with index sum negative. Two minimizing filtrations
admit a common adapted basis, by taking successive complements
in the intersections of their steps modulo the two preceding
intersections. Averaging weights in that basis preserves
admissibility and the sum. Strict convexity forces identical
weights, so the filtration is unique. Galois invariance now
gives an adapted basis over $F$. A negative coordinate gives
a rational zero. Even for $k(C)=1$, there can be only one
negative weight and the other weights together are smaller
than its absolute value. The corresponding axis is then
singular, again impossible.

The [Gauss argument](../pencils/gauss.tex#L13) is geometric
once this weight test holds. In the
[descent of the determinant section](../radial/endpoint.tex#L136)
the geometric classification uses only the weight test and
characteristic zero. The descent uses the two rulings over
the ground field or their quadratic field of definition.
A split matrix algebra gives a zero space of dimension at
least four even after imposing trace, also for a unitary
involution. In a nonsplit degree-three algebra the nonzero
local invariant supplied by Brauer–Hasse–Noether is at a
finite place since it has order three. In the unitary case
that place lies over a split place since conjugation negates
the invariant. This gives division and local failure as in
the cited proof, over any number field.

Take any smooth irreducible stratum of $S$ of dimension $d$
and Hessian rank $r$, with affine tangent $J_a$ to its cone.
We have
$$
 J_a\subset K_a,\qquad T(J_a,K_a,K_a)=0,\qquad
                 2r-4-d\ge0,\qquad r\le7-d .
$$
These are the [singular flag equations](../pencils/gauss.tex#L26).
They follow by differentiating a local kernel frame and using
weights $-4,-1,0,2$ on $a$, the remaining $d$ tangent directions,
the rest of the kernel and a complement. The same argument
applies after passing to a smaller smooth stratum. In particular
rank two occurs only at isolated points of its stratum and
rank one is impossible. In rank three $C|_{K_a}\ne0$, since
otherwise the weights $-4,-1,2$ on $a$, the remaining four
kernel coordinates and the complement would give sum $-2$.
Also
$$
             \dim\bigcup_{a\in S}(\mathbf P K_a\cap X)\le5.          \tag{1}
$$
Indeed $d+7-r\le5$ except possibly for $d=2,r=3$, and the
nonzero restriction saves a dimension there.

## A zero-weight degeneration

Suppose a surface component has generic rank three. At a general
point choose the flag coordinates $x,t,z,w$ of respective
sizes $1,2,2,3$. Substitute the weights above as powers of a
parameter. At parameter zero the limit is
$$
           C_0=xQ(w)+R(t)\cdot w+D(z),                              \tag{2}
$$
where $Q$ is nonsingular and $D$ binary. Here the weights sum
to zero. Any admissible secondary weights of negative sum on
the displayed monomials in bases respecting the blocks would,
after a sufficiently small perturbation of the original weights,
contradict weight descent. In particular $D$ is squarefree.
A repeated root gives the weights $1,-2$ on a repeated linear
factor and the other coordinate. The zero polynomial is also
excluded.

In the chart $x=1$, the smooth singular surface at the chosen
point has parameters $t$, with $z,w$ of order at least two.
Its equation $C_w=0$ gives
$w=-(\nabla^2Q)^{-1}R(t)+O(t^3)$. Indeed the terms linear in
$w$ involving $z$ have order at least three after differentiation,
and $C_x=Q(w)$ exactly. Thus the image of $R$ lies on the dual
quadric. By [the binary quadratic calculation](../eight/ranks.tex#L65)
it is a full conic parametrization. In detail, a constant
direction on that conic permits $Q=w_1w_3-w_2^2$ with the
pairing using only $w_1$. Give the three $w$ weights $1,0,-1$
and both $t$ coordinates a small negative weight. This is
impossible, as is $R=0$. A nonconstant map to the conic
from three binary quadratics has degree one on the normalized
conic, by degree after removing the common factor.
The first two terms of (2) therefore form the determinant of
a general symmetric three-by-three matrix after a linear change
of the six variables. This is the bordered determinant with a
symmetric two-by-two block and border $t$.

Consider the **ambient gradient ideal** on a general projective
five-space. On (2) its length is $16$. Indeed the symmetric
determinant gradient cuts out the rank-one Veronese surface
by the two-by-two minors, and the other two equations are the
two partials of $D$. They form a complete intersection of
length four at the origin in the $z$-coordinates. The support
is the Veronese surface in $z=0$, of degree four. A general
five-space is transverse to that surface in four points.
Locally in a nonzero diagonal chart of the symmetric matrix,
the three independent minor equations solve for the trailing
symmetric block. Intersecting with the five-space then takes
out the two surface parameters, leaving exactly the two binary
partials in $z$.

On the original form a general five-space meets each surface
component transversely in its degree many points. At each point
on a component of generic rank three the same ambient gradient
ideal has length **at least four**. The linear terms on this
slice have rank three, since $J_a\subset K_a$ and the slice
is transverse. Solve three equations formally. On the two
remaining parameters the leading displacements lie in $K_a$.
The gradient equations indexed by $J_a$ have no terms through
degree two by $T(J_a,K_a,K_a)=0$ and $J_a\subset K_a$.
Only two other equations remain, both with zero linear part.
Even modulo the third power of the maximal ideal the length
is at least $1+2+(3-2)=4$.

The general length for $C$ is at most the special length $16$.
For clarity, use a fixed general five-space for the family of
gradient schemes, general both at zero and at parameter one.
The intersection is finite over an open neighborhood of zero
by properness and upper semicontinuity of fiber dimension.
Fiber length is upper semicontinuous there by finite generation.
Every nonzero parameter is a linear change of the original form
and the chosen slice is general at the generic parameter as well.
Equivalently take the slice over the function field of its
Grassmannian. It follows that all conjugates of the rank-three
component together have degree at most four.

On the other hand this component alone has degree at least four.
Its vector span contains the radial and two tangent directions
as well as the three second order coefficients of the local
graph. These are independent modulo the first three directions
since the $w$-projection of the quadratic part is a full conic
parametrization. Thus the surface spans projective dimension
at least five. Use the elementary degree bound of codimension
plus one in the span. For a surface it follows by taking two
general hyperplanes successively. The first section is integral
by Bertini. Each section spans its hyperplane since another
linear form vanishing on the same divisor would be proportional
on the preceding integral projective variety, by division
and constancy of global regular functions.

It follows that the component is defined over $F$ and has degree
four. A rational general linear section gives an effective
rational zero-cycle of degree four. Some orbit has size $1,2$
or $4$, giving a rational zero by
[descent through those degrees](../../../research/cubic-norm-strips/degree-five.md#theorem).
This contradicts the assumption.

Thus throughout the remaining proof every two-dimensional
singular stratum has rank **four or five** after deleting a
lower dimensional subset. We stratify so that all strata of
dimension two have one of these ranks.

We will need the other weight-zero case only once. At an
isolated rank-two point use the same flag with block sizes
$1,0,5,2$. The initial form is $xQ(w)+D(z)$ and the quinary
$D$ admits no admissible weights of negative sum, by the same
perturbation. Applying the singular flag inequalities to $D$
itself, its affine critical cone has dimension at most two.
Indeed for a positive dimensional component of affine dimension
$s$ and general Hessian rank $i$ one has
$s\le 5-i$ and $s\le2i-3$. In the quotient $K_a/\langle a\rangle$
the polynomial induced by $C$ is exactly this $D$.

## Planes containing a general line

Choose a component of the line variety sweeping $X$. At a general
smooth point $x$ the second form has rank six. The tangent section
is integral by [the tangent-section bound](finite-singular.md#the-starting-point-and-the-tangent-sections).
Thus the two direction equations in $\mathbf P^5$ cut a threefold.
The directions to the singular locus have dimension at most two.
Consequently one can take the sweeping component with general
line disjoint from $S$. Along any such line $L$, the polar quadrics
from complementary variables have no base points. They contain
a coprime pair, whose products by linear forms span the binary
cubics. Thus the line scheme is smooth there of dimension eight.

Put $N_L=\langle T(L,L,-)\rangle$, $D_L=N_L^\perp$.
For general $L$ we have $\dim N_L=3$. Otherwise it equals two.
In that case the coprime pair has no linear syzygy, and all
tangent motions are the maps $L\to D_L/L$. Differentiating the
constant rank condition with motions $l\mapsto\lambda(l)w$ for
$w\in D_L$ gives $\lambda(l)T(l,w,z)$ in the old pencil for
every $z\in D_L$ and all linear $\lambda$. If $T(l,w,z)$ is
nonzero, these multiples fill the pencil with a common root.
Thus $T(L,D_L,D_L)=0$, the differential of $L\mapsto N_L$
is zero, and $N_L$ is constant on the family by separability.
All its lines would lie in one proper fixed $D_L$, contradicting
sweeping. This is [the constancy argument of Pencils §13](../pencils/curve.tex#L62).

One useful consequence of rank three is that **every** smooth
point $u$ on such a line admits arbitrary infinitesimal tangent
displacement on $X$ from moving the marked line. Indeed prescribing
the displacement leaves a binary cubic error vanishing at $u$.
It is canceled by motions vanishing there, since their common
linear factor multiplies the full space of binary quadrics.

We prove that a general such $L$ lies on no plane of $X$.
Suppose otherwise and take a dominating incidence of flags
$L\subset A$, where $A$ is a vector three-space killed by $C$.
The planes vary in at least six dimensions since lines in a
plane cost two. In every use of a dominating incidence below
we work at a general smooth point of its reduction. The
projection onto the line family has surjective differential
by characteristic zero. We may mark further points or flags
over a dominating component before using this fact.

For a plane missing $S$, the
[base-point-free plane argument](../../../research/cubic-norm-strips/triple-planes.md#lines-and-planes)
applies. If its polar quadrics have dimension at least four,
their products by linear forms span all ternary cubics, giving
at most five parameters of planes. If the quadrics have
dimension three, they are a regular sequence and have no
linear syzygy. This latter case is also ruled out by the
syzygy argument below.

### A plane through a singularity

Mark a singular point $a$ of the plane. The condition
$q_a|_L=0$ differentiates to
$$
     T(\dot a,l,l)+2T(a,l,\dot l)=0\qquad(l\in L).                   \tag{3}
$$
The possible first terms have dimension at most two, since
$a$ belongs to a stratum of projective dimension at most two.
The motions $\dot L:L\to D_L/L$ are free. Put
$j=\operatorname{rank}(T(a,L,D_L))$, the rank of the pairing
on $L\times D_L$. If $j=2$ the second terms already fill
all three binary quadrics, impossible. Moreover
$$
                \dim N_A=3+j,\qquad N_A=\langle T(A,A,-)\rangle,
$$
since $A=L+\langle a\rangle$ and $a$ is singular.

If $j=1$, let $u\in\mathbf P L$ be the kernel direction.
The second terms from the free motions span the two quadrics'
worth of multiples of a linear form vanishing at $u$.
Consequently $a$ must vary in a surface, and (3) implies
$T(a,u,\dot u)=0$ for every motion of the marked line.
The preceding submersion at $u$ gives
$$
                        T(a,u,-)=\lambda g(u).
$$
If $\lambda\ne0$, the point $b=a-2\lambda u$ is a second
singularity on the plane. For a fixed pair $a,b$ the last
point $v$ of a basis of $A$ is chosen in
$\mathbf P(M/\langle a,b\rangle)$ of dimension five. Its
four equations are
$$
            T(a,b,v)=T(a,v,v)=T(b,v,v)=C(v)=0.
$$
Their differentials are independent because the four rows
span $N_A$, of dimension four, and annihilate $A$. These
are equations in a local choice of lifts of the quotient.
Thus there is at most one parameter for $v$ in addition to
at most four for the singular pair.

If $\lambda=0$, first choose $a$ and the direction of $u$
modulo $a$ in $K_a/\langle a\rangle$. There are at most
$2+(6-r)\le4$ parameters since a surface has $r\ge4$.
For the last vector $v$ the equations are now
$$
             T(u,u,v)=T(a,v,v)=T(u,v,v)=C(v)=0.
$$
The same rank-four argument gives at most one more parameter.
Again there are fewer than six parameters for the plane.
This proves $j=0$ in any remaining dominating family.

### Both linear syzygies have to extend

Now $\dim N_A=3$ and $D_A=N_A^\perp=D_L$.
In coordinates on $M/D_A$ write the three complementary
quadrics as $q_1,q_2,q_3$ on $A$. Their restrictions to $L$
are a basis of the binary quadrics. A motion of $A$ in $X$
projects modulo $D_A$ to a linear syzygy
$\sum \ell_i q_i=0$, and likewise for $L$. The two syzygies
of the binary basis **both lift** to syzygies on $A$.
Indeed any such binary syzygy is a tangent motion of the
smooth line scheme after lifting the three normal coordinates.
Lift this tangent motion to the flag incidence. Its plane
motion has the required restrictions modulo $D_A$, since
motions of the line inside the plane vanish there.
Restriction is also injective on the syzygies, by independence
of the three quadrics.

The net cuts out a scheme of length three in the plane.
To see this, the two rows of lifted syzygies are independent
over the fraction field, since they have rank two already
on a general point of $L$. Their cross product is the
triple of quadrics up to scalar. Indeed the quadrics are
coprime by their restriction to $L$, and the degrees agree.
The ideal of maximal minors has height two. It cannot have
height three by the determinantal height bound, or because
a regular sequence of three quadrics has no linear syzygy.
The Hilbert–Burch resolution has free terms
$\mathcal O(-3)^2\to\mathcal O(-2)^3$, giving length three.
The base scheme is exactly the restriction of the ambient
gradient ideal to $\mathbf P A$, since $C|_A=0$.
It is not contained in a line, as a quadratic vanishing
on a length-three subscheme of a line vanishes on the whole
line. A line in the base would meet $L$.

We detail how the scheme condition interacts with the
moving plane. Mark the supports and, if needed, their
directions on a dominating incidence. At each support $a$,
the values of the two lifted syzygies there are the projections
modulo $D_A$ of possible motions of $a$ in $S$. Indeed for
each of the two binary syzygies lift the line motion on
this marked incidence as above, using generic smoothness.
The moving point lies on its moving plane and its displacement
modulo $D_A$ is the plane motion evaluated there. In particular
if every allowed displacement of a support lies in $D_A$,
both rows vanish at that support. All three minors then vanish
to order at least two there. This forces the length-three
scheme to be the full first infinitesimal neighborhood of
that one point in the plane. In that case
$T(a,A,-)=0$ and $A\subset K_a$, contradicting (1) for
a sweeping family. This also disposes of the only
noncurvilinear length-three scheme supported at one point.

There are three other possibilities.

* **Three distinct supports.** They span the plane. Since
  the planes vary in at least six dimensions, the three
  points must vary independently on three surface components,
  allowing repeated components. The identity $T(a,b,c)=0$
  therefore holds on their product. Differentiating it in
  $a$, and using $T(a,J_a,-)=0$, shows that $J_a$ annihilates
  all of $N_A=\langle T(a,b,-),T(a,c,-),T(b,c,-)\rangle$.
  This gives the impossible vanishing of both rows at $a$.
* **A double support $a$ and a simple support $b$.** Write
  $A=\langle a,u,b\rangle$, with $u$ the direction of the
  double point. Thus $u\in K_a$ and $C(u)=0$. The direction
  modulo $a$ costs at most $6-r$ parameters, one fewer if
  $C|_{K_a}\ne0$. Together with $a$ this costs at most four.
  For $r=2$ use $d=0$ and the six-space bound, for $r=3$
  use $d\le1$, and for $r\ge4$ use $d\le2$.
  Equality in the total count of six forces $b$ to vary
  independently on a surface. Differentiating $T(b,u,u)=0$
  in $b$ shows that $J_b$ annihilates $g(u)$. It already
  annihilates $T(a,b,-),T(u,b,-)$. These three rows span
  $N_A$, again impossible.
* **One curvilinear triple support $a$.** Choose an arc in
  the plane $a+\epsilon u+\epsilon^2v$ in the base modulo
  $\epsilon^3$. It spans $A$, and
  $$
             u\in K_a,\qquad g(u)+2T(a,v,-)=0.                     \tag{4}
  $$
  Fix the direction of $u$ modulo $a$, choosing a normalized
  lift on a chart. The possible $v$ modulo $\langle a,u\rangle$
  satisfying (4) form an affine space of dimension $6-r$ if
  nonempty. Changing the normalized arc parameter or lift
  adjusts $v$ modulo this span and by the corresponding
  nonzero scalar. For $r\ge5$ the total cost is at most
  $2+1+1=4$. For $r=4$ it is at most $2+2+2=6$.
  For $r=3$ it is at most $1+2+3=6$ by the nonzero cubic
  condition on $u$. For $r=2$, (4) requires the direction
  of $u$ to be singular on the quinary $D$ of the weight-zero
  calculation, so the cost is at most $0+1+4=5$.
  In either equality case $v$ must range densely in its
  affine space for general fixed $a,u$. Hence $C(v+k)=0$
  for every $k\in K_a$, since $\langle a,u\rangle$ is
  already in the plane. Expanding gives
  $T(K_a,v,v)=T(K_a,K_a,v)=0$. Together with (4) these
  show that $g(u),T(u,v,-),g(v)$ annihilate $K_a$.
  They span $N_A$, forcing vanishing at $a$ as before.

This proves the required exclusion of planes. Consequently
[the four transverse directions](../../../research/cubic-norm-strips/triple-planes.md#the-four-transverse-directions)
exist at a general line in our component. To recall the input,
the equations for the extra direction of a plane restricting
to a cube are two conics in $\mathbf P(D_L/L)=\mathbf P^2$.
No common point gives a zero plane. At a nonzero cube, the
polar quadrics on $L$ fill the binary quadrics, whose products
give all seven normal directions to the pure cubes on the plane.
The incidence is smooth of dimension eight. Generic smoothness
of projection to the eight-dimensional line family and Bézout
give four transverse points, with nonzero cubic value at each.
Now the [scaling and graph calculation](../../../research/cubic-norm-strips/scaled-pencil.md#the-scaling)
and its [simple discriminant zero](../../../research/cubic-norm-strips/scaled-pencil.md#separating-the-two-discriminants)
supply the first two [geometric tests](../../../research/cubic-norm-strips/eight-section.md#sufficient-geometric-tests).
They use just these properties of the line.

## Projection of the bad reductions

Let $U$ run through $\operatorname{Gr}(2,M)$ of dimension twelve.
We will exclude a closed set of dimension at most ten. First
exclude the locus where $f=C|_U$ vanishes or is a pure cube
up to scalar. Triple contact at a smooth point costs two by
[the tangent quadric count](../../../research/cubic-norm-strips/polar-avoidance.md#triple-contact)
since the Gauss rank is full generically. Lines through a
singular point cost at most $2+6=8$ parameters.

We must handle the incidence
$$
   T(U,U,V)=T(U,V,V)=0,\qquad C|_V=0,\qquad f\text{ separable},       \tag{5}
$$
where $V$ is another two-space. The spaces are disjoint by
separability. We need the following precise conclusion in
characteristic zero and in all sufficiently large characteristics.

**Projection claim.** Outside a closed exceptional set of
$U$ of dimension at most ten, for every pair (5) over a
perfect field $k$, $f$ has a root over an extension of $k$
of degree at most two. In particular it has a $k$-root, since
an irreducible cubic cannot acquire a root over a quadratic
extension.

We give the argument geometrically and keep track of how each
root is obtained. In the dimension estimates it is the image
in $U$ that is bounded. All exceptional sets can be taken to be
closures of constructible images and their conjugates.

### When the second line misses the singular set

Put $A=U+V$. Its restriction is binary with radical $V$ and
$U$ costs four parameters once $A$ is fixed. If
$\mathbf P V\cap S=\varnothing$, the polar quadrics on $V$
are base-point-free, of dimension two or three. The
[normal space calculation](../../../research/cubic-norm-strips/polar-avoidance.md#a-four-space-and-its-radical)
gives at least ten independent variations on $\operatorname{Gr}(4,M)$
unless the dimension is two and the mixed terms all vanish
as in that calculation. Indeed three independent quadrics give
four pure cubics and six products of bidegree $(1,2)$.
Two coprime quadrics give eight independent variations and
a nonzero additional mixed term gives two more. In these cases
$A$ costs at most $16-10=6$ and we are done.

In the remaining case write $N=\langle T(V,V,-)\rangle$,
$D=N^\perp$ of dimension six, and
$$
        R=\{z\in D:T(V,z,D)=0\},\qquad h=\dim R-2.
$$
We have $V\subset A\subset R$ and $h\ge2$. The
[differential of the map to $N$](../../../research/cubic-norm-strips/polar-avoidance.md#rank-two-without-mixed-terms)
has rank at most $2(4-h)$, with no finiteness assertion about
its fibers. In fact motions of $V$ have values in $D$ by
coprimality of the two quadrics. The varying rows therefore
annihilate $R$, giving the stated bound on the image of each
stratum by separability. If $h\ge3$ there are at most two
parameters for $D$, and $U\subset D$ costs at most eight.
This disposes even of a large family over one $N$.

Suppose $h=2$. Then $A=R$, and for fixed $D$ we need only
bound the family of $V$ by two. Write $P=C|_D$. It is
nonzero and squarefree since its restriction to $U$ is
separable binary. The line $\mathbf P V$ is in
$\operatorname{Sing}(P)$, of dimension at most three in
$\mathbf P^5$. A variety of dimension at most two carries at
most two parameters of lines, by incidence with a general
smooth point of the swept locus. We handle each threefold
component $Y$ separately.

As in [Pencils §13](../pencils/curve.tex#L76), $Y$ lies in
a hyperplane of $\mathbf P D$. Indeed all its secants are on
$P=0$. The affine tangent four-spaces at two general points
therefore meet in dimension at least three, by differentiating
addition on their cones. Upon fixing two distinct general
members, every further general member is contained in their
sum or contains their intersection. Irreducibility selects
one alternative. A fixed sum bounds the span, and a fixed
intersection gives a projection with zero differential,
also bounding the span. Constant tangent space is immediate.

If $Y$ is nonlinear it spans a hyperplane $H$. Its secants
fill $H$, so $P=LQ$ for the equation $L$ of $H$.
Here $Q|_H$ is nonzero by squarefreeness and cuts out $Y$,
a quadric of rank at least three by irreducibility.
At $v\in V$ smooth on $Y$, the Hessian of $P$ is the
symmetrized product of $L,dQ_v$, which are independent.
Its kernel is contained in $H$. This would force $A\subset H$,
impossible. Hence the line lies in the singular set of that
quadric, of dimension at most one.

If $Y$ is linear, $P$ belongs to the square of the ideal
of $Y$, generated in degree one by two normal coordinates.
At $v\in V$ its Hessian is supported on these two coordinates.
If nonzero for any such $v$, the projection of $A$ to the
normal pair has dimension at most one. Then $P|_U$ vanishes
or has a repeated factor. If always zero, $R=D$ contrary
to $h=2$. This proves the fiber bound. With four parameters
for $D$, two for $V$ and four for $U$ we have ten as required.

### First count the planes null for a single polar

Suppose $[a]\in\mathbf P V\cap S$. Then $q_a|_U=0$. For
rank two, the planes null for $q_a$ are contained in one
of two hyperplanes, costing ten parameters, and $a$ costs
zero. For $r\ge3$ they cost at most nine parameters. Here
is the full count, with $j$ the dimension of the image of $U$
in $M/K_a$. Choosing the intersection with the kernel, the
isotropic image in the quotient, and its lifts gives
$$
  (2-j)(8-r-(2-j))+j(r-j)-j(j+1)/2+j(8-r-(2-j)).
                                                                    \tag{6}
$$
For $j=0,1,2$ the values are respectively $12-2r,12-r,9$,
subject to the dimension restrictions and $2j\le r$.
Thus every stratum of $a$ of dimension at most one is settled.

The incidence of $[a]\in S$ and $q_a|_U=0$ has dimension at
most eleven. Where the fiber over $U$ contains a curve, the
image has dimension at most ten. In particular we may assume
$\mathbf P V$ is not wholly singular. In the remaining cases
$a$ belongs to a surface, $r=4$ or $5$, and $j=2$.
Over the field of $U,V$ the common zeros on the second line
of the gradient quadratics have degree at most two, so $a$
can be chosen over a field extension of degree at most two.
We work over this field for the root constructions.

Write
$$
                M_0=K_a+U .
$$
The image of $U$ is maximal totally isotropic in the rank
four or five quotient. Consequently $A=U+V\subset M_0$,
since $q_a|_A=0$. In each of these two ranks it suffices to
treat a general null $U$ over general $a$, on each component
of the incidence of dimension eleven. Every proper exceptional
closed subset there costs at most ten.

### Rank five

Here $K_a=J_a$ has dimension three. Thus $C|_{K_a}=0$.
Choose $b\in V$ independent of $a$ and write $b=u+k$
with $u\in U,\ k\in K_a$. If $u\ne0$, (5) gives
$0=C(k)=C(b-u)=-f(u)$, supplying the root over our field.

We verify that for general $U$ the case $b\in K_a$ is
impossible. In fact
$$
 K_a/\langle a\rangle\longrightarrow\operatorname{Sym}^2 U^*,
                 \qquad c\longmapsto q_c|_U                         \tag{7}
$$
is injective. For representatives $c,d$ of a basis the two
quadrics $q_c,q_d$ are independent modulo $q_a$ by zero
translation radical. Their ratio is nonconstant on the
irreducible quadric $q_a=0$. If (7) failed generically,
this ratio would be constant on each general null line.
The scheme of null two-spaces with projection rank two is
irreducible here, by the isotropic Grassmannian in rank five
and the free lifts. The equation
$q_c(x)q_d(y)=q_d(x)q_c(y)$ would hold for every such pair
of points on a null line.

Two general points $x,y$ of the quadric are joined by two
such lines through a third point $z$ with $q_d(z)\ne0$.
Indeed their images span a hyperbolic plane, leaving a
nonsingular ternary orthogonal complement in the quotient.
Its null vectors, with free kernel coordinates, give the
possible $z$. In the incidence over pairs the smooth nonzero
null vectors of these complements form a geometrically
irreducible family, by the quadric bundle description.
They sweep the smooth quadric as $x,y$ vary, by isometries
and the kernel shears. Thus the nonvanishing condition holds
for general pairs and general $z$. This would make the ratio
constant, a contradiction. If $b\in K_a$, (5) gives exactly
the forbidden kernel vector of (7).

### Rank four and a quinary cubic

Here $M_0$ has dimension six. At fixed $a$ it ranges through
a one-parameter family in each ruling of the rank-four quadric.
For fixed $a,M_0$, $U$ is a general two-space in $M_0$.
The restriction $C|_{M_0}$ descends to a nonzero cubic $G$
on $M_0/\langle a\rangle$ of dimension five. Nonvanishing
uses the six-space bound. In this quotient the image of $U$
is general, and its extension by the other direction of $V$
is a three-space on which $G$ is separable binary.

We use the following elementary fact. For a geometrically
integral cubic $G$ in five variables with no vertex, a
general two-space cannot be extended in this way. Let $y$
be the vertex of the binary restriction, counted projectively.

* If $y$ is smooth on $G=0$, the three-space lies in the
  tangent hyperplane and the two directions modulo $y$ must
  be totally null for the second form on the three-dimensional
  tangent quotient. When this form is nonzero the choices
  are finite, since each is a linear factor. This gives
  at most $3+2=5$ parameters including the choice of a
  complementary two-space. On the zero second-form strata
  the Gauss map has zero differential so is constant on
  each irreducible stratum. The two-space then belongs
  to one of finitely many proper hyperplanes.
* A singular $y$ on a stratum of dimension at most one costs
  at most one parameter. Its Hessian is nonzero by absence
  of vertices. Nullity for this quadratic costs at least two
  of the six parameters of the two-space, by the same count
  as (6) in dimension five, including ranks one and two.
* A two-dimensional component of the singular set must be
  a plane. Otherwise the join of one general point with
  that surface has dimension three and fills the integral
  cubic by the two double roots on each line. This gives
  a vertex. If the joins generically have dimension two,
  the surface contains its general secants and is linear.
  For a singular plane, the cubic belongs to the square
  of its ideal. At any point of it a nonzero Hessian is
  supported on the two normal coordinates. Nullity thus
  excludes a general two-space, which projects onto both
  coordinates.

This proves the fact. A geometrically reducible $G$ with
a unique linear factor has that factor defined over the
field of $a,U$. Its restriction gives an $f$-root, since
$f$ is separable. If $G$ is a product of three linear forms
then it has a vertex over the geometric field. It remains
to show that a geometric vertex of $G$ cannot persist on
the eleven-dimensional incidence, except over an image of
dimension at most ten. This will also handle geometrically
integral cones $G$.

### Differentiating the ruling

At fixed general $a$, write $M_t$ for the moving $M_0$ in
one ruling. Assume there is a vertex as above generically.
Take a varying vector $b=b_t$ independent of $a$ with
$T(b,M_t,M_t)=0$, over the geometric field. We can choose it
rationally on a chart by linear algebra, and outside $K_a$
if possible. The motion
$$
          \dot M_t:M_t\longrightarrow M/M_t
$$
is onto with kernel $K_a$. Modulo $K_a$ this is simply the
motion of a ruling of the two-by-two determinant, which replaces
a fixed factor in a rank-one tensor by its independent derivative.

If $b\in K_a$ throughout, then $\dot b\in K_a$. Differentiate
$T(b,b,m)=0$ for moving $m\in M_t$. The term $T(b,\dot b,m)$
vanishes, so $g(b)$ kills the image of $\dot M_t$ as well
as $M_t$. Thus $b$ is singular and $T(a,b,-)=0$. The entire
line $ab$ is singular and every point on it has polar killing
$U\times U$. This is the positive-fiber exception after (6).

Otherwise $\dot b$ is nonzero modulo $M_t$. The rows
$g(b)$ and $\ell=T(a,b,-)\ne0$ kill $M_t$, and both kill
$\dot b$ by differentiating $C(b)=q_a(b,b)=0$. Since
$M_t$ has codimension two, the rows are proportional.
By replacing $b$ by $c=b+\lambda a$ for a suitable scalar
we get
$$
 g(c)=0,\qquad T(a,c,-)=\ell,\qquad T(c,M_t,M_t)=0.
$$
The rank at $c$ is at most four because its polar kills a
six-space. If it is smaller, the cases after (6) already
exclude the image. In rank four, for general $U\subset M_t$
the two maps
$$
        T(a,U,-),\quad T(c,U,-)
$$
each span the full two-dimensional annihilator of $M_t$.
Indeed each polar has a maximal null six-space $M_t$ and
its radical in that space has dimension four. Choose $c$
before $U$, so that both general-position conditions apply.

Now vary the whole incidence, including $a,t$ and the
two-space. Differentiating $T(U,a,a)=T(U,c,c)=0$ gives
$\dot a,\dot c\in M_t$ by the two spanning assertions.
Differentiating $T(U,a,c)=0$ therefore gives
$$
                           \ell(\dot U)=0 .
$$
This imposes two independent conditions on
$\operatorname{Hom}(U,M/U)$ since $\ell\ne0$ kills $U$.
Hence the image in the Grassmannian of $U$ has dimension at
most ten by separability. This calculation needs no choice
of a singular pair over the residue field. It bounds the
geometric image before reduction.

This completes the proof of the projection claim. For
precision about reduction, in each case exclude the closures
of the images just bounded and their conjugates. On what
remains, the rank-five root is obtained by linear projection
over the field of $a,U,V$, and the rank-four root by the
unique geometric linear factor of a cubic with an irreducible
quadratic factor. Uniqueness gives descent over the perfect
fields used here. All geometric alternatives can be expressed
by constructible incidences over a number field, including
factorization type, rank, choice of $a$, and whether all
gradients vanish on $V$. The inclusions in the inverse images
of the exceptional sets and the two remaining alternatives
persist at all sufficiently large primes by constructibility,
as in [the reduction argument](../../../research/cubic-norm-strips/polar-avoidance.md#reduction-at-primes).
The dimensions of the excluded closures persist as well.
In particular each remaining residue pair admits the indicated
construction from either choice of singular root on the second
line. No count of points of a special fiber of the pencil at a
small prime is required.

## Specialization and descent

We now have the two geometric tests and a version of the third
suited to the local step. Use the
[affine line specialization and Hilbert irreducibility](../../../research/cubic-norm-strips/eight-section.md#specializing-the-two-space)
over $F$, with the closed exceptional subset above.
At the finite set of old primes the given smooth local points
supply a simple local root on a nearby binary first form.
The geometric cover of degree $32$ given by the sixteen
complementary lines and the square root of the discriminant
product is irreducible by the first two tests. A general affine
line of parameters misses the exceptional set and retains
this geometric irreducibility. As in that proof, adjust its
base and direction by CRT so one of two parameters works at
every additional bad prime of the line. The affine line avoids
the exceptional set in every further reduction by a cleared
unit ideal identity. Integral Hilbert specialization in the
resulting progression retains transitivity over
$F(\zeta_3)$.

Choose a complementary line $V$ by
[the degree $2,4,5$ construction](../../../research/cubic-norm-strips/pencil-lines.md#degrees-of-the-field-steps).
Its field of definition $L$ has degree sixteen, omits
$\zeta_3$, and the product of the two discriminants is
nonsquare over $L(\zeta_3)$, as in
[the first-point calculation](../../../research/cubic-norm-strips/eight-section.md#a-first-point).
We check all local conditions for the equation
$$
                         C|_U+C|_V=0 .
$$
Use saturated local bases. At an old prime the first root
persists. At a new prime the first reduction is neither zero nor
a scalar cube. With a simple and a double root the simple root
lifts. With separable first form and zero second form in
reduction we are in (5) over the residue field, so the
projection claim supplies a simple root of the first form.
With separable first form and nonzero second form use a unit
value of the second. Its negative is represented by the first,
by the smooth plane cubic over the residue field at that unit
level, the Hasse bound and Hensel lifting. The old primes include
residue characteristics at most eleven. Archimedean solubility
is automatic.

The [two-binary theorem over number fields](../../../research/cubic-norm-strips/number-field-pair.md#theorem)
applies over $L$ since the discriminant calculation gives its
two distinct characters modulo the cyclotomic character.
It supplies a point over $L$. The field $L$ is contained in the
indicated tower, so [degree-five descent and the steps of degrees two and four](../../../research/cubic-norm-strips/degree-five.md#theorem)
give a point over $F$. This is the desired contradiction.

## Finite approximation and more variables

In eight variables with $k(C)\le1$ and zero radical, a rational
singularity gives finite weak approximation by projection as
in the [finite-place consequence](finite-singular.md#consequence-for-octonary-cosets).
Indeed $k(C)\le1$ implies geometric integrality by the factor
argument at the start, so the projection chart is dense at all
smooth local points. Otherwise the weight and determinant
arguments above give projective singular dimension at most two
and full Gauss rank over $F$, under local solubility. Apply
[Theorem 1](finite-singular.md#theorem-1) using the point just
obtained.

Now let $n>8$. For existence assume toward contradiction that
there is no rational point, so the radical vanishes and
$k(C)=0$. For approximation with $k(C)\le1$ and
zero radical we again dispose of a rational singularity by
projection. In both remaining cases the weight test holds, so
the singular flag gives
$$
 \dim S\le\lfloor(2n-3)/3\rfloor-1\le n-5.
$$
Indeed the affine dimension of any stratum is at most both
$n-r$ and $2r-3$. We have smooth local points everywhere by
the projection calculation.

Use the [selection of an eight-space](../../../research/cubic-norm-strips/smooth-eight.md#a-more-general-section-statement)
with two changed dimension counts. Put $g=8(n-8)$ for the
dimension of the Grassmannian. In the incidence of an eight-space
$W$ and a marked projective singularity of $C|_W$, a point of
$S$ costs at most $n-5$ and $W$ containing it costs
$7(n-8)$, giving at most $g+3$. For a smooth point of $X$
one needs $W$ tangent there, giving at most
$n-2+7(n-9)=g-1$. The zero and geometrically reducible
restrictions, including all repeated factors, have singular
dimension at least five, so the closed set of such $W$ still
has codimension at least two.

Also a general $W$ has **zero translation radical** on its
restriction. A vertex $a$ is a singularity there, and if
$a\in S$, then $q_a$ is nonzero on the ambient quotient by
$a$ by zero radical. Nullity on $W/\langle a\rangle$ costs at
least seven extra dimensions. Choose an ordered basis of seven
vectors, each already on this nonzero quadric, then pass to
the span with the same basis fiber dimension. This reduces
$g+3$ to at most $g-4$. The case outside $S$ already costs
at most $g-1$.

At the old places choose $W$ near a space through the given
smooth local point with nonzero restricted differential.
At any specified approximation place the smooth point of
the perturbed section may be taken inside the prescribed
neighborhood by the implicit function theorem. At new places
avoid the first closed set in reduction by the affine line
and CRT construction in the cited proof. A geometrically
integral residue cubic in eight variables has a smooth point
for all sufficiently large residue sizes, uniformly by the
point count there. Require zero radical only in characteristic
zero, an additional open condition. The eight-variable result
now supplies the ground field point on the section, and in
the approximation case the desired simultaneous approximation
since $k(C|_W)\le k(C)$. A point smooth on the section is
smooth on the ambient hypersurface. This proves both assertions
over $F$ in every dimension stated.

## Return to the lattice

The integer decision over $\mathbf Q$ in at least eight
active variables is as follows. Search for a rational line
on the base in parallel
with searching for integral points and primes without smooth
integral points. A rational line gives the
[plane decision](../../../research/cubic-norm-strips/plane-cones.md#theorem).
A failing prime gives the
[singular-prime decision](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L35)
after affine substitution of a lattice basis and offset.
If neither occurs, $k(C)\le1$, the local points satisfy the
hypotheses above and the rational point gives the required
integral point by [finite approximation and dilation](finite-singular.md#consequence-for-octonary-cosets)
on the translated coset, which works in any dimension. Here
smoothness is required **inside the local lattice cosets** for
this approximation step. Projective solubility by itself need
not give the prescribed congruences, and an integral singularity
such as the vertex is allowed in the decision. This proves
termination with no lower-dimensional
query in the active case. A cubic whose active part is such a
cone has the same decision after projecting its lattice.
An octonary input with fewer active variables is passed to the
lower-dimensional problem. The first-point assertion itself
has no activity restriction.

## One rational equation

Theorem 2 gives a decision for **all** homogeneous cubics in
at least eight variables over $F$. As in the
[nonary corollary](../standalone-nonary/Hasse.tex#L53),
clear denominators and dovetail enumeration of nonzero
integral zeros and of prime ideal powers allowing no zero
primitive at that prime. The latter search terminates for a
failing prime by compactness. Every local zero vector other
than the origin scales to a primitive one, and the closed
sets of primitive vectors solving successive congruences
are nested in the compact primitive locus.

In the notation of
[Rational Cubic H10, Theorem A45.1](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Rational-Cubic-H10.md#L41),
this gives over $\mathbf Q$
$$
                         Q_\infty\equiv_T Q_6.
$$
Indeed remove dead directions by linear algebra and suppose
the active dimension $n$ is at least seven. Lower degrees
are decidable. If the affine cubic factors rationally, a
linear factor gives a point. If irreducible but geometrically
reducible, it is a product up to scalar of three conjugate
affine linear polynomials. A rational solution must solve all
three equations, a linear test in a field basis.

Otherwise homogenize to a geometrically integral cubic in
$n+1$ variables. A nonzero radical direction has nonzero
homogenizing coordinate by activity and supplies an affine
solution. With zero radical decide projective existence as
above. A rational singular point at infinity gives affine
points by solving in its direction, just as at the start
of the proof. A smooth rational point gives Zariski density
by Kollár, *Unirationality of cubic hypersurfaces*, Theorem 1.2,
and hence affine existence. This proves the reduction.
Padding by unused variables gives the reverse implication.
The same reduction holds for the analogous rational-point
problems over each such number field $F$.

The [exact checks](check_cones.py) verify the two initial
supports, the length-sixteen section on an explicit slice,
four Hilbert–Burch models, the dimension counts and the
linear motion of the rank-four ruling.
