# Arbitrary quadratic perturbations at a double point

## Decision theorem

Let $F$ be a cubic in eight active variables over $\mathbf Q$
with a rational affine singular point. Write $C=F_3$.
On every full rational lattice coset integer solubility is
decidable in **each** of the following cases.

* $C$ has a rational projective singular point.
* The **top alone** is a sum of cubics in five and three
  variables in rational coordinates.
* Geometrically $C$ is the determinant of a three by three
  traceless matrix in linear coordinates, up to a nonzero factor.

The quadratic term in coordinates centered at the singular
point is arbitrary, including all mixed terms. The singular
point need not belong to the coset. In the last two cases even
a finite place without any direction at infinity is allowed.
Smoothness of the top is unnecessary in all cases.

There is a further conclusion in six variables. Let
$C=\operatorname{Tr}_{D/\mathbf Q}(bN_{E/D})$ where $D$ is a
quadratic field or split quadratic algebra, $E$ a cubic field
extension on each component, and $b\in D^\times$. Assume $C$
anisotropic over $\mathbf Q$. On every full rational lattice
coset all equations
$$
                         C(w)+B(w)=0                          \tag{1}
$$
for rational quadratic forms $B$ are decidable. This includes
arbitrary sums of two cubic field norms with nonzero rational
coefficients, under the stated anisotropy hypothesis.

We prove two more general facts. The first transfers the integral
local principle on nonzero levels to a double point even for
singular leading forms and low quadratic ranks. The second
gives the nonzero levels for **every octonary top with a rational
singular direction**, subject only to the radical and zero-space
conditions below. The second uses varying seven-spaces through
one prescribed direction. The argument does not require the
quadratic coefficient in that direction to have large rank.

## The extra prime

Write $k(C)$ for the maximum vector dimension of a rational zero
space. Let $C$ be in $n\ge6$ variables, $k(C)\le n-6$. Assume
$$
           \dim\{\nabla C=0\}< n-2                            \tag{2}
$$
on the affine cone over the algebraic closure. Let $B$ be any
nonzero rational quadratic form. There is a field $K$, rational
or quadratic, such that at every sufficiently large prime split
in $K$ one can choose a residue vector $w$ with
$$
                 C(w)=B(w)=0,\qquad dC_w\ne0 .                \tag{3}
$$

For rank at most two restrict $C$ to the radical of $B$.
It is geometrically integral. On this rational space of
dimension at least $n-2$, a rational linear factor or three
conjugate linear factors would leave a rational zero space of
dimension at least $n-5$. This also proves geometric integrality
of $C$ itself. Lang–Weil on the smooth open of the restriction
proves (3).

Suppose the rank is at least three. The projective intersection of
$B=C=0$ is a complete intersection of degree six. Every component
meets $dC\ne0$ by (2). We show some geometric component has orbit
size at most two. This extends the
[rank-five factoriality argument](../../pencils/marks.tex#L35-L65)
to the two smaller ranks, without requiring the intersection
smooth at the point used.

There is no linear component. A vector $(n-2)$-space on $B$
forces rank at most four, by projecting to the nondegenerate
quotient. In ranks three and four it necessarily contains the
whole radical. That radical is a rational space of dimension
at least $n-4$, contradicting the bound on $k(C)$.

If all orbits have size at least three, degree six now forces
exactly three components of degree two, each with multiplicity
one. Each is a quadric in a hyperplane $L_i=0$ by the elementary
degree bound for a nondegenerate variety. It equals that section
of $B$ by degree. Hence in the coordinate ring of $B$,
$$
                         C=c L_1 L_2 L_3 .
$$
Indeed each $L_i$ is a prime element by that integral quadric
section and the elements are pairwise nonassociate. Normalize
the forms to take value one at the same rational vector outside
their kernels. The product is rational and hence so is $c$.
Write $C=c L_1L_2L_3+B M$ with rational linear $M$. Killing
$M$ and the rational span of the three conjugate forms costs
at most four coordinates, a contradiction.

A component of orbit size one or two is geometrically integral
with its reduced structure over the corresponding field $K$.
Apply spreading out and Lang–Weil to its open where $dC\ne0$,
giving (3). This argument uses just one derivative of $C$.
No smoothness of $B$ at the selected point is needed.

## Transfer on all cosets

Under the assumptions of the extra prime lemma, suppose $C$
satisfies the following level condition. For every $m\in
\mathbf Q^\times$, on every full rational lattice coset,
solubility of $C=m$ at all finite completions implies global
solubility on that coset. Then for any $B\ne0$ as above,
smooth local points of (1) on a full lattice coset at every
finite prime give Zariski dense integral points there with
simultaneous approximation to smooth local requests.

Here are the modifications to the
[smooth transfer](../../radial/radial.tex#L84-L171).
The radial formula
$$
                      w\longmapsto -\frac{B(w)}{C(w)}w        \tag{4}
$$
is regular on $BC\ne0$ and fixes the points of (1) there.
Smooth local patches on (1) meet this open and may avoid any
fixed proper closed subset, by geometric integrality from
the leading form. Take a finite set $S$ containing $2,3$,
all model, lattice, approximation and coefficient exceptions,
and the ramified primes of $K$. Include all sufficiently small
primes for (3) and for representing each unit by $C$ integrally.
The latter holds uniformly since $C(w)-m t^3$ for unit $m$
is geometrically irreducible in all good reductions by setting
$t=0$. Use Lang–Weil on $t=1$, and lift by Euler.

At $p\in S$ choose the desired local points $w_p$ in this open.
Take $a=\prod_{p\in S}p^{v_p(C(w_p))}$. For some arbitrarily
large prime $l$ split in $K$, the number $m=al$ lies in the
same local cube class as $C(w_p)$ at every $p\in S$.
In fact choose one reduced progression for $l$ giving these
unit cube classes, with modulus supported on $S$ and divisible
by the conductor of $K$. If its quadratic character is negative,
multiply the progression by the cube of a unit class of negative
character. This keeps every required cube class and makes the
character positive. Apply Dirichlet. The actual local vectors
can be scaled to level $m$ since (4) is invariant under scaling.

At $l$ lift the chosen point (3) just on $C=m$. Its image by
(4) is integral because $v_l(m)=1$ and $B$ vanishes on reduction.
At other unlisted primes use a unit representation. The level
condition and CRT give a global point with these requirements,
so its image is in the desired coset, proving the assertion.
One more local open suffices for any required Zariski avoidance.

## Eight-variable levels through one singular direction

Let $C$ have eight essential cubic coordinates, $k(C)\le2$,
and let $e$ be a rational projective singular point. Then
$C$ satisfies the level condition above.

Fix $m\ne0$. Put $\sigma=\dim\{\nabla C=0\}$ over the algebraic
closure. The [singular dimension estimate](../../eight/ranks.tex#L17-L28)
gives $\sigma\le4$. First, on a general seven-space $W$ through
$e$, the restriction has zero translation radical. Indeed every
geometric gradient fibre has dimension at most $\sigma$ by
cutting its projective closure at infinity. On a stratum where
the Hessian has rank at most two the gradient image has dimension
at most two, by differentiation in characteristic zero. Thus the
projective locus of such Hessians has dimension at most five.
If $v$ is radical for the restriction to $W$, the nonzero
quadratic form $\partial_v C$ vanishes on $W$. It has rank at
most two and determines at most two such hyperplanes, by
factorization. Their union in the dual parameter space cannot
cover the six-dimensional family through $e$.

Second, at every sufficiently large prime $p$ and **every**
rational seven-space $W$, each $p$-adic unit is represented
by $C$ on the saturated local lattice $W\cap\mathbf Z_p^8$.
The bound $\sigma\le4$ persists over all good residue fields.
The restriction to any geometric hyperplane cannot be zero
or a cube up to scalar. Otherwise the restricted gradient
would vanish on a vector six-space, and at most one additional
normal equation would give $\sigma\ge5$. In particular for
each unit $m$ the form $C|_W-mt^3$ in reduction is geometrically
irreducible by the cubic root test over the rational function
field. Saturation gives a full hyperplane in reduction. The
uniform Lang–Weil bound gives an affine solution for large $p$
and Euler gives a smooth lift.

Now take a finite list containing all exceptions for this
uniform result, for the lattice and for $m$. At each listed
prime take a local point on $C=m$ in the requested open and a
local seven-space through it and $e$. The level is smooth on
that space by Euler, so these conditions persist on nearby
seven-spaces through $e$. Choose one rational $W$ matching
all these requests, with radical-free restriction by the
first step. The unlisted places are supplied by the second
step. In rational coordinates of $W$ these are again open
conditions equal to the usual lattice almost everywhere.
We have $k(C|_W)\le2$, and $e$ remains a singular direction.
Apply the [septenary singular theorem](../../radial/node.tex#L4-L11).
This gives the required point on $C=m$ in the original coset.

## Applying the two arguments

Translate the supplied rational singular point of $F$ to the
origin, transporting the lattice, to obtain (1). A promised
point can be found by enumeration. For $B=0$ use the
[cone decision](../cones.md#return-to-the-lattice).
In eight variables a [missing top direction](one-square.md#decision-theorem)
or a [rational zero three-space](../../../../research/cubic-norm-strips/infinite-plane.md#theorem)
already gives a decision. Otherwise (2) holds, with the stronger
bound $\sigma\le4$. We only need the level condition.

* A rational singular point of $C$ gives the condition by the
  previous section.
* With a five plus three split and no such singular point,
  [the split theorem](split.md#theorem) applies to $C-m$ on
  every coset. The quinary block has no rational singular
  direction, since such a direction would give one on $C$.
  The zero-space condition follows by restriction and local
  smoothness by Euler. This invokes the
  [uniform counting input](split.md#the-estimates-and-decision)
  using OpenAI's Vojta theorem.
* In the determinant case a split algebra gives a rational
  zero three-space. The division cases have the level
  condition by [the integral trace and norm theorem](trace-norm.md#integral-theorem)
  with trace zero and nonzero norm.

Consequently smooth local points suffice in all remaining
branches. In parallel with searches for integral points and
the preceding exits, search for a prime lacking a smooth
local point and use the [singular-prime decision][singular]
if found. This works also if a witness to $k(C)\ge3$ is
not known in advance.

In six variables use the
[trace approximation theorem](../../../../research/cubic-norm-strips/trace-lift.md#approximation-theorem)
for the nonzero levels. The trilinear top in split geometric
coordinates is a sum of two products of three independent
variables each, with singular cone of dimension two. Hence
(2) holds and $k(C)=0$ by assumption. For $B=0$ just test
the origin. Otherwise the transfer and the same singular-prime
decision apply.

## An anisotropic example with mixed terms

Let $N$ be the norm in a power basis for $T^3+T+1=0$ over
$\mathbf Q$ and $M(s,t)=N(s,t,0)$. In the eight coordinates
$(x,y,s,t)$ with $x,y$ triples let
$$
              C=N(x)+2N(y)+4M(s,t).
$$
Each block has nonzero values of order divisible by three over
$\mathbf Q_2$ before its displayed multiplier, by the unramified
field norm. Thus $C$ is anisotropic at two. Its geometric
singular locus contains a projective curve. Fix any nonzero
integral quadratic form $B$, with arbitrary coupling between the
blocks. For example $B=x^t y+s x_1+t y_1$ works.
The decision applies to $C+B$ on every full rational lattice coset.
For this choice the full polynomial admits no additive split even
after a geometric affine change. The projection onto either
summand would be nonscalar and self-adjoint for the Hessian
of $B$ and the eight Hessians of $\partial_i C$, since a
translation changes the first matrix by a linear combination
of the others. The [matrix check](check_double_point.py#L26-L35)
gives rank 63 for these linear equations on 64 entries.

There is no need for the origin to be a witness. For this
displayed $B$ take the integral coset reducing to
$(x,y,s,t)=((1,0,0),(0,0,0),-1,0)$ modulo two. Its value
is zero in reduction and its derivative in $y_1$ is a unit.
At all odd primes the origin belongs to the local coset and
is approximable by smooth points. Indeed $B$ has rank at least
five and has smooth null vectors over every such field.
They are dense on its integral quadric, so one may approach a
smooth null vector with $C$ nonzero there and $B$ tending to
zero through nonzero values. Formula (4) gives smooth points
tending to the origin. The result gives dense integral points
in the specified coset. [Exact checks](check_double_point.py)
cover the example, the degree arguments and the prime adjustment.

[singular]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L35-L88
