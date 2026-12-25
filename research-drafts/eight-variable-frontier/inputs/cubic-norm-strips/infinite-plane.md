# Every rational plane at infinity in five or more variables

## Theorem

Let $F$ be a rational cubic in at least five active
variables. Suppose $F_3$ vanishes on a rational
vector three-space. Then **integer solubility is
decidable** on every full rational lattice coset.
The plane need only be promised, since one can
enumerate it. There is no smoothness hypothesis
on the top or on the equation.

Together with [the affine plane theorem](plane-moves.md#theorem)
this gives the decision whenever the ordinary
projective closure contains a rational projective
plane, in any affine chart. This strengthens
[the earlier plane theorem](plane-projection.md#theorem).
We do not claim every such equation satisfies a
smooth integral local principle.

The main cases in the proof are

* [a pencil with an extra variable](pencil-pole.md#theorem),
* [three losses and the second ternary approximation](determinant-net.md#theorem),
* [a quadratic loss with a moving splitting field](quadratic-loss.md#the-quadratic-loss),
* [a constant rational form](constant-quadric.md#lemma)
  when the spinor character cannot be changed at a prime.

The quadratic case includes a genuine real issue.
A positive definite fiber can have the required
sign while indefinite fibers far out on the
same line have the other sign. We use
[positive binary transport](binary-transport.md#lemma)
to allow the definite end as well.

## Coordinates

Write $u=(x,t)$ with $m=\dim x\ge2$ and $t=1$
the affine chart. For the triple $y$ on the
plane put
$$
  F^h=A(u)[y]+2B(u)^t y+C(u),\qquad
  M=\begin{pmatrix}A&B\\ B^t&C\end{pmatrix},
       \qquad d=\det A,\quad H=\det M .                       \tag{1}
$$
The entries have degrees one, two and three,
giving degrees three and six for $d,H$.
Use the [lattice and factor reductions](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L1-L34).
We assume geometric integrality. If the span
of $A(x,0)$ has dimension at most one apply
[the pencil case](pencil-pole.md#theorem).
Thus there is an open of real directions $v$
with $A(v,0)$ taking both signs, by separating
two vectors of independent evaluations.

Exclude a common rational projective zero of
the conics $A(u)$ as in [the pencil case](pencil-pole.md#reductions).
It gives a linear variable and its coefficient
vanishes quadratically in the other two plane
directions, so the five-variable definite exception
does not apply. Consequently $d\ne0$ and either
$d$ is squarefree or
$$
                A=L q\perp K                                 \tag{2}
$$
for a nonsplit nonsingular binary form $q$ and
two linear forms $L,K$ independent even at $t=0$.
See [the elementary system argument](affine-three.md#coordinates-and-reductions).
In particular (2) has $L,K,t$ independent.

If $H=0$ identically then $A^{-1}B$ is polynomial.
At a simple component of $d$ use the rank-one
adjugate there and $B^t A^{-1} B=C$. In (2)
at $L=0$ use anisotropy of the dual binary on
the rational hyperplane. The resulting linear
shear centers the equation and removes $C$.
The zero section is an affine space of dimension
$m\ge2$, so use the affine plane decision.

As in [the determinant reduction](determinant-net.md#reductions)
check isolated singularities and rational linear
components of the affine singular locus. Use
the [formal arc and finite sign lemma](moving-symbols.md#the-lemma)
on the open $dH\ne0$ with any further generic
exclusions below. The original plane has rational
smooth projective points, so the hypothesis at
a triple point holds by translating along the
vertex. On this open there is local freedom in
$x$ by submersion in $y$. Necessity of the
finite tests therefore covers points at special
parameters and singularities too, subject to
the indicated preliminary checks.

## Where local conditions can occur

In the affine base the only divisorial losses
requiring attention are those where $M$ has
rank at most two. Otherwise a smooth affine
point exists at every large good prime of a
general line, by the [residue count](plane-projection.md#choosing-the-base).
In rank two of both $M$ and $A$ the same holds
when the binary quotient splits. Indeed there
are two distinct planes, each with a smooth
open outside infinity and the other plane.
We use these statements at the generic point
of each divisor, discarding the exceptional
closed sets of codimension at least two.
All such calculations are effective by factoring,
taking minors and clearing fixed denominators.

### A rational hyperplane

Let $R=0$ be a rational hyperplane other than
$t=0$ where $A,M$ both have rank two generically.
If the binary quotient is nonsplit there is a
rational **affine plane** on (1).
In fact the system $A$ on $R=0$ has a common
rational kernel, since the alternative in the
[singular system calculation](plane-signs.md#reductions)
would split the quotient. Write the remaining
block as $P$, a binary matrix of linear forms,
and the corresponding row of $B$ as $J$.
The last row on the kernel is zero, since
otherwise adjoining it raises rank by two.
Also $J^t P^{-1}J=C$.

The vector $P^{-1}J$ is polynomial on this
hyperplane. At simple factors of $\det P$ use
the rank-one adjugate again. In case of a
repeated factor the system is proportional to
a fixed nonsplit binary form. Indeed if the
rank at the rational repeated hyperplane were
one, the derivative would make its kernel at
a rational general point null for every form,
contrary to nonsplitting. For proportional
matrices use anisotropy on the factor as above.
Thus the two binary coordinates can be set
equal to linear functions of the base on
$R=0$, with the kernel coordinate free.
The resulting affine space has dimension $m$.
Apply the [affine plane theorem](plane-moves.md#theorem).

### Three geometric losses

Suppose $d$ is squarefree. Then the only
potential nonsplit loss left is one irreducible
quadratic or cubic factor. In the cubic case
all three degrees of $d$ occur in the loss.
We have $d^2\mid H$, since the rank drops by
two, and $d\mid\operatorname{adj}(A)B$ by
the kernel condition. Translate by $A^{-1}B$.
Now $H=\kappa d^2$ for a nonzero rational
constant, so apply [the determinant theorem](determinant-net.md#theorem).

## The repeated determinant

Take (2). At $K=0$ a rank-two loss would have
nonsplit quotient $q$ up to scalar, so is already
settled. If the binary row $B_{12}$ survives
modulo $L$, the rank of $M$ is three there.
Moreover
$$
           (H/L)|_{L=0}=-K\operatorname{adj}(q)[B_{12}]|_{L=0}.
$$
This is nonzero and has **odd** order at $K=0$
on this hyperplane, by anisotropy. There is
an odd component of $H$ outside $Lt=0$.
Otherwise $H$ would be a constant times $L t$
times a square by degree, contradicting the
order just found.

If the row vanishes on $L=0$ remove it by
translation and write
$$
     F^h=L q[y_1,y_2]+K y_3^2+2J y_3+C,\qquad
             H=(\det q)L^2(KC-J^2).
$$
If $L\mid KC-J^2$ then $K\mid J$ modulo $L$,
and on $L=0$ one can set $y_3$ equal to a
linear form leaving the two other coordinates
free. Use the resulting affine plane. Otherwise
the order along $L$ is two. If there is no
odd affine component outside $L=0$, degree
shows $H=\kappa g^2$. For constant nonsquare
$\kappa$ one can mark the rational factor $L$
as detailed below.

In either case use local solubility on the open
at the initial list and add the indicated
spinor mark. To choose the base use
[the two successive prime choices](plane-projection.md#choosing-the-base)
in $L,K$. Explicitly approximate all the given
values of $L$ with one fresh prime $\ell$ to
order one outside the list. At $\ell$ choose
the remaining base coordinates to get a smooth
solution. With a surviving row this is a linear
equation on the kernel in reduction. Otherwise
use $K y_3^2+2J y_3+C$ at $L=0$. The leading
coefficient $K$ in $y_3$ is an independent
coordinate. In a geometric factorization including
the content exactly one factor has leading
coefficient divisible by $K$, and occurs once.
It is Galois stable and Lang–Weil gives a smooth
point off the other factors for large $\ell$.
Lift and perturb in the first two $y$ coordinates
to have a nonzero partial there over the local
field, giving open choices of $K$ and the rest.

Choose $K$ with one new prime, retaining these
choices and making the ternary indefinite by its
sign. At its new prime ensure rank at least three
by the free coordinates. As in the cited argument
exclude in choosing $L$ the finitely many values
making the requisite polynomial nonvanishing at
$K=0$ impossible, and take the prime of $K$
large after $L$ is fixed. Finish the remaining
coordinates by CRT with $H\ne0$. At every other
new prime $d$ is a unit. This gives the required
fiber with the mark.

## Spinor choices on an indefinite ternary

On the chosen fiber the level is $-H/d\ne0$
after translation, with stabilizer character $H$
modulo squares. To get the integral point apply
[Colliot-Thélène–Xu, Theorem 6.3 and the following
recipe](https://arxiv.org/abs/0712.1957) off infinity,
retaining all the local constraints. A square
character needs no test. Otherwise either of
the following marks supplies both evaluations.
We make the choices in advance. For the squarefree
determinant one can make them on the selected
general affine line of the base, before the
final choice of its parameter.

* An odd component of $H$ in the affine base
  where $A$ has rank at least two suffices.
  Use a fresh prime completely split in the data
  of a general line section through this component,
  at distance of order one to the reduced root.
  The character is ramified and the binary unit
  block can be taken split. At rank two the
  determinant root is simple here and the
  row kills the kernel by $H=0$, so centering
  is integral. Two reflections in the unit block
  have arbitrary unit spinor product.
* Suppose $H=\kappa g^2$ for nonsquare constant
  $\kappa$. A component of $g$ with $\kappa$
  nonsquare in its function field suffices,
  using the affine chart. Use a general line
  retaining this nonsquareness in the root field,
  then a degree-one prime inert for $\kappa$,
  by Chebotarev. At distance of order one to
  the reduced root, rank three of $A$ gives a
  unimodular ternary with positive even level
  valuation. Use the two points $(1,N)$ and
  $(p,N/p)$ at level $N$ on a hyperbolic plane.
  At rank two the equation has unit binary
  block and order-one unary block with odd level
  valuation. The two square tests have product
  $\kappa$, so one holds. At rank one in (2)
  use the factor $L$ when required. The center
  is integral, the level is a unit and we can
  also require $-\det q$ nonsquare by Chebotarev,
  since $q$ is nonsplit. Then the ratio of level
  to unary coefficient is square. In both lower
  ranks reflect in each block to obtain odd
  spinor valuation.

For details of the prime tests see [the simple
and double roots](ternary-pencil.md#reduction-at-a-simple-root)
and [the two reflection arguments](ternary-pencil.md#an-odd-order-of-the-extended-determinant).
For (2) use a general rational line first to get
the mark in base coordinates. For a quadratic
loss requiring a sign test on the selected line
we can use **two** such marks with equal signs,
since the choices are available at infinitely
many primes. Marks always leave open choices
in the base.

### When no such prime is available

Now $d$ is squarefree. If there was any odd
affine component we have already found a mark.
If there is none, degree six gives $H=\kappa g^2$
homogeneously. For nonsquare $\kappa$ without
the indicated mark, on the affine chart $g$
is constant or an irreducible quadratic splitting
over $\mathbb Q(\sqrt\kappa)$. Indeed any
odd-degree affine component retains odd degree
on a general line, and a nonsquare constant
becomes square on an irreducible rational divisor
exactly when the divisor splits over its quadratic
extension. This follows by tensoring its function
field with that extension. The total degree of
$g$ is at most three.

In this situation any rank-two divisor of $M$
with nonsplit quotient in the affine base is
settled by [the conjugate case](quadratic-loss.md#two-conjugate-hyperplanes).
Otherwise apply [the constant rational quadric
lemma](constant-quadric.md#lemma) directly.
Indeed $A$ has rank at least two on every
divisor. The hypothesis on the two independent
matrices holds by the pencil reduction.

### Last choice of the base

Assume the spinor character is trivial or there
is an available mark. When there is no nonsplit
rank-two loss, take a general integral direction
$v$ with $A(v,0)$ indefinite. On the affine
line $x=w+jv$ with integral offset outside the
listed places, the good-prime arguments above
give integral points except for finitely many
additional primes. To be precise, choose $v$
avoiding the leading zero of $d(x,1)$ and the
reduced factors to be marked. List the primes
of the leading value of $d$ and the small primes
initially. Choose $w$ by integral Hilbert
irreducibility in the prescribed boxes, so the
line avoids the codimension-two exceptions and
retains the field conditions for the mark.
The precise specialization is described in
[the line selection](quadratic-loss.md#choosing-an-affine-line).
Only finitely many primes can see any of the
exceptional loci on that line by a one-variable
Bézout identity. At those new primes take $j$
with $d$ a unit by the fixed leading value.
At the original primes use $j$ close to zero,
and add the mark at a fresh prime if required.
Take $j$ by CRT sufficiently large with $dH\ne0$.
This proves sufficiency of just the initial
open local tests in this case.

With a nonsplit irreducible quadratic loss use
[the quadratic loss decision](quadratic-loss.md#the-quadratic-loss).
It gives the remaining base choice including
the sign tests, or a separate decision by a
singular conic, affine plane or positive definite
transport. This completes the proof.
