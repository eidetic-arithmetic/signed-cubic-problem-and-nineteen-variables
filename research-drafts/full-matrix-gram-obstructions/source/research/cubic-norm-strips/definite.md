# Moving off a definite node

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

## Decision theorem

Let $A(X)$ be a rational quadratic polynomial whose homogeneous
quadratic part has rank at least **six**. Let $B(X)$ have degree
at most three. On any full lattice coset, integer solubility of

$$
                          h A(X)+B(X)=0                       \tag{1}
$$

is decidable. The coefficient may be positive definite, negative
definite or semidefinite, with any critical value and arbitrarily
many radical variables.

The [indefinite and transverse cases](ternary.md#theorem) are
already decided. We prove the remaining result by changing the
linear variable. The new variable is available on a rational
tangent hyperplane. A spherical identity supplies an indefinite
quadratic form there, and a limit at the old node controls its
prime obstruction. No counting asymptotic for representations
by moving positive definite forms is required.

## Separating the cases

Make the [lattice and preliminary reductions](local-powers.md#preliminary-reductions).
In the remaining case write

$$
             A=q(x)+c,\qquad B=P(x,w),
$$

with $q$ positive definite of rank $r\ge6$ in $x$ and $w$ the
remaining base variables. Retain independent scalar congruence
boxes. Put $P_3(x)$ equal to the cubic part in $x$ alone.
Remove dead directions if necessary. Indeed any translation
direction preserving the polynomial has zero $x$ component by
the coefficient of $h$ in its derivative. Its $w$ component
determines the $h$ component. Project the dead space injectively
to the $w$ space and split it off by a rational shear of $h$
by $w$ and a basis change on $w$. Keep the projected lattice.
This preserves the form of $A$ and $P_3(x)$.

We use two exact inputs from *Useful Tools on Cubic*.

* [The four-space criterion](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/fourkernel.tex#L120-L142)
  decides a cubic without dead directions whose top vanishes
  on a rational vector four-space if there is no rational
  linear top factor, or if the number of variables is at
  least eight.
* [The fixed block theorem](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/fixedblock.tex#L1-L19)
  decides $l(q_0(u)+G(l,z))+H(z)=0$ on a full rational lattice
  coset for fixed nondegenerate $q_0$ of rank at least three,
  $\deg G\le2,\deg H\le3$.

If $q\mid P_3$ (including $P_3=0$), shear $h$ by a linear
form in $x$. The top now vanishes on the whole $x$ space.
Use the first input in at least eight variables. Otherwise
there are just six $x$ coordinates and $h$. The new $P$
has degree at most two, so $|h|=|P/(q+c)|$ is effectively
bounded outside a computable ball by positive definiteness.
In the ball enumerate the $x$ coordinates and elsewhere
try the bounded list of $h$ on the denominator grid by
quadratic decisions. One can simply include the ball in
these latter decisions.

If $P_3$ modulo $q$ has a rational linear factor, write
$P_3=qL+\ell R$ with $\ell,L$ linear and $R$ quadratic.
After the shear, setting $w=h=\ell=0$ gives a zero space
of dimension $r-1$. In seven variables the top has no
rational linear factor. Indeed a factor independent of $h$
would divide $q$ and a factor involving $h$ would imply
$q\mid P_3$. Use the first input. Factorization tests modulo
$q$ may use polynomial equations on the coefficients over
the algebraic closure. A linear section of $q$ is geometrically
integral by rank, so the possible linear factors up to scaling
are finite and the rational ones can be recognized by descent.

For a fixed $w$ write $P(x,T)$ for the homogenization in $x$
to degree three, and put $Q(x,T)=q(x)+cT^2$. We distinguish
whether

$$
      P \bmod Q \text{ is a product of three linear forms
                     over the algebraic closure}.             \tag{2}
$$

The forms are homogeneous in $x,T$, with scalar absorbed.
This is a closed condition in the nonzero projective residue
space by properness of the product of three projective spaces.
There is no indeterminacy since $Q$ is irreducible.
Thus one can test whether (2) holds for generic $w$ by
elimination.

If so, specialize at $T=0$. The three linear parts are
nonzero and fixed up to scaling and permutation since they
cut out the components with multiplicity of $P_3$ on $q=0$,
each a prime hyperplane section. Their span descends to a
rational space of dimension at most three. Choose rational
coordinates $z$ on that span. Then modulo $q+c$ the whole
$P(x,w)$ is represented by a polynomial $H(z,w)$ of total
degree at most three. To see the degree assertion, reduce
in a coordinate in the common kernel of the linear parts
using the monic quadratic relation from $q+c$. Choose a
$q$-orthogonal splitting first. The remainder of each
specialization satisfying (2) depends only on $z$, by
uniqueness of monic division. Thus the coefficients involving
other $x$ coordinates vanish identically, and division did
not increase total degree. The quotient is affine linear.
Absorb it in $h$. On the orthogonal complement of $z$ there
is a fixed definite block of rank at least $r-3\ge3$, so the
second input applies.

We may henceforth take a generic specialization of $w$ for
which (2) fails. The remaining proof gives density whenever
there are smooth integral local solutions. To justify the
specialization, at finitely many primes containing all fixed
lattice, coefficient and quadratic exceptions, perturb such
points to $A\ne0$ and retain small open boxes where
$h=-P/A$ is integral with the prescribed conditions. Any
further finite list for approximation may be included. Take
integral $w$ in these boxes off the proper closed condition
(2). Outside the fixed set take $x$ making $A$ a unit,
possible by unimodularity and the degree at odd primes.
Thus the specialized equation still has such local points
everywhere. These $w$ can themselves range over a dense set.
From here $P_i$ denotes the part of degree $i$ in $x$ after
this specialization.

## Directions and the saddle

Write $f=P_3/q$ and take the point $a=(u,-f(u))$ at infinity
in the $(x,h)$ coordinates, $q(u)\ne0$. It lies on the leading
hypersurface. The affine tangent hyperplane to the projective
closure is

$$
          h+df_u(x)+P_2(u)/q(u)=0.                          \tag{3}
$$

On this hyperplane the equation is linear along the direction
$a$. Indeed the cubic and quadratic coefficients along $a$
vanish by tangency. Its coefficient in the linear slot has
quadratic part on the quotient represented, up to nonzero scale,
by $d^2f_u$. This follows by twice differentiating
$P_3-q\,df_u=q(f-df_u)$ at $u$. The Hessian kills $u$ by
homogeneity. We need an indefinite form of full rank $r-1$
on this quotient.

First work over the reals, changing $q$ to a sum of squares.
Put $m=r-1$ and let $g$ be the restriction of $f$ to the
unit sphere $S^m$. The Hessian in orthogonal tangent directions
is the spherical tensor $B=\nabla^2g+gI$. The integral identity

$$
      2\int_{S^m}\sigma_2(B)
          =(m-1)\int_{S^m}\big(mg^2-|\nabla g|^2\big)<0     \tag{4}
$$

uses the second elementary symmetric function. Indeed expand
$(\operatorname{tr}B)^2-\operatorname{tr}(B^2)$ and use
$\int((\Delta g)^2-|\nabla^2g|^2)=(m-1)\int|\nabla g|^2$
by integration by parts and the Ricci tensor of the sphere.
The mean of $g$ is zero by oddness. Strictness follows by
the spherical harmonic eigenvalues $j(j+m-1)$ since $g$
is not linear by $q\nmid P_3$. Hence some $B$ has both signs.

Full rank is a nonempty algebraic open condition. Approach
a general complex point $u_0$ on $q=0$ with $P_3(u_0)\ne0$.
In a local frame modulo $u$ take $r-2$ vectors annihilated
by $dq_u$ limiting to a basis of $u_0^\perp/\langle u_0\rangle$,
and one vector with $dq_u=1$. From

$$
 d^2 f=\frac{d^2P_3}{q}-
       \frac{dP_3\otimes dq+dq\otimes dP_3+P_3 d^2q}{q^2}
           +\frac{2P_3\,dq\otimes dq}{q^3},
$$

the first block has invertible leading coefficient of order
$q^{-2}$, the last diagonal entry has order $q^{-3}$ and
the crossed entries are $O(q^{-2})$. The determinant has pole
order $2r-1$. This open therefore meets the real open in (4).

## The limiting direction equations

The two equations defining lines on the projective cubic
through $a$, in tangent directions modulo the radius, are the
homogenizations of the coefficient and remainder on (3).
Indeed the coefficient equations on a line are the second
polar and the cubic value in a chosen lift of its direction.
Changing the lift changes the cubic by a linear multiple of
the second polar. The affine chart $T=1$ specifies the lines
not contained at infinity.

We claim that for general $u$ the cubic on this new quadric
does **not** split as three linear forms over the algebraic
closure. Consider the limit at $u_0$ from the preceding section.
Write the point at infinity as $(q(u)u,-P_3(u),0)$. Multiply
(3) by $q(u)^2$ to get the homogeneous tangent equation

$$
    q(u)^2h+\big(q(u)dP_{3,u}-P_3(u)dq_u\big)(x)
                                  +q(u)P_2(u)T=0 .           \tag{5}
$$

It extends there to $dq_{u_0}(x)=0$. The radius limits to
the $h$ axis. Take lifts with $h=0$ in a neighborhood of
this limit, possible since $P_3(u_0)\ne0$. The two direction
equations at the limit are therefore exactly

$$
         Q(x,T)=P(x,T)=0,\qquad x\in u_0^\perp .              \tag{6}
$$

Here the restricted quadratic has rank at least $r-2\ge4$,
so remains integral. The quadrics and cubic residue spaces in
this local frame vary in vector bundles of constant rank.
Splitting as in (2) is closed in their projectivizations by
the same properness argument. We prove that (6) has a reduced
nonlinear component, excluding such splitting.

### A hyperplane section indexed by a quadric

Over the algebraic closure the graded coordinate ring modulo
a quadratic form of rank at least five is factorial. Indeed put
the form in shape $x_1x_2+q_0$ with $q_0$ irreducible.
The class of $x_1$ is prime and inverting it gives a Laurent
polynomial ring, so the factoriality criterion by localization
applies. By (2) there is thus a prime homogeneous factor of
degree $b=2$ or $3$ of $P$ modulo $Q$. It occurs once.
Let $Z$ be its integral divisor in $Q=0$ in $\mathbb P^r$.
It has degree $2b$ and dimension $r-2$.

For general $u_0$ in the smooth quadric $D_0=\{q=0\}$ in
$\mathbb P^{r-1}$ the section $Z\cap\{x\in u_0^\perp\}$ is
geometrically integral of dimension $r-3$. Here is a proof,
since this linear system of hyperplanes is restricted to
isotropic normals. The projection from $[0:1]$ to $[x]$
has image dimension at least $r-3$ and $Z$ cannot be contained
in one of the hyperplanes by degree and rank of the restricted
quadric. The single incidence over $Z$, apart from the possible
point $x=0$, has integral quadric fibers of dimension $r-3$
in $u_0$, of rank at least $r-2$. Thus it has just one component
of maximal dimension dominating the parameter quadric.
The general section is generically reduced by characteristic
zero. More explicitly the incidence over the smooth open of
$Z$ is generically smooth since its generic quadric is smooth
on a dense open. Its generic fiber over $D_0$ is generically
reduced, also after algebraic closure by separability. The
sections are complete intersections and have no embedded
components.

Consider now the fiber square over $D_0$. For independent
$x,x'$ the quadric of allowable normals has dimension $r-4$
and rank at least $r-4\ge2$. For a general pair it is integral.
Indeed the two-vector span is nondegenerate for a general
pair. If the projected variety lies in $q=0$, degeneracy of every
pair would mean pairwise orthogonality and a totally isotropic span.
If it contains an anisotropic vector $x$, degeneracy for
every pair with that $x$ would put $Z$ on the quadric
$q(x)q(x')-q(x,x')^2=0$ in the second variables. Here
$q(x,x')$ denotes the symmetric form with diagonal $q$.
Modulo $Q$ this equation reads
$-c q(x)(T')^2-q(x,x')^2=0$, a union of hyperplanes,
again impossible for $Z$. In the isotropic case the projected
variety cannot be contained in a totally isotropic space
also because $Z$ spans $\mathbb P^r$.

Thus there is just one component of dimension
$2(r-2)+r-4=3r-8$ over the independent pairs. For proportional
nonzero projections their locus has dimension at most $r-1$
as the projection fibers have dimension at most one.
The normals then add $r-3$ dimensions. If one or both
projections vanish the bounds are respectively
$(r-2)+(r-3)$ and $r-2$. These are all strictly smaller.
The fiber square of the general section is therefore
irreducible at the generic parameter. A geometrically
reducible generic section would give at least two components
there, by separating pairs on the same geometric component
from pairs on different ones. This proves the assertion,
using openness of geometric integrality on a dense open.

The resulting section has degree $2b>2$ and hence is no
hyperplane section of the restricted quadric. If there was
a remaining linear factor of $P$, it cannot contain this
section for general $u_0$ by the same degree comparison.
Thus (6) has a nonzero cubic residue which cannot split
as three linear forms. This proves the claim at general $u$.

## All finite primes

At each of a fixed finite set of primes choose a local
solution with $A\ne0$ so that the $x$ coordinates vary in
an open set. We may take $q(x)\ne0$. For such general $x$
the quadric in vectors $u$

$$
                    q(u)=q(u,x)=0
$$

has a $p$-adic point $u_0$ with $P_3(u_0)\ne0$ and $u_0\ne0$.
Indeed $x^\perp$ has nondegenerate rank $r-1\ge5$, so is
isotropic over $\mathbb Q_p$ and its projective isotropic
quadric has dense rational points there. It is not contained
in $P_3=0$ for general $x$. Otherwise the prime hyperplane
section of $q=0$ by $x^\perp$ would be a component of
the same nonzero cubic divisor for infinitely many different
hyperplanes.

At $u_0$ equation (5) holds for the chosen $x,h$ and its
normal has zero $h$ component. The derivative in $h$ of
the original equation is $A\ne0$. Thus the two equations
are transverse and local solutions in the boxes persist
for all nearby $u$. Choose an open set with $q(u)\ne0$
there, so (3) is available.

To handle the remaining primes uniformly, exclude in the
integral $u$ parameter space the following algebraic sets.

* $q(u)=P_3(u)=0$,
* the closure, on $q(u)\ne0$, of the zero locus of
  $d^2 f_u$ (all entries zero).

Both have codimension at least two. For the second, along
an irreducible divisor of vanishing Hessian the gradient
would be constant by characteristic zero, say the linear
form $l$. Then $P_3-q l$ has order at least three on that
divisor. Indeed the function and its derivatives through
order two vanish there by Euler's identity and differentiation.
Thus the divisor is linear and the difference a scalar cube
of its equation. The linear form defining the divisor descends
up to scale to $\mathbb Q$, since modulo $q$ its section is
the unique prime factor. This case was removed at the outset.

Away from a fixed finite set, for any integral parameter
avoiding these sets modulo $p$ we get a smooth local point
on the section. If $q(u)=0\bmod p$, use (5) whose reduction
is a nonzero hyperplane in $x$ alone. The restriction of
$q(x)+c$ to it takes a unit value by rank and degree, so
solve for $h$ modulo $p$ and lift the transverse pair. If
$q(u)$ is a unit, (3) has integral coordinates and the
linear slot in direction $a$ has a coefficient with a
nonzero quadratic part modulo $p$ by the Hessian formula.
Take a unit value and solve. All the required exclusions
hold outside finitely many primes by clearing the polynomial
identities on the open charts, including those for the
saturated Hessian ideal.

### One rational direction

We include the elementary avoidance argument. Let $Z_0$ be
the union of the two closed sets above, and enlarge the fixed
set of primes so each other residue space has a point off
$Z_0$. This is possible by a nonzero defining polynomial.
At the fixed primes the open neighborhoods of directions
can be chosen integral by scaling, since (3) depends only
on projective direction. Choose $u_1$ integral in them off
$Z_0$ over $\mathbb Q$ by ordinary approximation. Only finitely
many extra primes see $u_1$ in $Z_0$ on reduction.

Choose an integral $u_2$ in the indefinite real cone with
full rank, in the algebraic open of nonsplitting and $q\ne0$,
with $u_2$ outside $Z_0$ modulo those extra primes. Require
also that the line $u_1+t(u_2-u_1)$ miss $Z_0$ over the
algebraic closure. This last condition contains a dense open
by codimension two and $u_1\notin Z_0$. The real and residue
conditions admit such an integral $u_2$ since a nonempty open
cone contains growing lattice boxes in every progression.

The defining polynomials of $Z_0$ restricted to that line
generate the unit ideal over $\mathbb Q[t]$. Clearing a Bézout
identity leaves only finitely many primes where any integral
parameter can hit $Z_0$ on reduction. Use $t=1$ modulo the
extra primes bad for $u_1$, $t=0$ at the others, and sufficient
divisibility at the original fixed primes. For the real condition
on the direction at large positive $t$ we require $u_2-u_1$
itself to be in the stated cone and algebraic open. Impose this
when choosing $u_2$, possible by the very same growing boxes
and density. Take $t$ sufficiently large in the progression.
This produces the desired section. One can further avoid
any prescribed proper closed condition on the direction.

## Finishing the test

The chosen affine hyperplane meets the original lattice coset
globally by linear local-to-global solubility. Parametrize this
intersection using a primitive lattice vector in direction $a$.
The resulting cubic is linear in its last variable, with
indefinite quadratic coefficient of rank $r-1\ge5$. On the
homogenized quadric of this coefficient the cubic residue
is nonzero and does not split into three linear forms. By
factoriality it has a unique geometric prime factor of degree
at least two. This gives a geometrically integral component
defined over $\mathbb Q$. It is not contained at infinity,
since the quadric section there is a prime linear section.
It meets the open where the derivative of the coefficient
is nonzero, since the affine critical locus has dimension
at most zero.

The [unit test for indefinite coefficients](local-powers.md#the-unit-test-and-the-last-prime)
is now automatic. At every sufficiently large prime the
component has a residue point on this open, and lifting gives
order one for the coefficient with the required divisibility.
Thus all unit classes occur by Dirichlet. Our smooth local
solutions can be perturbed to nonzero coefficient. The
indefinite decision proof gives integer points with arbitrary
additional finite approximations to these smooth points.
This implies Zariski density in the section since a smooth
local ball is Zariski dense. The section is geometrically
integral by the nonzero residue and irreducible coefficient.
The hyperplanes vary since $df$ has rank $r-1$ on a dense
open. Infinitely many distinct sections give density on the
original equation, retaining the specified finite neighborhoods
in this branch.

For decision in this branch it suffices to interleave search
for an integer point and for a prime without a smooth integral
solution. In the latter event use the [singular prime lemma](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L1-L88).
All geometric and large-prime arguments above are for the
termination proof. They require no search for an ineffective
threshold.

## A positive coefficient with no global unit value

For $r\ge6$, $c\ge2$, any integral polynomial $R$ of degree
at most two and every integer $k$, the equation

$$
             h\left(c+\sum_{i=1}^r x_i^2\right)
               +\sum_{i=1}^r x_i^3+R(x)=k
$$

has Zariski dense integer solutions. Indeed the intersection
$\sum x_i^2=\sum x_i^3=0$ at infinity is smooth. Dependent
gradients would force all nonzero coordinates equal, impossible
in characteristic zero. It is connected by the projective
complete intersection sequence, hence geometrically integral.
This excludes every factored alternative, even after adding
$R$. At each prime either $x=0$ or the first basis vector
gives a unit coefficient.

[definite.py](definite.py) checks the Hessian and limiting
normal for $r=6$, including the order-eleven determinant pole.
For $c=10,R=0$ it verifies all 121 levels $|k|\le60$ with
$|x_i|\le4$. At $k=23$ it gives $x=(-4,-4,-4,-2,1,4)$,
$h=2$.
