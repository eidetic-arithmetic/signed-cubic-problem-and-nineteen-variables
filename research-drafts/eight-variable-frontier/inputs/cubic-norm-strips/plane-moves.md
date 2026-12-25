# Every affine plane, without geometric restrictions

## Theorem

Let $F$ be a rational cubic in **at least four
active variables**. If $F=0$ contains a rational
affine two-plane, then integer solubility is
decidable on every full rational lattice coset.
The plane can miss the coset. It need only be
promised, since one can enumerate it.
Neither the projective closure nor the leading
hypersurface has to be smooth.

The [four-variable decision](two-losses.md#decision-theorem)
handles the smallest case. In higher dimensions
use [the vanishing determinants](plane-cones.md#theorem)
and [the sign reductions](plane-signs.md#approximation-on-an-indefinite-fiber).
In particular we use
[the two-endpoint argument](plane-walls.md#real-lemma)
at the real place. What remains is to make sure
that, when that test passes, the ternary spinor
obstruction does not prevent the final
approximation, or else to give a different test.
The last case needs two choices of line made
with the same fixed reference.

Write $v$ for the normal direction, $x=h v$.
As in the cited reductions put
$$
 T=\begin{pmatrix}A&B\\B^t&C\end{pmatrix},\qquad
 M=\begin{pmatrix}T&b\\b^t&c\end{pmatrix},\quad
 b=\binom l J,\qquad f=\det A,\quad d=\det T,\quad H=\det M .
$$
Use $M$ on $(y,h,1)$, with $y$ a pair, and
assume $fdH\ne0$ as polynomials. The chosen
general line in the base is over the rationals,
retaining the indicated orbits, ranks, orders
and square tests by Hilbert irreducibility.
Its roots have the degrees of the corresponding
base divisors. All prime choices for the spinor
test on this line are made **before** choosing
the final slope. If they affect any sign in
[the selection](plane-signs.md#the-remaining-test),
make two choices at distinct primes with the
same label evaluations so their effect cancels.
Only finitely many tuples occur and the choices
below are available infinitely often.

## Rank at a generic divisor

Use the [rational hyperplane reduction](plane-signs.md#singularities-from-a-rational-hyperplane).
The following three facts record its consequences.

* At rank two of $T$ on a rational hyperplane
  dividing $H$, the order of $d$ there is one.
  In fact $b$ kills the kernel by $H=0$. If the
  order were higher the normal derivative would
  vanish on that rational kernel by the adjugate.
* At rank one of $T$ and rank two of $M$ the two
  matrices have the same kernel embedded at
  infinity, since otherwise the added row increases
  rank by two. The normal derivative on that
  binary kernel is nonsingular. A singular derivative
  would give order at least three of $d$, so
  the component would be rational linear by
  degree five. Its rational derivative kernel then
  gives the excluded singularity. The nonsingular
  derivative gives order two of both $d,H$ by
  elimination of their unit blocks. On a rational
  hyperplane its binary form has no null vector
  over the hyperplane function field, by the
  same reduction. The corresponding nonsquareness
  persists on the generic line, by the incidence
  description in the sign reductions.
* At rank one of $T$ and rank three of $M$ on
  a rational hyperplane the order of $H$ is
  one. Its kernel is the line in the binary
  kernel of $T$ killed by $b$, hence at infinity.
  Higher order again kills the derivative on it.

We have excluded rank zero of $T$ and ranks
below two of $M$ along divisors.

## Obtaining both evaluations

For an odd-order component of $H$ with $T$
of rank at least two, take a prime completely
split in the fixed fields of the specialized
line, including those splitting the binary unit
block of $T$ at a root. Take distance of order
one to this root. The stabilizer character $H$
is ramified. The split binary unit block
represents every required integral level with
the other coordinate fixed. Its two reflections
can have arbitrary unit spinor product, so
both signs occur. These operations preserve
integrality even with a pole in the other
centered coordinate. This is
[the odd-root calculation](plane-reduction.md#an-odd-root).

Next suppose $H=\kappa g_3^2$ for a cubic $g_3$.
For square $\kappa$ the sign is trivial. For
negative $\kappa$ both signs are available at
infinity since the selected ternary is indefinite.
For positive nonsquare $\kappa$ choose an odd-degree
component of $g_3$, of degree one or three.
On the specialized line take large odd degree-one
primes there nonsplit for $\kappa$, and order one
of the root difference. This is possible since
the root field has odd degree.

At rank three of $T$ we have a unimodular
ternary at positive even level valuation, giving
both signs by the hyperbolic plane. At rank two
the root of $d$ is simple, by degree five or the
first rank fact above. At rank one it is a
rational root since $f=0$ and $f$ has degree
two. Then $M$ has rank two by the third rank fact.
The kernel derivative is anisotropic by the
second. These are exactly the two situations
in [the even-divisor calculation](plane-reduction.md#an-even-divisor).

For precision at rank two the centered equation
over the local ring has the form
$$
            q_2[U]+p a z^2=p^{2j-1}n,\quad j\ge1 ,
$$
with unit binary block, $a,n$ units. The center
is integral since $b$ kills the kernel at the root.
The unit tests $-\det q_2,n/a$ have nonsquare
product $\kappa$ up to squares, so one is square
and there is an integral solution. At rank one
the equation is $a z^2+p q_2[U]=n$, with the
center again integral and $n$ a unit. Here
$q_2$ modulo $p$ is the binary kernel derivative
up to a scalar and congruence. Take the prime
nonsplit also for its negative determinant,
possible by the second rank fact and Chebotarev,
including the case of equal characters. Then
$n/a$ is square by the class $\kappa$. In
both ranks use one unit-norm reflection in the
unit block and one of order one in the other
block. They preserve integrality, and the
spinor norm of their product has odd valuation.

This proves the decision by the finite sign
test except where there is an odd-order
component of $H$ and all such components have
rank one of $T$.

## Two rank-one losses over a larger base

All the odd components divide $f$. Their total
reduced degree is even, hence two. Thus $f$ is
squarefree. At all its geometric components $T$
has rank one and $M$ rank three by the second
rank fact. In particular $\operatorname{adj}(A)B$
is divisible by $f$. A linear shear kills $B$,
and then $C$ is divisible by $f$. The data become
$$
             C=f L,\qquad d=f^2L,\qquad H=-\mu f g^2
$$
with $L$ nonzero linear, $g$ a nonzero quadratic
and $\mu\in\mathbb Q^\times$. If on a component
of $g$ off $f$ the class $-\mu f$ is nonsquare,
preserve this on the general line. At a degree-one
orientation with $-\mu f$ nonsquare in reduction,
take order one in the reduced component.
Use the preceding even-order calculation at
rank three, or at rank two when $L$ vanishes.
In the latter case $d$ has a simple root. The
same prime choices in pairs suffice. This again
finishes by the sign test.

We may now assume that **on each component of
$g$ off $f$ the class $-\mu f$ is square**.
We give a separate finite procedure, with
no reliance on a sign switch. All these square
conditions and generic ranks persist on general
lines. Indeed the square identities hold on
the open of each component where their exhibited
functions are regular and nonzero. A general
line avoids the other loci of codimension at
least two.

### One fixed reference for two varying lines

On $L(v)=1$ put
$$
 U=A y+l,\quad W=C h+J,\quad Z=g .
$$
The equation after multiplication by $C$ is
$$
                  W^2-\mu Z^2+\operatorname{adj}(A(v))[U]=0,  \tag{1}
$$
by the [completion identity](two-losses.md#a-rational-three-space-of-references).
Take $b'=(W,Z,U)$ projectively, with $Z\ne0$,
rescaling to $Z=g(v)$ when inverting the formula.
The adjugate is **linear** in $v$.

Choose once a rational point $(v_0,b_0)$ of
(1) on the good open with $T(v_0)$ indefinite
and $\operatorname{adj}(A(w))[U_0]$ nonzero
as a polynomial on $w\in\ker L$. To justify
this, $A$ has span at least two by squarefree
$f$. Over a general real indefinite direction
there are smooth affine points and they are
Zariski dense on that quadric. Its homogeneous
form does not divide the indicated nonzero
quadratic in $U_0$. Thus this real open is
nonempty. Solve (1) for one of the direction
coordinates with nonzero coefficient. The
result is a rational parametrization with
ordinary approximation, so we can take the
point rational and general. In particular
the line conditions below are general through
$v_0$ by projection from this point in the base.

Use
$$
   v=v_0+\rho w,\quad w\in\ker L,\qquad
   b'=b_0+\lambda a,\quad a\in\mathbb A^4,\qquad
   \rho=\frac{\mu Z^2-W^2-\operatorname{adj}(A(v_0))[U]}
                    {\operatorname{adj}(A(w))[U]} .           \tag{2}
$$
At $\lambda=0$ the first direction and its
affine reference are **independent of both
$w$ and $a$**. For a general $w$ the first
line has the rank and square properties of
[the four-variable line argument](two-losses.md#good-primes-of-the-selected-line).
This applies also at the direction $L=0$ using
a regular primitive representative. In detail,
at $f=0$ the linear row on the binary kernel
survives, so there is a smooth affine section.
At $g=0$ off $f$ the leading stabilizer class
is square. At $L=0$ there the binary-plus-unary
equation with simple root has integral points
whenever there is a rational reference, by
the opposite valuation parities in that argument.
At $H\ne0$ a projective specialization of a
reference suffices for the smooth affine section.
Consequently the two alternatives of
[the line sign principle](line-spinor.md#conditions-on-a-general-line)
hold over $\mathbb Q(w,a)$ and at all general
specializations. In this application the roots
for the corrections are in **$\lambda$**, with
$w,a$ fixed.

Use [the corrected sign test](line-spinor.md#finite-test-and-construction)
with $(w,a)$ in place of $a$. Its proof is
unchanged for sufficiency. The finite extra
sign computation is on this enlarged affine
parameter space. Choose rational $(w,a)$ by
approximation and treat all their new bad
primes near $\lambda=0$ by the fixed reference.
At all good primes the normalized tame symbols
give positive corrected sign on integral outputs.
Use the same extra split prime for a pole in
$\lambda$ to meet the real conditions and
conclude by the fixed ternary theorem.
The real sign argument also applies. Either
a real indefinite open has $H<0$, giving both
signs, or the corrected sign on every general
real line is positive. In the first case the
desired real open is accessible in (2) by
choosing $w$ through the desired direction
and $b'$ a general real point of its quadric.

### Necessity including the exceptional locus

Here we justify the extra variables in the
formal arc argument. On a dense open the
space of parameters $(w,a,\lambda)$ together
with an actual affine point $Y=(y,h,1)$ of
the corresponding quadric is birational to
the original cubic times a rational five-space.

Indeed start with $x=h v$ on the cubic with
$h=L(x)\ne0$. Choose a nonzero free $\rho$,
then $w=(v-v_0)/\rho$. Choose an independent
reference on the quadric over $v$. This uses
two rational parameters by projection from
the actual point, and the reference becomes
$b'$ by (1). Take its free vector scale,
and a nonzero free $\lambda$, then
$a=(b'-b_0)/\lambda$. These operations are
invertible on dense opens using (2). All the
generality conditions used in the test can
therefore be imposed, including nonzero
pairing of reference with actual point.
One can even specialize the five free
parameters to rational constants keeping
the required opens generically on the cubic.

Now transfer the finitely many symbols to
rational functions by [the trace calculation](moving-symbols.md#replacing-a-field-by-rational-functions)
and apply [the formal arc lemma](moving-symbols.md#approaching-points-outside-the-open)
to those functions. This is legitimate even
if the original lattice point has $x=0$ or a
direction with zero determinant. The additional
parameters have no integrality requirement.
We get the required sign product, with the
real choice replaceable as above. The isolated
singularities and singular component exceptions
were already treated. This proves necessity and
finishes the theorem.

[The reference check](plane_moves.py) tests
(1), (2) and the fixed value for a varying
first line. The [boundary computations](plane_walls.py)
and [tame evaluations](line_spinor.py) test
the two supporting steps.
