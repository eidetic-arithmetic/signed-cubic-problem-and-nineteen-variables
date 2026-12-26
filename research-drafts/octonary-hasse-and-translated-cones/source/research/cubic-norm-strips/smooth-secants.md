# Reflected sections of smooth boundaries

## Theorem

Let $F$ be a rational cubic in $n\ge5$ variables with smooth
leading hypersurface $D=\{C=0\}\subset\mathbb P^{n-1}$. Suppose
its projective closure $X$ is not a cone over $D$. Use an
arbitrary full lattice coset $\mathcal L$ and
[polar and reflection notation](secants.md#the-reflection)
$$
  L_a(Y)=dF_a(Y),\qquad R_a(Y)=dF_Y(a),\qquad
             \tau_a(Y)=Y-\frac{R_a(Y)}{L_a(Y)}a .
$$
Here $F$ is homogenized, $a\in D$ and the affine coordinate
is $T=1$.

Suppose $v\in D(\mathbb Q)$ meets two conditions.

1. The real component of $v$ contains a point of indefinite
   second fundamental form.
2. At every prime there is a direction $b\in D(\mathbb Q_p)$
   with $L_v(b)=0$, $L_b(v)\ne0$ and a transverse solution
   $Y$ over $\mathbb Q_p$ of
   $$
           F(Y)=L_b(Y)=0,\qquad L_v(Y)=m\ne0
   $$
   for some $m\in\mathbb Q_p^\times$, such that
   $\tau_v(Y)\in\mathcal L_p$. Transverse means the three
   differentials in affine variables are independent.

Then the integral solutions of $F=0$ in $\mathcal L$ are
Zariski dense. One can approximate any specified finite
list of the **outputs** $\tau_v(Y)$ in (2).
The conditions are effective for a supplied $v$.
The direction $b$ and value $m$ in the hypothesis can vary
independently from place to place.

This criterion complements [the direct tangent criterion](moving.md#theorem).
In the [five-variable example](#a-smooth-box-with-no-direct-tangent)
no smooth direction at all meets the direct condition at
three. In dimension five use the [two Dedekind-zeta results](frobenius.md#inputs-and-ranges)
via the shifted binary decision.

## A parametrization with control of bad reductions

Write $\gamma(d)=dC_d$ for the projective Gauss map of $D$.
It is finite by ampleness, and generically of full differential
rank by characteristic zero. The locus $E$ where the entire
second form on the tangent quotient vanishes is finite.
Indeed the second form is the differential of the Gauss
map and its restriction to a curve cannot vanish identically
by finiteness and separability. Call these the exceptional
directions. We require a rational $a$ near suitable local
directions and **off $E$ modulo all other large primes**.
We give the parametrization and the avoidance proof because
dominance over the rationals alone would not imply this.

### Conjugate tangent sections

For any smooth cubic $D$ as above and rational seed $v$
there is a dominant rational map $\Phi_v$ from projective
space given by formulas of bounded degree. The explicit
formulas give dominant reductions at all sufficiently large
good primes, uniformly in the seed. First work geometrically
in characteristic zero.

Take a line through $v$ with two further points $x,y$.
A general such line has three distinct points. Indeed
through a general $x\in D$ the chord with $v$ is transverse
at both ends, since $L_v$ and $R_v$ on $D$ have smaller
degree and are nonzero. The latter is nonzero since $D$
is smooth. Both $x$ and $y$ vary dominantly by the chord
involution. The projective tangent section $D_x=D\cap T_xD$
is geometrically integral. Its singular locus is finite by
finiteness of $\gamma$, whereas a reducible cubic hypersurface
in $\mathbb P^{n-2}$ has singular locus of dimension at least
$n-4\ge1$. The same applies to $D_y$. For general $x$ its
tangent section is parametrized by taking the third intersection
of a general line in $T_xD$ through $x$, since the second
form there is nonzero.

Choose general $r\in D_x$, $s\in D_y$ by these parametrizations
and take the third point of the line $rs$. This last map is
dominant on $D$. Here are details. For a general $x$, the
Gauss image of $D_x$ spans at least a projective three-space.
Otherwise for $n\ge5$ there are at least two independent
vectors annihilated by every normal along $D_x$. Take a
nonzero such vector $z$ in $T_xD$. The derivative along $z$
of the restriction of $C$ to $T_xD$ vanishes identically,
by degree and integrality of $D_x$. The section is a cone
with vertex $z$ and is singular also at $x$. Unless $z$
is proportional to $x$ it would be singular on a line.
Proportionality contradicts the nonzero second form at $x$.

Thus $\gamma(x),\gamma(y),\gamma(r),\gamma(s)$ are linearly
independent for a general pair. The line $rs$ is transverse
at $r,s$ since $D_y,D_x$ span their hyperplanes and the
Gauss map is finite. Project modulo the vector span of
$r,s$. The affine cone tangent spaces at $r$ to $D_x$ and
at $s$ to $D_y$ project to hyperplanes. Their annihilators
belong respectively to the spans of the first and third,
and the second and fourth normals. Hence the projected
spaces together fill the quotient. The differential of the
third point modulo the chord is the sum of these two maps
with nonzero scalar coefficients, by differentiating its
linear expression in $r,s$. The target tangent space projects
isomorphically there by transversality, proving dominance.

To do this over the ground field take the two nonzero roots $t$
of $C(v+t w)=0$ for general $w$. For $x=v+t w$ set
$$
      d=L_x(v)(M+tN)-L_x(M+tN)v,\qquad
             r=C(d)x-R_x(d)d
$$
in the coordinates at infinity. Independent input vectors
$M,N$ give independent tangent vectors at the two roots by
interpolation. The other root gives $s$. The third point is
represented by $L_s(r)r-L_r(s)s$. Divide by the difference
of the two roots, express the symmetric result in the
coefficients of the quadratic and clear denominators.
This gives the promised map over the ground field.
Homogenize the parameter space. The construction and
dominance persist uniformly in good characteristic outside
a fixed finite set. One way to see uniformity is that
nonvanishing of the denominators as polynomials and full
rank of a projective Jacobian minor somewhere are finite
constructible tests on the seed. Their failure has empty
geometric fiber in characteristic zero. Elimination and
clearing denominators excludes just finitely many primes.

### Avoiding exceptional reductions while retaining neighborhoods

At all sufficiently large good primes **every** direction
reducing outside $E$ admits the local construction (2).
Indeed $R_a$ is nonzero on the tangent quotient, and
$$
             b=w-C(w)a/R_a(w),\qquad
      w\in(\ker L_a\cap\{T=0\})/\langle a\rangle                       \tag{3}
$$
in fixed lifts gives an image of dimension $n-3$. It is
not contained in the finite exceptional locus. Choose a
residue with $R_a(w)\ne0$ and $b$ nonexceptional by avoiding
bounded-degree polynomials, then lift by (3). We have
$L_b(a)$ a unit. On $L_b=0$ the coefficient along $b$ has
nonzero quadratic part, and $L_a$ has nonzero linear part on
the quotient. Take both units and solve along $b$, as in
[the unit argument](secants.md#when-qu-is-a-unit).
This uses just good coordinates and the full lattice
outside the specified primes. All reduction bounds can be
computed by elimination, spreading out the finite exceptional
set and taking primes larger than the degrees of the avoidance
polynomials. In particular (2) itself is effective. For the
fixed $v$ the nonzero second form needed in (3) is necessary
by $L_b(v)\ne0$ and is then nonzero modulo all but a computable
finite list. The remaining places use local field decision.
The real condition uses semialgebraic components.

Collect the initial exceptions, including all fixed
uniform bounds, in $S$. By the parametrization (3) and
transversality, the prescribed local conditions are open
in the first direction near $v$. We can take a rational
$v_1$ retaining all these conditions and lying in a general
real open of indefinite points in the given component.
This is [movement in the real component](moving.md#moving-a-rational-direction-at-the-real-place),
using $\Phi_v$ for the dominant map.

Write $\sigma_P$ for the third-point involution on $D$
through $P$. Choose a rational parameter $s_0$ general for
$\Phi_v$ and put
$$
          P=\sigma_{v_1}(\Phi_v(s_0)),\qquad
                         \psi=\sigma_P\circ\Phi_v .
$$
The point $P$ can be taken general by dominance and the
birational involution. The map $\psi$ is submersive at
$s_0$ with $\psi(s_0)=v_1$. For every geometric $e\in E$
the chord $Pe$ can be required transverse with
$\sigma_P(e)$ in the open where the fibers of $\Phi_v$
have their expected dimension. Indeed, for each $e$ the
map of $P$ to that point is also birational. In particular
any parameter mapping to $e$ where both steps are defined
lies in codimension at least two.

For completeness, consider divisors on which the chord
formula might have a common factor. For $\Phi_v$ first
cancel the polynomial gcd so its indeterminacy has
codimension at least two. The chord through a fixed $P$
on $D$ is undefined only at $P$ and points on lines
through $P$, apart from removable indeterminacy. That
locus has codimension at least two for general $P$, since
in the integral tangent section of $P$ the quadratic
$R_P$ is not identically zero. The inverse image also
has codimension at least two for general $P$. In fact
for **each fixed** $z\in D$, the possible centers $P$
with $P=z$ or $Pz$ a line in $D$ have codimension at
least one, and at least two unless $z\in E$. Stratify
parameters according as $\Phi_v$ is in $E$ or outside.
The former stratum has codimension at least one by
dominance. Applying the two bounds and projecting the
incidence to $P$ proves the claim. Thus the indeterminacy
and forbidden reductions of $\psi$ are covered by a
codimension-two closed set in its projective parameters.

Use homogeneous coordinates for $\psi$ with integral primitive
coefficient tuple after cancelling common polynomial factors.
At every sufficiently large prime **independently of the
chosen rational $P$**, this tuple has dominant reduction.
Indeed in the raw formulas use primitive coordinates for
$v,P$. The inner map has dominant reduction by the uniform
calculation, and the chord through any reduced $P$ is a
birational involution by generic transversality. Hence the
raw tuple is nonzero and dominant there. Cancelling common
factors preserves dominance by Gauss's lemma. Its degree
is bounded independently of $P$. A residue mapping outside
$E$ therefore exists at each such prime, using the fixed
degree bounds. This also handles primes where the chosen
model of the parameter exclusions has worse reduction.
One can define the exclusions directly by substituting
the primitive tuple in homogeneous equations for $E$ and
including the common zero locus of the tuple.

## Choosing the final pair and level

Near a fixed general real saddle $a$, a neighboring $b$
of (3) can be chosen to leave a nondegenerate indefinite
second form of rank $n-3$ on
$$
                  (\ker L_a\cap\ker L_b\cap\{T=0\})/\langle b\rangle.
$$
When $n=5$ one may also choose a definite restriction.
For the version with $a$ fixed, use the coordinates of
[the signature calculation](secants.md#parameters-and-real-signature)
centered at $a$. Then $b=(1,w,0)$ with $Q_0(w)+P^*(w)=0$.
Use $w=\delta w_0+O(\delta^2)$ near an isotropic $w_0$
off the cubic, as there. We have
$L_b(a)=-P^*(w)$ of either sign. In coordinates centered
at $b$ varying smoothly near $a$, the same dual calculation
gives normal squared length $4L_b(a)+O(\delta^4)$ in the
normalization where the transverse term is $r^2z$.
Indeed $z=L_b(a)$ up to the smooth rescaling of the lift
of $a$ tending to one. Thus the sign removed can be chosen.

In dimension five take a rational $b$ of the definite
kind with $a=v_1$, using (3). At a new large prime the
negative discriminant is a nonsquare unit. We can insist
on good reduction there with $L_b(v_1)$ a unit. The unit
argument gives the local open property. Include that
neighborhood as well. The first direction can remain
near $v_1$ at all specified primes and at the real place.

Take $a=\psi(s)$ by [integral line avoidance](definite.md#one-rational-direction)
on its homogeneous parameter space, near $s_0$ at the
specified places, off the parameter exclusions modulo every
other prime. Use the real open for the indefinite restriction
and impose all needed generic conditions on $a$.
The argument applies since at every further prime a
permitted residue exists as proved above. We use a primitive
integral representative of $a$. This gives the local open
property everywhere.

For general $a$ the scheme of lines $W_a$ is a smooth
geometrically integral complete intersection of degrees
two and three of dimension $n-4$, with transverse hyperplane
section at infinity by [the lines theorem](moving.md#the-lines-through-a-general-point-of-the-boundary).
In particular it spans. Now choose $b$ by (3) following
[the second direction argument](secants.md#choosing-the-second-direction).
The exclusion $R_a(w)=C(w)=0$ has codimension two by the
line scheme at infinity, and the exceptional locus in (3)
is finite in the projective parameters. Collision of the
directions at new primes is allowed by the same proof,
since the smooth $W_a$ has positive dimension. Retain the
finite and real conditions, including the auxiliary prime
in dimension five.

As in [the extra hyperplane argument](secants.md#lines-and-their-extra-hyperplane),
for general $b$ varying $a$ and $m$ gives the full generic
hyperplane system $L_a=mT$ on $W_b$. The proof there uses
the full generic Gauss rank, the nonzero pairing $L_b(a)$
and dominance of the pair family over both factors. The
last assertion follows from (3) and the local real
construction (also with $b$ fixed). In dimensions at least
six choose the pair in the open giving a geometrically
integral affine section of $W_b$ for general $m$ by Bertini.
Use [the four-equation lift](secants.md#fixing-the-denominator-and-finishing)
to obtain the full progression of allowed $m$, avoiding the
finitely many geometric exceptions. The final slot has
indefinite coefficient of rank $n-3\ge3$. The full unit
test and integral construction there apply, as the
coefficient has at most one critical point and its common
zero set with the remainder has positive dimension.

In dimension five use instead [the sextic pencil](rank-four.md#the-six-points-as-the-denominator-varies)
and [its specialization on the progression](rank-four.md#second-direction-and-specialization).
All inputs to that argument hold here, including the
transverse six points at infinity. We obtain the full
$S_6$ action and a real nonsplit binary coefficient with
nonzero critical value. Thus the automatic shifted test
applies again. In every case reflection gives the desired
point in the original lattice coset.

We finish by proving density as the sections vary. The constructed points are dense in each
chosen section by the approximation in the last slot.
With $a,b$ fixed we have infinitely many $m$. Their reflected
images are dense in the reflection of $F=L_b=0$ on
$L_a\ne0$, since this tangent section is integral by the
nonzero quadratic coefficient of rank at least three and
the line scheme description. For a fixed $a$ we may take
infinitely many distinct $b$ giving distinct tangent
hyperplanes since the Gauss map of $D$ is finite.
The integral tangent sections are distinct as they span
their hyperplanes. Applying the fixed birational reflection
to their dense union proves Zariski density on $F=0$.

## A smooth box with no direct tangent

In five variables define
$$
 \begin{aligned}
  G &= x^2y+x(z^2-w^2)+y^3+yz^2+w^3,\\
  Q &= x^2+y^2+3z^2+3w^2+t^2,\\
  F &= t^3+27(G+Q+3x+z).
 \end{aligned}
$$
The boundary and projective closure are smooth by checking
the projective gradient ideals modulo seven. Both properties
lift to characteristic zero by properness. Take the full box
of points divisible by nine. It contains the origin.
We prove there are Zariski dense solutions in it, even
in arbitrarily small congruence neighborhoods of the origin.

Let $v$ and $b$ be the unit vectors of $x$ and $z$.
The second form at $v$ contains the two signs from $z^2-w^2$.
We have
$$
       L_v=27(y+T),\qquad L_b=27(x+y+3T).
$$
In particular $L_v(b)=0$, $L_b(v)=27$. At the affine
point $Y=-3v$ we have $F=L_b=0$, $L_v=27$,
$R_b=27$, $R_v=-81$. Thus (2) holds transversely with
output zero at every prime. Apply the theorem.

For any primitive integral direction $u$ over $\mathbb Z_3$
on $D$, the $t$ coordinate is divisible by three. The
other four coordinates are primitive. Necessarily
$v_3(Q(u))\le1$, since divisibility by nine forces first
$x,y$ and then $z,w$ to vanish modulo three. Every component
of $dC_u$ is divisible by $27$. Consequently for every
point $Z$ in the box the term $dC_u(Z)$ is divisible by
$3^5$ while $27Q(u)$ has order at most four. The direct
tangent equation $dC_u(Z)+27Q(u)=0$ never holds, even
without imposing $F(Z)=0$.

[The checks](smooth_secants.py) include every projective
chart at seven, 6,480 primitive quaternary residue vectors
modulo nine, the reflected point and a finite-field chord
with four independent normals.
