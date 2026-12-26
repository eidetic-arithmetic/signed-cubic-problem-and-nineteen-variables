# Local lines after quadratic extensions

## Replacement theorem

Let $D:C=0$ be a smooth cubic in $\mathbb P^{n-1}$
over $\mathbb Q$, with a rational point. Assume
$n\ge7$. Let $p$ be a finite prime such that $D$
contains a line over **a tower of quadratic extensions
of $\mathbb Q_p$**, possibly of length zero.

In the closure of $D(\mathbb Q)$ in any finite
product of local point sets one can replace the
component at $p$ arbitrarily while keeping every
other component fixed. In fact there is a dominant
rational map from affine space over $\mathbb Q$
whose local image at $p$ is dense in $D(\mathbb Q_p)$.

In particular a rational line is unnecessary, as is
a $\mathbb Q_p$-line. This gives the [integral
criterion below](#an-integral-criterion), including
a seven-variable example in which **all lower
terms are arbitrary** and there is no 2-adic
line at infinity. When $C$ splits as in the
[split theorem](split.md#theorem), local tests
suffice in place of the initial rational point.

The local argument uses a quadratic extension in
two ways. One splits a binary quadratic on a line.
The other makes the two residual intersections
of a line through a target approach the target
itself. This lets the argument descend through
ramified extensions and at primes of bad reduction.

## Three tangents over the larger field

Write $H_a=\ker dC_a$ for the projective tangent
hyperplane and $Q_a(w)=dC_w(a)$ for the quadratic
Taylor term. The restriction of $Q_a$ to $H_a$
descends to the tangent quotient by $a$.
By [the Gauss map argument](smooth-secants.md#a-parametrization-with-control-of-bad-reductions)
the Gauss map is finite, the locus where this
second form vanishes identically is finite, and
$Y_a=D\cap H_a$ is geometrically integral.
Indeed its singular set is finite while a reducible
or multiple cubic section would be singular in
positive dimension. Away from the exceptional
finite set of $a$, taking the third intersection
of a tangent line from $a$ parametrizes a dense
open of $Y_a$. The image over a local field is
dense at every smooth local point of $Y_a$,
by the local implicit function theorem and
Zariski density of every smooth neighborhood.

Take a fixed dominant rational parametrization of
$D$ over $\mathbb Q$, for instance [the conjugate
tangent parametrization](smooth-secants.md#conjugate-tangent-sections).
Follow it by three successive free tangent operations.
This is a single rational map $\Phi$. For example
with center $a$ use independent arbitrary vectors
$u,v$, put $w=dC_a(u)v-dC_a(v)u$ and take
$C(w)a-Q_a(w)w$. Thus no fixed tangent chart is
required. At a center in the local image closure
one may take limits of the next tangent operation
at all proper input lines, then take limits again
to include every smooth point of $Y_a$ when the
second form is nonzero.

Let $k=\mathbb Q_p$ and let $k'$ in a quadratic
tower over $k$ contain a line $L$ of $D$. Enlarge
to $k''$ by adjoining square roots of representatives
of all square classes of $k'$, a finite extension
by a further quadratic tower. We claim that the
closure of the $k''$-image of $\Phi$ contains
a full $k''$-open neighborhood of each **general**
$k$-point $P$ of $D$. Here general means outside
a fixed proper geometric closed subset.

On $L$ solve
$$
                              dC_B(P)=0.                         \tag{1}
$$
The binary quadratics obtained as $P$ varies
linearly have no common zero since $D$ is smooth.
Their system contains a squarefree member. The
discriminant as a function of $P$ is a nonzero
quadratic and cannot vanish identically on $D$.
Thus for general $P$ there are two simple roots
over $k''$. We may require them to avoid the
finite exceptional locus by excluding its tangent
hyperplanes. Also $P$ is a smooth point of $Y_B$:
the incidence with the Gauss images of $P,B$
equal has dimension at most one by finiteness.
All these conditions and one simple root persist
in a $k''$-neighborhood of $P$.

Choose a general point $R$ in the initial
parametrization over $k''$, and let
$A=H_R\cap L$. It can avoid any prescribed finite
set since no fixed point of $L$ belongs to all
the $H_R$ (otherwise $C$ has a dead direction).
We may require $A$ ordinary for the tangent
parametrization, $A$ smooth on $Y_R$, and $B$
smooth on $Y_A$. Indeed the bad Gauss coincidences
are avoided by the same dimension and finiteness
arguments. Since $L\subset H_A$, the three steps
$$
                    R\longrightarrow A\longrightarrow B
                               \longrightarrow P
$$
are now available in the local closure, in that
order. They work also on the indicated neighborhood,
proving the claim and dominance.

## Coalescing conjugate intersections

Let $K'/K$ be any quadratic step between local
fields in this tower. At the general $k$-point $P$
the second form is nondegenerate, by generic
separability of the finite Gauss map in characteristic
zero. It has $n-2\ge5$ variables and hence has a
nonzero isotropic vector over $k$ by [Milne, Class Field Theory VIII,
Corollary 3.10](https://www.jmilne.org/math/CourseNotes/CFT.pdf),
also at two. Choose a lift
$w$ of such a vector with $C(w)\ne0$.
Indeed the smooth isotropic quadric has dense
rational points, and divisibility of the tangent
cubic by its second form would contradict
integrality of $Y_P$. In particular
$$
            dC_P(w)=Q_P(w)=0,\qquad C(w)\ne0 .
$$
The two equations have independent differentials
in the direction variable $w$, since the form
on the tangent quotient is nondegenerate.

Write $K'=K(\sqrt d)$. For nonzero $\rho\in K$
sufficiently small solve near $w$ for $h$ with
$$
     Q_P(h)=0,\qquad dC_P(h)+d\rho^2 C(h)=0 .
$$
This is the implicit function theorem at $\rho=0$.
Now
$$
             C(P+t h)=t C(h)(t^2-d\rho^2).
$$
The two conjugate intersections are distinct,
approach $P$ over $K'$, and have third point
$P$. Fix a sufficiently small $\rho$. The same
construction works as $P$ varies in a small
$K$-open neighborhood, with the conjugate points
still in any given $K'$-neighborhood of the original
point. This step is where isotropy is used.

## Descent of the map

Realize the chosen local tower by a tower of
quadratic number fields starting at $\mathbb Q$,
using approximation to a representative of the
desired nonsquare at each stage. Here each successive
field is quadratic over its predecessor. The chosen
prime has a single extension at every stage.
At the top use $\Phi$. At each descent replace
each parameter by two parameters in a basis of the
quadratic extension, and take the third intersection
through the output and its conjugate. This is a
rational map over the smaller field. Over an
algebraic closure the two parameter sets become
independent, so dominance persists by birationality
of the third-point involution at a general point.

Suppose the upper map has image closure containing
a local neighborhood of $P$. Use the two conjugate
points just constructed within it. Approximate one
by the upper map. Its conjugate is then approximated
automatically, and the third-intersection formula
is continuous here. This proves that the image
closure of the next map contains a neighborhood
of $P$ over the lower field. The maps are fixed
independently of $P$, since the small perturbations
were used only to test their images. Induction
gives a rational map over $\mathbb Q$ with dense
local image at $p$. General local points suffice
by smoothness.

For completeness, write $\tau_U$ for the third
point through $U$. To replace $R_p$ by $T_p$ choose
a general intermediate point $S_p$ and take centers
$V_p=\tau_{R_p}(S_p)$, $U_p=\tau_{T_p}(S_p)$.
The composite $\tau_{U_p}\tau_{V_p}$ makes the
replacement. General transverse chords exist at
any smooth input since both polar equations are
proper on $D$. Approximate the two centers by
the map just obtained. At all other places use
identical general parameters for both centers, so
the two involutions cancel there. Weak approximation
in the two sets of parameters and then the chord
formulas on rational points give the desired tuple
in the closure. This is the
[two-center argument](good-secants.md#replacing-one-component)
without a reduction hypothesis.

## An integral criterion

Let $F=C+Q+\ell+c$ be an integral cubic with $D$
as in the theorem. Let $\mathcal L$ be a full
integral lattice coset. Suppose we have a rational
direction $v\in D$ whose real component contains
a point of indefinite second fundamental form.
Allow at any finite list of primes satisfying the
line hypothesis **arbitrary local directions**
$a_p\in D(\mathbb Q_p)$, using $a_p=v$ elsewhere.
Suppose there are $Z_p\in\mathcal L_p$ satisfying
$$
          F(Z_p)=0,\qquad dC_{a_p}(Z_p)+Q(a_p)=0,               \tag{2}
$$
with independent affine differentials of the two
equations. Then there are Zariski dense integral
solutions in the coset, approximating $Z_p$ at
any finite set of primes.

Indeed the [uniform good-prime argument](moving.md#the-local-conditions-persist)
needs only $D$ smooth. At the exceptions and
specified places the local open conditions persist
by transversality. Perform the replacements there
while keeping the real component, then choose a
rational direction in these neighborhoods. Apply
[the moving tangent theorem](moving.md#theorem)
if the projective closure is not a cone.

For the cone case $F=C(x-b)$ with rational vertex
$b$, the tangent test still suffices. Move the
rational direction as in the moving theorem, keeping
all open conditions, and use the geometrically
integral tangent section on $D$. In affine variables
about $b$ it is the cone on $Y_a$. Its equation
in the tangent space is linear in the coordinate
along $a$, with nonzero quadratic coefficient for
general $a$. Thus it is rational. Obtain rational
points simultaneously close to the specified smooth
local points and to smooth integral points at all
lattice and denominator primes (including those of
$b$). A dilation centered at $b$ with integer
factor clearing the remaining denominators and
sufficiently close to one at the old places gives
integral points of the required type. This gives
density on the section by adding an arbitrary open
condition at a smooth point at one more place,
or by avoiding proper subvarieties before dilating
and then avoiding the finitely many exceptional
dilations. Vary the direction as before. A cone
vertex must be affine by smoothness at infinity
and is unique since a difference of vertices
would give a dead direction, so it is rational.

If lines after quadratic extensions are available
at every prime, the same criterion permits any
local directions throughout. Only finitely many
are needed. Also one need only have **some**
rational point initially. To see the real claim,
choose a general real point with indefinite
nondegenerate second form, and repeat the local
proof over $\mathbb R$ with $\mathbb C$ at the top.
A complex line exists, and the conjugate construction
uses $d=-1$. The resulting map gives rational
points in the indefinite open. Such an open exists.
A general real cubic surface section is smooth,
has a real line by the odd number 27 of geometric
lines, and has saddle points on the line by
[the nonparabolic line calculation](four-moving.md#theorem).
At such a point the full second form is indefinite.
Perturb to nondegeneracy by generic Gauss rank.
This proves the assertion. To recall why the line
count is 27, the [Grassmannian differential](moving.md#the-lines-through-a-general-point-of-the-boundary)
makes the universal incidence finite étale over
the connected smooth cubic surface locus in
characteristic zero. On the Fermat member the
Vandermonde argument for four cubes of linear
forms gives three pairings with nine lines each.

## Every lower perturbation of a seven-variable cubic

In seven variables define
$$
 \begin{aligned}
 G &= x^2y+xz^2+y^2z+t^3+t^2w+t^2y+twz
                         +w^3+w^2y+w^2z+wz^2,\\
 J &= u^3+u^2v+v^3,\\
 C &= G+2J+2H(y,z,w,t,u,v)
 \end{aligned}
$$
where $H$ is any integral homogeneous cubic with
$H(0,0,0,0,u,v)$ even coefficientwise. Require
$D$ smooth in characteristic zero. Then **every**
integral polynomial with leading form $C$ represents
**every integer**, with Zariski dense solutions on
each level. No member has even a $\mathbb Q_2$-line
on $D$. The example $H=z^3+uz^2$ is smooth and
does not split as a sum in disjoint nonempty
variable sets even over $\mathbb C$.

Take the rational direction $e_x$. It has
tangent condition $y=0$ at infinity and quadratic
term $z^2$ on the tangent space. It lies on a real
line by setting $y=z=0$ and taking a nonzero real
zero of the remaining odd form in four variables.
For any desired level absorb the integer in
the constant term of $F$. At each odd prime (2)
fixes $y$ integrally. The remaining equation is
linear in $x$ with coefficient $z^2$ plus an affine
linear form in the other variables. Make it a unit
by choice of $z$ modulo $p$, and solve for $x$.
Independence of the gradients follows from this unit.

At two the reduction is $G$. It cuts out a smooth
cubic in $\mathbb P^4$ and has no $\mathbb F_2$-line.
A $\mathbb Q_2$-line on $D$ would give a saturated
rank-two lattice whose reduction projects injectively
to the five $G$ coordinates. Indeed a primitive
vector with those five coordinates even would have
$G=0\bmod8$, $H=0\bmod2$ and $J$ odd, impossible.
Thus a binary restriction of $G$ on independent
vectors would vanish **as a polynomial**, excluded
by the two polar coefficients in the calculation
below.

In $\mathbb F_4$ write $\omega^2+\omega+1=0$.
A line on the five-coordinate reduction has basis
$$
             (0,0,1,\omega,0),\qquad
             (1,\omega^2,0,\omega,0).
$$
Append two zero coordinates. The four line equations
have surjective differential there even on the
first five coordinates, by the
[Grassmannian calculation](moving.md#the-lines-through-a-general-point-of-the-boundary)
which works in characteristic two. Thus the line
lifts over the unramified quadratic extension.

For the 2-adic direction in (2) lift $e_z\bmod2$,
possible by the unit $x$ derivative. The tangent
linear part reduces to $x+w$ and the quadratic
Taylor term to
$$
                              tw+w^2+y^2 .
$$
On the affine tangent hyperplane eliminate $x$.
Use a basis with the lifted direction as one member,
reducing to the $z$ direction. In that slot the
equation is linear, with coefficient reducing to the
displayed quadratic plus an affine linear function.
It can always be made odd since the $tw$ coefficient
is one even as a function on the binary grid.
Thus we again have (2) transversely. Apply the
integral criterion with replacement only at two.

For the specified $H$, the gradient charts are
empty in projective space modulo five. Modulo seven
the constant matrices $M$ with
$\operatorname{Hess}(C)M=M^{\rm t}\operatorname{Hess}(C)$
form a space of dimension one. The same holds in
characteristic zero by minors and the scalar
solutions. A splitting would give a nonscalar
projection satisfying this identity.

[The verifier](tower_lines.py) computes the charts,
the nine $\mathbb F_2$-points of $G$ and both polar
coefficients on all distinct pairs, the indicated
$\mathbb F_4$-line, the tangent coefficients and
the matrix dimension. It also tests the quadratic
descent equations with a simple triple contact.
