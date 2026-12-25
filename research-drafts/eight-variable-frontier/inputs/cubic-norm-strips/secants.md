# Reflecting a tangent section on a fixed denominator

## A rank-five theorem

Let $q$ be positive definite of rank five in $x=(x_1,\ldots,x_5)$.
Consider
$$
             F(x,h)=h(q(x)+c)+P_3(x)+P_2(x)+P_1(x)+P_0            \tag{1}
$$
over the rationals, with the $P_i$ homogeneous of degree $i$.
Write $Q=q+cT^2$ and $P=\sum P_i T^{3-i}$. Suppose

* $P_3$ modulo $q$ is nonzero with **no rational linear factor**,
* $P$ modulo $Q$ is geometrically prime.

For a full lattice coset in the six variables, smooth local
solubility at every finite place implies Zariski dense integral
solutions in the coset. One can prescribe arbitrary neighborhoods
of the smooth local points at finitely many places. Solubility
is decidable including singular points, by the [singular prime
lemma](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L1-L88) and parallel searches for
an integral solution and a prime without a smooth solution in
the coset.

These are tests on the given polynomials, by factorization on
the quadrics or elimination as in [the rank-six proof](definite.md#separating-the-cases).
Equivalently for the second test, the complete intersection
$Q=P=0$ in $\mathbb P^5$ should be geometrically integral.
The result applies with arbitrary additional base variables
when the two hypotheses hold generically as in the [specialization
step](definite.md#separating-the-cases), with the first hypothesis
still imposed on the cubic in $x$ alone.

A single tangent need not work, even on a family covered by
this theorem. See the [obstruction at three](#a-box-missed-by-all-direct-tangents).
Our substitute uses a second direction and solves a new cubic
in **four variables**.

## The reflection

Write $X$ for the projective cubic of (1), $D$ for its boundary
$T=0$, and $C=hq+P_3$. Use $F$ also for the homogenization.
For a direction $a\in D$ use
$$
       L_a(Y)=dF_a(Y),\qquad R_a(Y)=dF_Y(a),\qquad
       F(Y+t a)=F(Y)+tR_a(Y)+t^2L_a(Y).
$$
Write $B_a$ for the symmetric bilinear form of $R_a$.
For instance $R_a(b)=L_b(a)$. The map
$$
                  \tau_a(Y)=Y-\frac{R_a(Y)}{L_a(Y)}a
$$
preserves $F,T,L_a$ and negates $R_a$, so it is an involution
where $L_a\ne0$. Choose two directions $a,b$ with
$$
               L_a(b)=0,\qquad L_b(a)\ne0 .                        \tag{2}
$$
Seek affine points $Y$ on
$$
                F(Y)=0,\qquad L_b(Y)=0,\qquad L_a(Y)=m,             \tag{3}
$$
for a fixed rational $m\ne0$. The output is $\tau_a(Y)$.
Since $b$ is parallel to both hyperplanes and $L_b(Y)=0$,
the equation on their intersection is linear in the slot $b$.
The second hyperplane holds the denominator of the reflection
constant. Thus we can require integrality of the output by
finitely many open conditions on $Y$, retaining ordinary
integrality at every other prime.

The following local property is open in the pair satisfying
(2) and in $m$. We want a smooth local point of (3) mapping
into the required open set, with the three differentials
independent. Equivalently there is a smooth original point
$Z$ there with $L_a(Z)=m$, $L_b(\tau_a Z)=0$, and the last
two functions have independent differentials on $F=0$.
This equivalence follows by the involution. We will first
let $m$ vary locally and only fix it after choosing $a,b$.

## Local directions at any prescribed prime

Use $(u,v)$ for the form of $q$. In a smooth local box take
$Z=(x,h)$ with $x\ne0$, $N=q(x)+c\ne0$. Such points exist
by the density of a smooth open set and irreducibility, and
$x$ is then a local coordinate tuple. At every finite place
$q$ is isotropic by rank five. Choose an isotropic $u_0$ with
$P_3(u_0)\ne0$ and $l=(u_0,x)\ne0$ by density on the smooth
quadric. **No isotropy of $x^\perp$ is needed.**

Work near the point $e=(0,1)$ at infinity. Write
$$
 \begin{aligned}
     a&=(t u,1),& q(u)+tP_3(u)&=0,\\
     b&=(s v,1),& q(v)+sP_3(v)&=0 .
 \end{aligned}
$$
Use analytic $u=u(t)$ through $u_0$ by the implicit function
theorem. For $a$ put
$$
 K=L_a(Z)/t=2(u,x)+t(dP_{3,u}(x)+P_2(u)+q(u)h),\quad
 S=R_a(Z),\quad y=x-u S/K,\quad k=h-S/(t K).
$$
In particular $K\to2l$, $S\to N$ and $(y,k)=\tau_a Z$.

Take $w\in u_0^\perp$ with $q(w)\ne0$ and $(u_0,n)=1$.
For sufficiently small nonzero $\rho$ put
$$
 v=u_0+\rho w+\rho^2\xi n,\qquad s=\rho^2\mu,\qquad t=s^2\lambda.
$$
Impose the following three equations, in the indicated order.
$$
\begin{aligned}
  0&=\rho^{-2}\big(2(u,v)+t\,dP_{3,u}(v)
                                     -(t^2/s)P_3(u)\big),\\
  0&=\rho^{-2}\big(q(v)+s P_3(v)\big),\\
  0&=2(v,y)+s\big(dP_{3,v}(y)+P_2(v)\big)
                               -s^2 P_3(v)h+P_3(v)S/(\lambda K).
\end{aligned}                                                        \tag{4}
$$
These are $L_a(b)/(ts\rho^2)=0$, the second pole equation,
and $L_b(\tau_a Z)/s=0$ after using that pole equation.
All extend analytically to $\rho=0$ near nonzero field
values $\mu,\lambda\ne0$. Their limits are
$$
          2\xi,\qquad 2\xi+q(w)+\mu P_3(u_0),\qquad
                    2l+P_3(u_0)N/(2\lambda l).
$$
The zero is simple in $(\xi,\mu,\lambda)$ over the local
field. The implicit function theorem proves existence.
Moreover $L_b(a)=-s^3 P_3(v)+O(s^4)$ using
$(u,v)=O(t)$ from the first equation, so (2) holds.

With the directions now fixed, the limits of the two local
functions of $x$, scaled as $K$ and $L_b(\tau_a Z)/s$, are
$2l$ and the last expression above, also to first order.
The differentials of $l,N$ are independent since $l\ne0$
and $u_0$ is isotropic. This proves the required open property
including variation of $m$. The same argument works after
rescaling either direction.

## Parameters and real signature

The open $q(u)\ne0$ parametrizes $D$ by
$a=(q(u)u,-P_3(u))$. For a fixed smooth $a$ the $b$ of (2)
are parametrized by directions $w$ in
$\ker(L_a|_{T=0})/\langle a\rangle$ with $R_a(w)\ne0$.
For any linear lift take
$$
                   b=w-\frac{C(w)}{R_a(w)}a .                        \tag{5}
$$
Projection back to the quotient gives the inverse projectively.
This is an open in a projective bundle. In particular local
pairs found above allow open choices of the first direction
and then open choices of the second.

The second fundamental form of $D$ has full rank four
generically, and both signs on some real open of full rank,
by the [spherical identity and pole determinant](definite.md#directions-and-the-saddle).
We need both signs and rank three for the restriction at $b$
to
$$
              (\ker L_b\cap\ker L_a\cap\{T=0\})/\langle b\rangle.
                                                                    \tag{6}
$$
Here and below, the cubic on a tangent complement at a general
point of $D$ is not divisible by its quadratic form. Otherwise
for a general rational point the tangent cubic would have a
rational linear factor, giving a rational four-space in $C=0$.
Such a space projects to $x$ injectively since a space containing
$e$ projects into $q=0$. On the projected hyperplane $P_3$
would equal $q$ times a linear form, contrary to hypothesis.
This also proves the geometric generic assertion since the
division is a linear test and rational points are dense.

Fix a general real saddle $b$. In homogeneous coordinates
$(r,w,z)$ with $b=(1,0,0)$ write
$$
            C=r^2 z+r(Q_0(w)+z L(w)+k z^2)+P_*(w,z).
$$
Write $Q_0=w^t D_0 w$ invertible, $P^*(w)=P_*(w,0)$.
For $a=(1,w,z)$ the equations $C(a)=L_a(b)=0$ give
$z=P_*(w,z)$ and $Q_0(w)+z L(w)+k z^2+2z=0$.
Take a real isotropic $w_0$ with $P^*(w_0)\ne0$. By the
implicit function theorem there are solutions
$w=\delta w_0+O(\delta^2)$, $z=\delta^3 P^*(w_0)+O(\delta^4)$
on both sides of zero. Indeed solve the first for $z$ and
divide the second by $\delta^2$ after $w=\delta w'$.
The differential in $w'$ at $w_0$ is nonzero.

The normal of (6) in the $w$ space is
$\nu=2D_0w+dP^*(w)+O(\delta^3)$. Hence
$$
 \nu^t D_0^{-1}\nu=4Q_0(w)+12P^*(w)+O(\delta^4)
                          =4\delta^3 P^*(w_0)+O(\delta^4).
$$
Choose the sign removing one direction of the more numerous
sign in $Q_0$, either in case of equality. This gives (6)
as required and $L_b(a)=z\ne0$.

## Lines and their extra hyperplane

For a general $a\in D$ let $W_a$ denote the scheme of lines
on $X$ through $a$. In $\mathbb P(\ker L_a/\langle a\rangle)$,
of dimension four, its equations are $R_a=F=0$ on any lift.
It is a geometrically integral surface spanning this space.

Indeed use the [limit at the node](definite.md#the-limiting-direction-equations).
For $u$ approaching a general isotropic $u_0$, use the lift
$h=0$. The limiting intersection is
$$
                 Q=P=0,\qquad (u_0,x)=0.
$$
The [pair incidence proof](definite.md#a-hyperplane-section-indexed-by-a-quadric)
applies to $Z=\{Q=P=0\}$ itself with $r=5,b=3$ in its notation.
Here are the rank and dimension details at this endpoint.
The restricted $Q$ has rank at least three and $Z$ spans
$\mathbb P^5$. For an independent pair of projections the
orthogonal complement has vector dimension three, so $q$
there has rank at least **one**. This suffices for constant
fiber dimension one. A general pair has rank three on that
complement by the nondegeneracy argument there. Thus the
unique component over general pairs has dimension seven,
and nongeneric independent pairs give smaller dimension.
The proportional-pair bound is six and a zero projection
gives at most five. The single incidence has integral quadric
fibers away from zero projection. Generic reducedness and
the same fiber-square argument prove geometric integrality.
The complete intersections have the expected dimension, so
the integral special fiber gives geometric integrality on
a dense open by flatness and openness. Two defining degrees
two and three give spanning, and in particular the part
$T\ne0$ is dense.

The lines through $b$ inside both hyperplanes of (3) are
given on $W_b$ by $L_a=m T$. For general $(a,b,m)$ this is
a geometrically integral curve meeting $T\ne0$.
To check the hyperplane system, fix a general $b$. The map
$a\mapsto [dC_a]$ has rank four at a general $a$ by the
second fundamental form. The tangent hyperplane of its
image in the dual projective space consists of forms
vanishing on $a$, by Euler's identity. Cutting by
$L_a(b)=0$ is transverse since $a\ne b$. Restricting the
resulting forms to $\ker dC_b/\langle b\rangle$ projects
from $[dC_b]$, which lies outside that tangent hyperplane
because $L_b(a)\ne0$. This gives rank three and hence
dominance onto the full dual projective three-space. Both
projections of the pair family dominate $D$, by (5) and
the real construction which works on an open set of $b$.
Varying $m$ supplies the missing $T$ coefficient. Bertini
irreducibility and generic reducedness for hyperplanes on
the integral surface $W_b$ prove the claim. In particular
there is an open set of pairs for which only finitely many
$m$ need be avoided.

## Choosing the first direction

We make repeated use of [avoidance on an integral line](definite.md#one-rational-direction).
For a fixed closed subset of codimension at least two in
affine parameter space, a finite number of initial primes can
be set aside so there is a residue off the subset at every
other prime. Then one can avoid the subset modulo all those
other primes while imposing open conditions at the initial
primes, a real open cone, and a dense algebraic open condition.
The local opens here are projective and we may scale to
integrality. The same proof works with finitely many additional
specified primes where a suitable residue has already been
chosen.

On $D$ the singular directions and those smooth directions
where the second fundamental form vanishes identically are
contained in a closed locus of dimension at most two.
On the graph this follows from the
[vanishing-Hessian argument](definite.md#all-finite-primes).
On $q=P_3=0$ in the $x$ coordinates, the derivative in the
$h$ direction is zero. The mixed second derivative with that
direction is $dq_x$. Hence independence of $dq_x,dP_{3,x}$
gives a smooth direction with nonzero second form for every
$h$. The surface $q=P_3=0$ in $\mathbb P^4$ is reduced.
Indeed the quadric ring is factorial and a repeated factor
of the cubic residue would give a unique repeated linear
factor descending to $\mathbb Q$. Its singular locus has
dimension at most one, and allowing $h$ adds at most one.
Include $e$ in the closed bad locus.

In the $u$ parametrization for $a$ exclude modulo primes
both $q=P_3=0$ and the closure of the bad locus from
$q\ne0$. They have codimension at least two. At a fixed
initial set of primes include the lattice and coefficient
exceptions and all small or bad reductions for the
calculations below. Choose $a$ by avoidance, using (4)
at these primes and the real open above. Choose it also
in the required generic opens. We may take
$a=(q(u)u,-P_3(u))$ with integral $u$ off the initial
primes. We describe the local supply of $b$ for this
fixed $a$ at **every other prime**, so that further
finite exceptions may be added later.

### When $q(u)$ is a unit

Over the residue field $a$ is smooth with $R_a$ nonzero on
the tangent quotient at infinity. Formula (5) with
$R_a(w)\ne0$ has three-dimensional projective image.
It cannot be contained in the closed bad locus of dimension
at most two. Thus at all sufficiently large primes, uniformly
in such $a$, one can choose $w$ giving a smooth $b$ off the
bad locus. Indeed the exclusions pull back to nonzero
polynomials of bounded degree on an affine chart, and the
dimension bound spreads out after a fixed finite enlargement.
Lift by (5). We have $L_b(a)\ne0$ modulo $p$.

There is an integral smooth local $Y$ on $F=L_b=0$
with $L_a(Y)$ a unit. On $L_b=0$ the coefficient of the
linear slot $b$ is nonzero modulo $p$ by the second form.
On the quotient the function $L_a(Y)$ has nonzero linear
part, by $L_b(a)\ne0$ and $L_a(a)=0$. Choose their values
nonzero by avoiding two polynomials, then solve the linear
slot. The derivative along $b$ and the independent linear
forms give transversality in (3). The reflection is integral.

### When $q(u)$ vanishes on reduction

Here $P_3(u)$ is a unit. Normalize $a=(t u,1)$ with
$t=-q(u)/P_3(u)$ of positive order. In the residue space
choose an isotropic $v_0$ perpendicular to $\bar u$,
independent from it, with $P_3(v_0)\ne0$. The quotient
$\bar u^\perp/\langle\bar u\rangle$ is nondegenerate
ternary over a finite field and has a nonzero isotropic
vector. Adding multiples of $\bar u$ avoids the cubic.

Take $s=t$ and solve
$$
    q(v)+t P_3(v)=0,\qquad
       2(u,v)+t\,dP_{3,u}(v)-tP_3(u)=0
$$
near $v_0$ by Hensel with two independent normals.
These express $b=(t v,1)\in D$ and $L_a(b)=0$.
We may perturb inside the local family to have $L_b(a)\ne0$.
Here is a direct justification of this last genericity.
The tangent section of $D$ at our rational $a$ is integral
over the algebraic closure. In coordinates along $a$ its
equation is $rR_a(w)+C(w)=0$, with rank-four $R_a$ not
dividing $C$ as proved above. The residue calculation gives
a smooth local patch there, and (5) is dense in it.

Choose $x$ modulo $p$ with
$(v_0,x)=0$, $(\bar u,x)\ne0$, and $q(x)+c\ne0$.
These requirements are compatible since the restriction
of $q$ to the hyperplane has rank three. Solve for $h$.
In the notation of (4), $K$ is a unit and the equation
$L_b(\tau_a Z)/t=0$ reduces to $2(v_0,x)=0$. Indeed
$(u,v)=0\bmod p$ and the last term from the pole is now
$tP_3(v)S/K$. Its differential is independent of that of
$K$ on the graph of $h$. Hensel gives the required open
property for some nonzero $m$. Perturbations of $b$ above
can be taken after obtaining this property.

## Choosing the second direction

For our general $a$, take $w$ in the four-dimensional
parameter space in (5). Outside a further finite set
of primes depending on $a$ impose avoidance of

1. $R_a(w)=C(w)=0$,
2. the closure, from $R_a(w)\ne0$, of the preimage of
   the bad locus of directions on $D$.

The first has codimension two by rank four and nondivision.
For the second, the hyperplane $L_a=0$ cuts every
two-dimensional bad component properly for general $a$.
No point lies on all tangent hyperplanes of $D$. Such a
point would give an identically vanishing directional
derivative of $C$, by degree and irreducibility. Comparing
the coefficient of $h$ and then $q$ excludes this.
Thus the second exclusion also has codimension at least two
by (5). Apply the avoidance argument, taking the local choices
above at the further primes, which include all divisors of
$q(u)$, the failures of good coordinates or good reduction of
$W_a$, and all small primes for the next paragraph. Retain
the initial and real requirements and the algebraic opens.

We still need the local property where $R_a(w)=0\bmod p$
and $C(w)$ is a unit. At these primes
$b$ is represented by $a+\delta w$ with
$\delta=-R_a(w)/C(w)$ of positive order. On $W_a$ modulo
$p$ choose a smooth affine point with $B_a(w,Y)\ne0$.
This is well-defined on the tangent quotient. The linear
form is nonzero there by rank four at infinity and $\bar w\ne0$,
and $W_a$ spans. Such a point exists uniformly for large
$p$ by Lang–Weil on the fixed surface, as omitting any
proper hyperplane section costs $O(p)$ points by degree.
Lift it to
$$
                  F(Y)=L_b(Y)=R_a(Y)=0
$$
by Hensel. The differentials are independent on reduction
by smoothness on $W_a$ and $b\equiv a$. Consequently
$$
      L_a(Y)=-2\delta B_a(w,Y)-\delta^2 L_w(Y)\ne0 .
$$
The reflection fixes this point. To see transversality
for (3), the reduction of
$(L_b-L_a)/\delta$ is $2B_a(w,\cdot)$, which need not
have independent differential at that particular point.
Instead use the following perturbation. The integral
reflection condition is open at the lift because $L_a\ne0$.
In $F=L_b=0$ the slot $b$ is linear with geometrically
irreducible quadratic coefficient and nonzero cubic residue
by integrality of $W_b$. This hypersurface in the tangent
hyperplane is integral and our lift is smooth. Perturb it
to where $R_b(Y)\ne0$. Since $L_a$ kills $b$ and is
independent of $L_b$ even on the space at infinity, this
gives the required independence and a possibly changed
nonzero $m$. At all remaining primes the earlier unit
argument applies to the actual $b$ by avoidance.

## Fixing the denominator and finishing

For the fixed rational pair enlarge the finite set one last
time. At the new primes the preceding argument still supplies
some open choice of $m$. Outside this set **every nonzero**
$m\in\mathbb Z_p$ works with $Y$ and its reflection integral.
To see this, take good coordinates for both linear equations,
$L_b(a)$ a unit, and good reduction of the rank-three
restriction (6).

* For a unit $m$, solve the two linear equations. The
  direction $b$ remains available. Its coefficient has
  nonzero quadratic part by (6), so choose a unit value
  and solve the linear slot.
* If $p\mid m$, take a smooth point of $W_a$ with $T=1$
  modulo $p$. Move its representative along $a$ to
  $L_b=0$ using $L_b(a)\ne0$. This preserves the three
  other equations $L_a=R_a=F=0$ on reduction. All four
  differentials are independent. Indeed the first three
  are independent by the smooth point in the quotient
  and annihilate $a$, whereas $L_b$ does not. Lift with
  $L_a=m$ and $R_a=0$, so the reflection is integral even
  for an arbitrarily high order of $m$.

Thus ordinary approximation with denominators supported
on the finite set gives a rational $m\ne0$ avoiding the
finitely many geometric exceptions.

In the affine four-space of the two linear equations (3)
keep integral $Y$ off the finite set. At that set use small
boxes about the constructed points, allowing denominators
and requiring the reflected points to be in the original
boxes. These conditions give a full lattice coset in the
four-space. Indeed clear denominators, use simultaneous
congruences in the ambient lattice and solve the two linear
equations by Smith form using their local solubility.
Use a primitive lattice vector along $b$ for the last
variable. The resulting affine cubic has an indefinite
ternary quadratic coefficient. Its common zero set with
the remainder is exactly the affine curve of lines in (3).
This is geometrically integral and has points off the
critical point of the coefficient.

The [unit subgroup](local-powers.md#the-unit-test-and-the-last-prime)
is therefore full, since at every sufficiently large prime
the curve supplies a point off that critical locus and we
can lift to order one. Perturb the smooth local solutions
to nonzero coefficient, using irreducibility as above.
Apply the [shifted ternary case](local-powers.md#decision-theorem)
or the [centered ternary case with both signs](ternary.md#where-the-sign-can-change).
The latter uses the real spinor change once both signs
are available. This gives an integral point in the specified
four-space lattice. Reflect it to solve (1). Since we could
start with arbitrary finite neighborhoods of smooth points,
the solutions are Zariski dense. This proves the theorem.

## A box missed by all direct tangents

Use
$$
 \begin{aligned}
   q&=x_0^2+x_1^2+x_2^2+3x_3^2+3x_4^2,\\
   P_3&=x_0^3+3(x_1^3+x_2^3+x_3^3+x_4^3),\\
   F&=h(q+1)+P_3+1,\qquad x\equiv(3,0,0,0,0)\pmod 9 .
 \end{aligned}
$$
Both complete intersections, at infinity in the base and
after adding $T^2,T^3$, are smooth. At proportional gradients
the nonzero coordinates would be a common scalar times the
respective positive ratios of coefficients, impossible on
the quadric. They are connected by the projective complete
intersection theorem, hence geometrically integral. The point
$(21,-9,-9,-18,0,8)$ works.

In the box over $\mathbb Z_3$ necessarily $h$ is a unit.
For primitive $u$ in five coordinates, $9\mid q(u)$ implies
$u_0$ is a unit. Indeed otherwise $u_1,u_2$ vanish modulo
three, then so do $u_3,u_4$. In particular $q=P_3=0$
has no nonzero local vector. All smooth directions therefore
have the graph presentation with $q(u)\ne0$.
The direct tangent equation is
$$
           h q(u)^2+q(u)dP_{3,u}(x)-P_3(u)dq_u(x)=0 .
$$
If $q(u)$ is a unit the first term alone is a unit. If
$3\mid q(u)$ and $u_0$ is a unit the last term alone has
order one. In the remaining case $v_3(q(u))=1$ and the
first term alone has order two. Indeed $P_3(u)$ and
$dq_u(x)$ have orders at least one and two respectively,
and $dP_{3,u}(x)$ has order at least two. Thus every direct
smooth tangent misses the entire local box.

[The exact checks](secants.py) verify these residue conditions
and lift the coupled equations (4) with $x=(3,0,0,0,0)$,
$\rho=27$, $w=(1,-1,0,0,0)$ through $3^{27}$.
They use $v=u(t)+\rho w+\rho^2\xi n$ with $n=(1,0,0,0,0)$
in place of $u_0$ in the first term, a change of order
$\rho^4$. The computed orders of $t,s$ are ten and six.
