# A power saving for the minor arc second moment in five variables

## The estimate

Let $G$ be a fixed integral cubic polynomial in five variables
with smooth projective leading form. We may restrict the
variables to a full scalar subprogression as follows.
At each of finitely many exceptional primes take a box where
the Hessian determinant of $G$ has a fixed finite valuation.
Use the parametrized polynomial, again denoted by $G$.
Any small boxes with this property suffice. We describe the
exceptional primes below. No restriction at other primes
is necessary.

Let $w$ be smooth and compactly supported in a sufficiently
small real box where the Hessian of $G_3$ is invertible.
Write $e(t)=\exp(2\pi i t)$ and
$$
           T(\alpha)=\sum_{y\in\mathbb Z^5}w(y/P)e(\alpha G(y)).
$$
For $0<\delta\le1/40$ remove the arcs with
$q\le P^\delta$, $|\alpha-a/q|\le P^{-3+\delta}$,
$(a,q)=1$, on the unit circle. On the remainder
$\mathfrak m$ we have
$$
             \int_{\mathfrak m}|T(\alpha)|^2\,d\alpha
                         \ll P^{7-\eta},\qquad \eta>0.            \tag{1}
$$
The exponent may depend on $\delta$.

The collision polynomial $G(y)-G(y')$ vanishes on an
entire rational five-space. Thus the
[ten-variable result assuming no zero three-space](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/tenvalidation.tex#L9-L31)
does not apply. We give the short-box estimate for this
case, drawing on the [incidence at infinity](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/sieve11.tex#L1-L37)
and [Taylor method of Paper 10](../../papers/10-Signed-Cubic-Equations/nonary/powers.tex#L23-L114).
A benefit of (1) is that the other polynomial in a sum
only needs an upper bound on collisions. See the
[eight-variable application](five-three.md).

## The complete sums

Use $n=10$ and $F(Y)=G(y)-G(y')$, with leading form
$C$. Its projective zero set is smooth since each
five-variable gradient vanishes only at zero. Write
$$
 S_q(v)=\sum_{a\bmod q}^*\sum_{Y\bmod q}
                  e\big((aF(Y)+v\cdot Y)/q\big).
$$
For $X\ge1$, $W\ge X^{1/3}$ and $W\le P^A$, $X\le P^A$
for a fixed $A$, we prove
$$
 \sum_{q\asymp X}\ \sum_{|v|_\infty\le W} |S_q(v)|
                 \ll_\epsilon P^\epsilon X^{13/2+1/10} W^{10}.    \tag{2}
$$
This includes $v=0$. We use bounds invariant under multiplying
the frequency by units modulo each prime power, as required by CRT.

### Good primes

Let $\Delta$ be a fixed nonzero integral equation of the
projective dual of $C=0$. This is an absolutely irreducible
hypersurface because the Gauss map is finite by ampleness.
It is nonlinear since containment in a hyperplane would give
a vanishing directional derivative of $C$ on the hypersurface,
hence identically by degree. Include the origin in the dual cone.

Away from a fixed finite set of primes, we have
$$
            |S_p(v)|\ll p^{11/2}(p,\Delta(v))^{1/2}.             \tag{3}
$$
For $p\mid\Delta(v)$ use the individual smooth leading
estimate [Cluckers–Nguyen, §3.5, (22)](https://arxiv.org/abs/2005.04197)
on each scalar sum and sum over scalars. Otherwise
orthogonality gives $p$ times the additive sum on
$F=0$. In the [generic finite projection lemma](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/planetest.tex#L25-L74)
use the inclusion of that nine-dimensional variety.
In this smooth-boundary case the exceptional cone there
can be taken to be the dual. Indeed the projective closure
is smooth along the boundary $C=0$ and the boundary
parameter vanishes simply there. Keep that locus unchanged
in the construction. The twist has zero direct image
at infinity by the two local changes of coordinates in
the lemma, since the hyperplane is transverse there.
Any corrections in the affine singular locus are away
from infinity. The resulting bound is $p^{9/2}$ before
the outer factor. This proves (3).

All smooth leading, boundary, and characteristic exclusions
here and in the digit count below can be made before the
scalar subprogression. At primes away from those in its
modulus the substitution merely changes the frequency by
a unit scalar and multiplies by a phase. Include 2 and 3
among the exceptional primes.

### The fixed primes and good squares

At a fixed exceptional prime the Hessian determinant
of $F$ has fixed finite valuation $l$ on the full new
lattice. Thus $\nabla F(Y)=z\bmod p^a$ has boundedly
many solutions uniformly in $a,z$. Indeed within a
class modulo $p^{l+1}$ the difference of gradients
for a displacement of minimum coordinate order $b$
has minimum order at most $b+l$, by the adjugate
and the Taylor remainder of order at least $2b$.
This bounds the number in each class. Splitting
$Y$ into a residue modulo $p^{\lceil e/2\rceil}$
and its lifts forces the gradient equation modulo
$p^{\lfloor e/2\rfloor}$ in a scalar sum to modulus
$p^e$. Hence the scalar sum is $O_p(p^{5e})$,
the single odd digit being harmless at a fixed prime.

At every remaining $p$, the same bound with absolute
constant holds at $e=2$. Indeed $\nabla F$ is a finite
map with bounded fibers by the smooth leading system,
as is seen by projective closure at infinity. Thus
for either of these types of modulus the scalar-summed
bound is $O(p^{6e})$.

## Prime powers and short boxes

Let $p$ be good and $e=3a+j\ge3$ with $j=-1,0,1$.
Put $t=a+j$. Let $h_i(Y)$ count the elementary
divisors of $H(Y)=\operatorname{Hess}F(Y)$ of order
at most $i$, and write $d_i=n-h_i$. Use the majorant
$$
 B_{p^e}(v)=\frac{1}{\varphi(p^a)}
   \sum_{\lambda\bmod p^a}^*\ \sum_{\substack{Y\bmod p^a\\
                    \lambda\nabla F(Y)=-v\bmod p^a}}
          p^{(\sum_{i<a}d_i+j d_{a-1})/2}.                      \tag{4}
$$
Then $|S_{p^e}(v)|\le p^{6e} B_{p^e}(v)$.

Indeed fix a scalar unit. Splitting into the classes
modulo $p^a$ gives zero unless the gradient congruence
holds, by summing the last $a$ digits. In a retained
class there is a factor $p^{an}$ and a sum modulo
$p^t$ in $z$ with a linear phase plus a unit times
$$
            \tfrac12 z^t H(Y)z+p^a C(z).
$$
For $j\le0$ quadratic differencing bounds the latter
sum by $p^{nt/2+\sum_{i<t}d_i/2}$. For $j=1$
split $z=w+p z'$ with $w\bmod p$. The sum in $z'$
is quadratic modulo $p^a$ with Hessian a unit times
$pH$. Its linear term must belong to the image of
$pH$ modulo $p^a$. Differences of two permissible
$w$ therefore lie modulo $p$ in the reduction of the
kernel of $H\bmod p^a$, of size $p^{d_{a-1}}$.
Differencing the inner sum costs at most
$p^{na/2+(n+\sum_{i<a-1}d_i)/2}$. Including the
choices of $w$ gives the claimed exponent. Averaging
over scalar units now gives (4).

### Counting each Hessian profile

At each step the number of choices of the next
digit giving corank $d_i$ is $O(p^{n-d_i})$.
Here is the reason for the full corank saving.
For any subspace $U$ in the ambient vector space
over the algebraic closure of the residue field and
any fixed symmetric matrix $A$ on $U$, the locus
where
$$
                  A+(\operatorname{Hess} C)(z)|_U
$$
has corank $d$ has codimension at least $d$. At
a general smooth point of a component let $V$ be
the $d$-dimensional kernel, and $L$ the tangent
space of the component. Differentiating the rank
equations gives $(\operatorname{Hess} C)(L)|_V=0$
as a bilinear form on $V$. Thus $\nabla C(V)\subset
L^\perp$ by symmetry. The leading gradient is finite,
so $\dim L^\perp\ge d$. Bounded-degree point counting
gives the uniform assertion, including for translated
matrices. For the first digit take $U$ to be the
whole space. At a later step split off the entries of
order less than $i$ by symmetric elimination. Adding
$p^i z$ to $Y$ changes the remaining block after
division by $p^i$ by exactly the displayed restriction
modulo $p$. The elimination correction is divisible
by $p^{2i-(i-1)}$ before division. Its corank is
$d_i$. This proves the digit count.

### A product bound

For a squarefull integer $c$ take $B_c(v)$ to be the
product of (4) over its good prime powers of exponent
at least three. The omitted factors use the pointwise
bounds above. It is invariant under units and periodic
with scalar period
$$
                  M=\prod p^a\le c^{2/5}.                     \tag{5}
$$
Its average over a full period is $O_\epsilon(c^\epsilon)$:
each profile has cost $p^{-\sum d_i}$ from the digit
count against the weight in (4). There are at most
$K^e$ choices with constants included, for an absolute
$K$ depending on the dimension. In this and subsequent
bounds one can put all $p<K^{1/\epsilon}$ into the
fixed-prime argument at the outset. For the power
saving we only need one fixed small $\epsilon$.
Equivalently (2) with arbitrarily small $\epsilon$
on one subprogression follows by the refinement below.

For clarity the digit count actually needs a constant
only at **drops in the corank** and at the first digit.
At a later step with $d_i=d_{i-1}>0$ the entire
remaining matrix is zero modulo $p$ and its equations
are affine linear in the new digit, so the same
bound holds with constant one. At zero corank all
digits are free. There are at most $n$ drops and
$(e+1)^{O_n(1)}$ profiles. Thus ordinary divisor
bounds suffice for every $\epsilon$ with no enlargement
of the fixed set.

For every box of side $W\ge c^{1/3}$ we have also
$$
                       \sum_v B_c(v)\ll_\epsilon W^n c^\epsilon . \tag{6}
$$
A fixed constant factor in this lower bound on $W$
only changes the implied constant. To prove this,
for $j=0,1$ fix the full $Y\bmod p^a$. For $j=-1$
fix $Y$ only modulo $p^{a-1}$, and always fix the
scalar. Let $M_0$ be the product of these shortened
moduli and $R$ the product of primes with $j=-1$.
Then $W/M_0\ge R^{2/3}$ up to a constant. Each $v$
lies in one class modulo $M_0$. At a prime in $R$
the next digit lies in a translate of the image of
$H(Y)$, of codimension $d_0$, with exactly $p^{d_0}$
possible lifts of $Y$ for a permitted digit.
This follows by differentiation, since $a\ge2$.

After the progression modulo $M_0$, impose these
affine subspaces on the next digits by triangular
elimination in a fixed coordinate order. In coordinate
$i$ there is one specified residue modulo the product
$R_i$ of primes with a pivot in that coordinate, after
earlier coordinates have been chosen. This saves at
least a constant times $R_i^{2/3}$ in the count,
since $W/M_0\gg R^{2/3}$. Multiplication gives the
saving $\prod_{p\mid R}p^{2d_0/3}$. Consequently
the extra cost of the final digit is at most
$p^{d_0/3}$ per such prime. The weight in (4) there
is $p^{\sum_{i<a-1}d_i/2}$ against the digit saving
$p^{-\sum_{i<a-1}d_i}$, enough since the sum includes
$d_0$. At other primes the full-period calculation
already suffices. Summing the profiles proves (6).

## The dual equation and all moduli

We recall an elementary bound on the fixed cone
$\Delta=0$ in a progression $v_0+M\mathbb Z^n$.
In a box of side $W\ge M$ there are
$$
                         O((W/M)^{n-4/3})                       \tag{7}
$$
points. Indeed choose the last two coordinates by a
fixed integral linear change so that the general parallel
plane section is an irreducible nonlinear curve, with
the highest coefficient on one axis nonzero. Such a
choice follows from Bertini irreducibility for general
affine sections followed by choosing directions with
general translates in this open. One may use any fixed
full-rank integral change in the parametrizing lattice,
splitting into finitely many cosets. Exceptional fibers
occur over a fixed proper closed subset of the other
$n-2$ coordinates. Write $H=W/M$. The exceptional bases
number $O(H^{n-3})$ by polynomial zero counting, and
their curves have $O(H)$ points since the chosen top
coefficient is nonzero. On each good fiber, in the scaled
integer coordinates, split the curve into boundedly many
monotone strictly convex or concave graphs and points,
by cutting at singularities, vertical and horizontal
tangencies and inflections. The number of cuts and
branches is bounded in terms of the degree by Bézout
and the absence of a line component. The total length
per graph in the box is $O(H)$, and successive lattice
chords have different slopes. A list of $k$ distinct
nonzero lattice vectors has sum of lengths $\gg k^{3/2}$
by counting in disks. This gives $O(H^{2/3})$ points
per good fiber and proves (7). One could use the stronger
Pila estimate as in the [ten-variable sieve](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/strictcontact.tex#L61-L84).

Factor $q=b c$ with $b$ the good primes occurring
to exponent one and $c$ the remaining part. The fixed
exceptional primes to exponent one may be included
in $c$ and only change constants. In $c\asymp R$
there are $O(R^{1/2})$ choices by writing a squarefull
number as a square times a cube with squarefree base
for the cube. CRT gives
$$
     |S_q(v)|\ll_\epsilon
          P^\epsilon X^{11/2} R^{1/2} B_c(v)(b,\Delta(v))^{1/2}.
$$
At $\Delta(v)\ne0$ summing the last factor over
$b\asymp X/R$ costs $O_\epsilon((X/R)P^\epsilon)$
by the divisor bound, since $|\Delta(v)|$ is polynomially
bounded. Use (6) and sum over $c$ to get (2) without
the $1/10$ loss.

At $\Delta(v)=0$ the extra cost is $(X/R)^{1/2}$.
For $R\ge X^{4/5}$ this is at most $X^{1/10}$
and we are done. Otherwise use the full periodicity
(5) and (7). Indeed $M\ll X^{8/25}\le W$ up to
a constant, and summing the bound in each residue
class with its weight gives
$$
             \sum_{\Delta(v)=0} B_c(v)
                       \ll_\epsilon P^\epsilon W^{10}(M/W)^{4/3}
$$
in the box. The extra cost after this saving is
$$
             (X/R)^{1/2}(R^{2/5}/X^{1/3})^{4/3}
                     =X^{1/18} R^{1/30}\le X^{1/10}.
$$
This proves (2).

## Using positivity before Poisson summation

Put $Q=\lceil P^{3/2}\rceil$. By Dirichlet approximation
cover the minor arcs by the intervals
$$
       \alpha=a/q+\beta,\qquad q\le Q,\qquad
                         |\beta|\le1/(qQ).
$$
Use dyads $q\asymp X$ and $1+P^3|\beta|\asymp U$.
Then $1\le U\ll Q/X$ and either $X\gg P^\delta$
or $U\gg P^\delta$. The integrand $|T|^2$ is nonnegative.
Thus at each $q,\beta$ we may include **all** reduced
numerators. We do not need weights depending on the
neighbors of a fraction.

Poisson summation on the two sets of five variables
modulo $q$ gives
$$
 \sum_{a\bmod q}^* |T(a/q+\beta)|^2
    = P^{10}q^{-10}\sum_v S_q(v)J(P^3\beta,Pv/q),
$$
where $J(u,\xi)$ is the integral with weight
$w(y)\overline{w(y')}$ and phase
$uP^{-3}F(PY)-\xi\cdot Y$. For any $N$,
$$
                |J(u,\xi)|\ll_N U^{-5}(1+|\xi|/U)^{-N}.
$$
For detail use the
[small cube integration argument](../../papers/10-Signed-Cubic-Equations/nonary/circle.tex#L144-L162)
in all ten variables. On cubes of side $U^{-1/2}$
the rescaled derivatives of order at least two are
bounded. Integrations by parts give arbitrary decay
in the distance of the phase gradient from zero
in those coordinates. The gradient of $P^{-3}F(PY)$
on the small box is uniformly bi-Lipschitz by the
invertible Hessian there. Thus for $U\gg1$ the cube
sum costs a bounded factor after extraction of
the volume $U^{-5}$. For $|\xi|\gg U$ use additional
integrations by parts. Bounded $U$ needs only smoothness.

Apply (2) with
$$
                       W=\max(X^{1/3}, XU/P)
$$
and sum the outer frequency shells by the decay.
One can truncate at $|v|\le P^{10}$ with arbitrarily
small power error by the trivial complete sum bound.
After integration over the $\beta$ range and division
by $P^7$, the dyad costs
$$
                      \ll_\epsilon P^\epsilon X^{-17/5} U^{-4}W^{10}.
$$
At the first choice of $W$ this is
$O_\epsilon(P^\epsilon X^{-1/15} U^{-4})$.
At the second it is
$$
             O_\epsilon(P^\epsilon X^{33/5}U^6 P^{-10})
                 \ll_\epsilon P^{-1+\epsilon} X^{3/5}
                 \ll_\epsilon P^{-1/10+\epsilon}.
$$
This proves (1), for example with $\eta=\delta/40$.

[The checks](quinary_means.py) include all 31,823
nonincreasing corank lists through seven digits,
the two ends of the dyadic inequalities, and the
Taylor inner sums on single coordinates at five and
seven through modulus exponent ten.
