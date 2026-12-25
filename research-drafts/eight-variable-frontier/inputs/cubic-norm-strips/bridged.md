# Seven and eight variables with two ternary pieces

## Theorem

Let $x,y$ be triples of variables. Consider either
of these types of signed cubic over $\mathbb Q$,
with no restriction on lower terms inside the
displayed polynomials.
$$
\begin{array}{ll}
 7:& F=G(x)+H(y)+R(u),\qquad \deg R=2\text{ or }3,\\[2mm]
 8:& F=G(x,u)+H(y,v)+M(u,v),\qquad
                              \partial_u\partial_v M\ne0 .
\end{array}
$$
Assume that the cubic parts in $x$ alone and in
$y$ alone define geometrically integral plane
cubics. Either can be singular. Write $s$ for
the dimension of the affine critical locus of
$F_3$ over $\mathbb C$, and require $r=n-s\ge5$.
This last condition is automatic if either plane
cubic is smooth, or if the linking term of $M$
has degree three, or if $R$ has degree three.

**Integral solubility is decidable on every full
lattice coset.** If there are smooth integral
points locally at every prime, there are Zariski
dense integral points, with arbitrary simultaneous
approximation to the smooth integral local points
at finitely many primes. In suitable real boxes
at scale $B$ we get a positive main term of order
$B^{n-3}$ with power saving. The eight-variable
case allows a smooth cubic which cannot split
over $\mathbb C$ as a sum on disjoint linear
subspaces, and which has **no nonzero 2-adic
zero at infinity**. See [the examples](#all-integer-levels).

The input is [the uniform collision estimate](affine-count.md#ternary-collisions),
using [OpenAI, Vojta's conjecture and strong
Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf).
The new analytic step uses the operator norm of
a matrix of phases. The individual ternary sums
are allowed to change with the row and column.

## Geometry and the local decision

In each triple, fixing the other variables leaves
a gradient system whose dimension is at most that
of the critical cone of the corresponding ternary
form. Indeed pass to projective closure and intersect
with infinity, where its equations include the
three leading derivatives. The cone dimension
is zero in the smooth case and at most one in
the integral case. This proves the assertions
about $r$ except possibly for two singular
pieces with a mixed cubic term. In that case
the projection of the critical locus to $(u,v)$
has dimension at most one. To see this, on
$uv\ne0$ set $x=uX,y=vY$. For $\partial_x G_3=0$
the values of $G_3(X,1)$ lie in a finite set,
since a polynomial in characteristic zero is
constant on each component of its critical locus.
Then $\partial_u G_3(x,u)=3u^2G_3(X,1)$ by Euler.
The remaining equation in the $u$ derivative
involves a nonzero mixed contribution from $M_3$,
so imposes a nontrivial equation for each of
these finitely many choices. This proves the claim.

The leading form is geometrically irreducible,
since otherwise a component intersection or a
multiple factor would contradict $r\ge5$.
There is a smooth real zero of $F_3$ with both
ternary Hessians invertible. Put the extra variables
equal to zero, choose nonzero values of the ternary
forms where their Hessians are invertible, and
match opposite values by real scaling. For a smooth
plane cubic the gradient map is finite and separable
in characteristic zero, hence the determinant is
not identically zero. For an integral singular
plane cubic put the singularity at $(0:0:1)$.
The equation is $zq(x,y)+c(x,y)$ with nonzero
binary quadratic $q$. When $q=xy$ the Hessian
determinant has nonzero coefficient of $z$.
When $q=x^2$ the determinant is $-4x^2 c_{yy}$,
nonzero by irreducibility. These checks over
$\mathbb C$ suffice to give the required real opens.

Clear denominators. For a full lattice coset
and any prescribed smaller boxes first pass to a
product of scalar progressions by taking a common
sublattice. More precisely for a fixed input split
the coset into finitely many such products and
treat each separately. Approximation to smooth
local points of the original coset can use one
such product matching all given places by CRT,
choosing components at the other primes of the
index to match given local points there as well.
Substitution preserves the hypotheses. The
[singular prime decision](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L35-L88)
deals with any prime lacking a smooth integral
point, by parallel searches for such a prime
and for an integer point. Thus it suffices to
prove the asymptotic in the smooth local case.

## Major arcs

Take a nonnegative product smooth weight $w$ on
a small box about the indicated real zero, positive
there, and write
$$
              S(\alpha)=\sum_{m\in\mathbb Z^n}
                      w(m/B)e(\alpha F(m)),\qquad
              e(t)=\exp(2\pi i t).
$$
On a slightly larger box the real gradient is
bounded away from zero and the six-coordinate
Hessian is close to a fixed invertible matrix.
These assertions hold uniformly for
$f_B(t)=B^{-3}F(Bt)=F_3(t)+O(B^{-1})$ in all
fixed smooth norms.

We verify absolute convergence with a power
margin of the singular series
$$
 \mathfrak S=\sum_{q\ge1}\sum_{a\bmod q}^*
       q^{-n}\sum_{m\bmod q}e(aF(m)/q).
$$
Use [Nguyen, Proposition 1.0.3 and Theorem C,
arXiv:2111.11898v2](https://arxiv.org/abs/2111.11898v2)
with $K=K'=\mathbb Q$, $d=3$, critical dimension
$s$ and a primitive character. At large primes
the normalized individual terms are $O(p^{-r/2})$,
and at every $p^j$ they are
$O_\epsilon((p^j)^{-r/4+\epsilon})$.
After the scalar sum this suffices at the large
primes for $j=1$ or $j\ge5$, also after multiplying
by $(p^j)^\eta$ for sufficiently small $\eta>0$.
It suffices at every exponent for the finitely
many remaining primes.

For $j=2,3,4$ at good primes the last digit in
each variable forces the initial residue to be
critical modulo $p$. There are $O(p^{n-r})$ such
residues, by dimension, since their projective
closure at infinity is controlled by the leading
derivatives. In detail the affine dimension is
at most $s$ in characteristic zero and also on
all large reductions by the same argument and
spreading out. Bounded degree gives the point
bound by linear projection. This suffices for
$j=2,3$.

At $j=4$ group in classes modulo $p^2$ instead.
One needs $\nabla F=0\bmod p^2$. For each critical
residue with nonzero Hessian matrix modulo $p$
this costs an additional factor $p^{-1}$ in the
lifts by linearity in the second digit. If the
Hessian vanishes modulo $p$, use $m=m_0+ph$.
The residue contributes zero unless
$\nabla F(m_0)=0\bmod p^2$ by the same lift test.
In that event the phase after removing its constant
is modulo $p$ in $h$ with leading form $aF_3$,
since the quadratic Taylor part is divisible by
$p^3$ before division. The normalized contribution
inside this residue is $O(p^{-r/2})$ by the same
finite-field estimate, uniformly in the lower
terms. This uniformity also follows by slicing to
a fixed smooth leading $r$-plane as in
[Cluckers–Nguyen, §3.5, (22)–(23)](https://arxiv.org/abs/2005.04197).
Thus at $j=4$ the normalized bound is $O(p^{-r-1})$,
enough with the power margin. Absolute convergence
now follows by multiplicativity. Orthogonality
gives the Euler factors as local densities. They
are positive by smooth local solubility and Hensel
lifting on a small box, so $\mathfrak S>0$.

Take $\delta=1/40$. The major arcs are
$$
        q\le B^\delta,\qquad
         |\alpha-a/q|\le B^{-3+\delta},\qquad (a,q)=1 .
$$
They are disjoint for large $B$. Their integral is
$$
           B^{n-3}\mathfrak S\mathfrak J+O(B^{n-3-\eta'})
                   \qquad(\eta'>0),                           \tag{1}
$$
where $\mathfrak J$ is the coarea integral of $w$
at $F_3=0$ and is positive. Indeed for
$\gamma=B^3(\alpha-a/q)$, Riemann sums in the
residue classes approximate $B^{-n}S$ by the
normalized complete sum times
$\int w(t)e(\gamma F_3(t))\,dt$, to error
$O(q(1+|\gamma|)/B)$. The sum of lengths is
$O(B^{-3+3\delta})$. The real integral decays
faster than any power by the gradient condition,
so Fourier inversion and the established series
tail give (1).

## A matrix on the minor arcs

Let $d=3$ if the scalar polynomial or the mixed
part of the linking term has degree three, and
$d=2$ otherwise. Pure terms of $M$ can be put
in $G,H$. Take $\xi=\delta/100$. Set aside the
arcs
$$
                  q\le B^\xi,\qquad
              |\alpha-a/q|\le 2B^{-d+\xi}.
$$
Off them, Dirichlet approximation gives
$B^\xi<q\le B^{d-\xi}$ with
$|\alpha-a/q|\le q^{-2}$.
The following bound holds, with some fixed
$\lambda>0$.
* In seven variables the weighted sum of
  $e(\alpha R(u))$ on the indicated interval
  is $O(B^{1-\lambda})$.
* In eight variables the matrix on the two
  intervals of length $O(B)$ given by
  $D_{u,v}=e(\alpha M(u,v))$ has $\ell^2$
  operator norm $O(B^{1-\lambda})$.

For the matrix, use the fourth trace
$\operatorname{tr}((DD^*)^2)$. For mixed part
$au^2 v+buv^2+cuv$ the rectangular phase
difference with increments $h,k$ is
$$
             hk\big(a(2u+h)+b(2v+k)+c\big).                     \tag{2}
$$
In the cubic case sum in a variable with a nonzero
coefficient inside the parentheses. Terms with
$hk=0$ cost $O(B^3)$. Group all others by a fixed
nonzero multiple of $hk$ using the divisor bound.
The result is at most
$$
   O_\epsilon\left(B^3+B^{1+\epsilon}
           \sum_{1\le l\ll B^2}\min(B,\|\alpha l\|^{-1})\right).
$$
For $d=2$, sum first in $k$ with its triangular
multiplicity for the two $v$ entries, or use the
squared geometric progression in $v$ with $h$
fixed. This gives
$$
    O\left(B^3+B^2
           \sum_{1\le l\ll B}\min(B,\|\alpha l\|^{-1})\right).
$$
Here $\|\cdot\|$ is distance to the nearest integer.
The scalar assertion follows from the corresponding
two differencings in the cubic case and one in the
quadratic case. Explicitly the unweighted fourth
power in degree three has the same first bound by
Cauchy–Schwarz on the first increments, then the
geometric sum with coefficient $6R_3hk$, where
$R_3$ denotes the leading coefficient. In degree
two the square is bounded by
$O(B+\sum_{1\le l\ll B}\min(B,\|\alpha l\|^{-1}))$.
Use partial summation for the weight.

In each case the sum up to $L$ is
$O((1+L/q)(B+q\log(2q)))$ by dividing into intervals
of length at most $q/2$ with separation at least
$1/(2q)$ modulo one. Thus the stated power savings
follow, taking the divisor tolerance small compared
with $\xi$.

In eight variables put
$$
       A_u(\alpha)=w_u(u/B)\sum_x w_x(x/B)e(\alpha G(x,u)),
$$
and similarly $B_v(\alpha)$ for $H$. The product
weight has been split into the indicated factors.
By orthogonality and [uniform ternary collisions](affine-count.md#ternary-collisions)
we have
$$
     \int_0^1\sum_u|A_u(\alpha)|^2\,d\alpha
                       \ll_\epsilon B^{4+\epsilon},
$$
and the same for the other vector. Thus on the
region under consideration
$$
   \int |S(\alpha)|\,d\alpha
     \le \sup\|D\|_{\rm op}
       \left(\int\|A\|_2^2\int\|B\|_2^2\right)^{1/2}
                \ll_\epsilon B^{5-\lambda+\epsilon}.
$$
For seven variables use the two scalar mean squares
$O_\epsilon(B^{3+\epsilon})$ and the scalar saving.
This gives $O_\epsilon(B^{4-\lambda+\epsilon})$.
Neither estimate presumes an asymptotic for the
ternary collisions.

## Between the two arc widths

For $d=3$ all the arcs set aside were major.
For $d=2$ it remains to handle
$$
           q\le B^\xi,\qquad B^\delta<|\gamma|\le 2B^{1+\xi}.
$$
Poisson summation in the residue classes modulo
$q$, bounding normalized complete sums by one, gives
$$
 |S(\alpha)|\ll_N B^n\left(
        |\gamma|^{-3}(1+q|\gamma|/B)^n+B^{-N}\right).            \tag{3}
$$
Indeed the integrals have phase
$\gamma f_B(t)-(B/q)m\cdot t$ with $m\in\mathbb Z^n$.
Above a large fixed multiple of $q|\gamma|/B$
the frequency dominates the gradient, and repeated
integration by parts gives arbitrary decay in
$B|m|/q$. Otherwise use the six-coordinate Hessian
to get $O(|\gamma|^{-3})$ independently of the
linear twist. For detail fix the remaining variables
and square the six-variable integral. At difference
$h$ the gradient of the differenced phase is bounded
below by a constant times $|\gamma||h|$ on the
overlap, since the Hessian on the whole convex box
is close to a fixed invertible matrix. Derivatives
of positive order are $O_j(|\gamma||h|)$ there.
Integration by parts gives
$O_N((1+|\gamma||h|)^{-N})$, whose integral in
$h$ is $O(|\gamma|^{-6})$.

Integrating (3) and summing the scalar arcs costs
$O(B^{n-3+(2+2n)\xi-2\delta})$ up to a negligible
error, which saves a power. This completes the
proof of (1) on the whole circle.

For Zariski density, the boxes can be taken
arbitrarily small around any point of the nonempty
open real patch used above. If a polynomial
vanishes on the solutions, its leading form
vanishes on that patch by rescaling and taking
limits. Thus it is divisible by the irreducible
$F_3$. Subtract an appropriate multiple of $F$
and induct on the degree.

## All integer levels

Write
$$
  T(x,y,z)=x^3+y^3+z^3+x^2 y+y^2 z+z^2 x+xyz,\quad
  J(u,v)=u^3+u^2v+v^3 .
$$
Both
$$
 \begin{split}
    T(x,y,z)+2T(X,Y,Z)+4u^3+u,\\
    T(x,y,z)+2T(X,Y,Z)+4J(u,v)+40(uz^2+vZ^2)+u
 \end{split}
$$
represent **every integer** on a Zariski dense
set of integral points of the corresponding level.
The cubic parts are smooth modulo 5. Indeed the
three ternary gradient charts have unit ideal,
the binary discriminant is $-31$, and 40 vanishes.
Modulo two each of $T,J$ is 1 on every nonzero
residue vector. At a primitive 2-adic vector the
successive levels $1,2,4$ of coefficients show
that the leading cubic cannot vanish. Thus there
is no rational direction at infinity.

At 2 and 3 take only $u$ variable, since $4u^3+u$
is surjective on residues and has unit derivative.
At any other prime $p$ use $z=Z=u=v=0$ where
present. For every nonzero level $c$ the binary
$J$ represents $c$ modulo $p$. For $p\ge11$,
$p\ne31$ use the smooth plane cubic
$J(x,y)=c t^3$, with more than three points by
Hasse and at most three at infinity. At $5,7,31$
use direct enumeration, where it also suffices
that sums of the two prescribed nonzero values
with coefficients $1,2$ cover the field. Euler
gives a nonzero gradient. This proves the local
requirements at every level.

Finally in eight variables write $H$ for the
Hessian matrix of the leading cubic. The space
of constant matrices $A$ solving
$HA=A^{\rm t}H$ has dimension one over $\mathbb C$.
The coefficient matrix of these linear equations
has rank 63 modulo 11, and scalars always solve
them. Any splitting into two disjoint variable
sets would give a nonscalar projection satisfying
these equations by polarization. This proves
indecomposability.

[The script](bridged.py) checks the gradient
charts, residue assertions, center dimension,
rectangular difference and sample moving collision
counts.
