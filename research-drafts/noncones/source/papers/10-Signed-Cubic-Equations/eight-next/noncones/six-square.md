# Six cubic coordinates and a square with arbitrary singularities

## Results

For a rational cubic form $C$ let $k(C)$ be the largest **vector**
dimension of a rational linear space on which $C$ vanishes. Its
radical consists of the $z$ with $\partial_z C=0$ identically.

**Integral Hasse principle.** Let $G$ be a rational cubic polynomial
in six variables $x$, and let $a$ be a nonzero rational number.
Suppose
$$
               C=G_3,\qquad \operatorname{rad}C=0,\qquad k(C)\le1.
                                                               \tag{1}
$$
Then on every full rational lattice coset the equation
$$
                            G(x)+a y^2=0                       \tag{2}
$$
has an integral point if and only if it has one on the coset over
$\mathbf Z_p$ for every prime $p$. When such points exist they are
Zariski dense and approximate arbitrary finite lists of integral
local points. In particular this holds whenever $C$ has **no
nonzero rational zero**. There is no geometric smoothness
requirement on $C$.

The same conclusion holds for $F(x,y,u)$ with arbitrarily many
parameters $u$ provided
$$
        F_3(x,y,0)=C(x),\qquad [y^2]F\ne0,\qquad
                           C\text{ satisfies (1)}.              \tag{3}
$$
The coefficient here can depend on the parameters.

**Decision.** Each of the following classes admits an algorithm for
integral solubility on every full rational lattice coset.

1. All cubics in seven active variables whose leading form has
   nonzero radical.
2. All cubics in eight active variables with a nonzero rational
   vector $e$ and rational hyperplane $L\ni e$ such that
   $$
                       (\partial_e F_3)|_L=0.                 \tag{4}
   $$
   In particular this includes every rational singular direction
   with polar of rank at most one or split rank two. At a smooth
   point it includes the case where the tangent section is a cone
   with vertex that point. No restriction is placed on the
   lower terms.

Here are the deductions. In seven variables apply the
[two missing directions theorem][two] if possible. With a single
missing direction, either the equation is
[linear along that direction][linear] or completion gives (2).
In eight variables take $u$ cutting out $L$ and the coordinate $y$
along $e$. The top at $u=0$ is a form $C$ in six further coordinates
by (4). If the squared coefficient vanishes, use [the linear
decision][linear]. If $C$ has a radical and $k(C)\le1$, it has
exactly five essential variables. Take the radical line together
with $e$ for the [binary block theorem][binary], including the
case of identically vanishing determinant. In either dimension
when $k(C)\ge2$ adjoining $e$ or the missing coordinate gives
a [rational plane at infinity][plane]. These cases can be run
by parallel search for such a plane, a point and a failing
modulus. Compactness and the Hasse principle ensure termination
in the remaining cases. All coordinate changes transport the
lattice. A promised pair in (4) can itself be enumerated.

For example let $K=\mathbf Q[T]/(T^3+T+1)$, let $r,s\in K$ and
put $C=N(r)+5N(s)$ using the field norm. The prime five is inert,
so $C$ is anisotropic over $\mathbf Q_5$ by valuations modulo
three. Geometrically it is a sum of two products on disjoint
triples, with a two-dimensional singular cone. The theorem
applies with arbitrary $uR_2(r,s,u)$ and all lower terms in
$$
               C+y u^2+uR_2(r,s,u)+F_{\le2}(r,s,y,u)=0 .
$$
It gives the full local criterion when $F_2(e_y)\ne0$.
The seven-variable equation (2) for this $C$ also has that
criterion, even with mixed quadratic terms in $r,s$.

At the critical scale the absolute bound from the six short
coordinates loses all its margin. Compared with the
[smooth calculation][smooth], there are three difficulties.
We need a sharp geometric Hessian bound, more than one
critical point for the Fourier transform with a nonzero
last frequency, and strict savings for the rational
exceptional levels. We resolve the second problem with a
surface cut out by three polar quadrics. For the transform
at zero last frequency we allow a rank-one phase and prove
a signed limit.

## The geometric rank bounds

Write $g=\nabla C$, $M=\nabla^2 C$ and $\Sigma=\{g=0\}$.
Work over the algebraic closure in characteristic zero.
Under (1) we prove
$$
 \dim\Sigma\le2,\qquad
 \dim\{x:\operatorname{rank}(M(x)+A)\le r\}\le r
                                \quad(A\text{ constant}),       \tag{5}
$$
for symmetric $A$, and
$$
       [g]\colon\mathbf P^5\dashrightarrow\mathbf P^5
       \text{ is generically finite of degree at least two}.   \tag{6}
$$
The form is geometrically irreducible. A rational linear
factor or three conjugate geometric linear factors would
give $k(C)\ge3$. These exhaust the reducible possibilities.
It follows that $G$ is geometrically irreducible too.
The equation (2) is geometrically integral by odd degree.

Call a list of coordinate weights admissible if all occurring
monomials of $C$ have nonnegative weight. Suppose first some
admissible list has negative total. Use
[weight descent][weights] and (1). In a rational basis there
is just one negative weight $-b$ and the sum of the positive
weights is less than $b$. The corresponding coordinate occurs
by zero radical. It occurs linearly with a quadratic coefficient
of rank one. Indeed a nonzero term of a maximal minor of rank $r$
requires positive mass at least $rb/2$. Hence in rational
coordinates
$$
                     C=s t^2+D(t,z),\qquad \dim z=4 .
$$
The form $D(0,z)$ is anisotropic, since a zero joins the $s$
axis to give a two-space. Its singular cone has dimension at
most one by the [singular weights][singular]. This gives
$\dim\Sigma\le2$ by $t=0$. The rank-$j$ loci of the $zz$ block
at each fixed $t$ have dimension at most $j$ by the
[finite singular intersection argument](split.md#a-rank-lemma-for-affine-gradients)
applied in four variables. At $t\ne0$ the full rank is $j+2$
by eliminating the $s,t$ block. At $t=0$ it is at least $j$,
with equality for at most one $s$ for each $z$, since the
$tt$ entry has nonzero slope. These give (5) at $A=0$,
which suffices by cutting at infinity.

In this case (6) follows in the chart $t=1$. In the
dehomogenized gradient the four outputs $D_z(1,z)$ determine
$z$ up to generically finite choice and the remaining output
determines $s$. There are at least two simple choices of $z$
for general outputs. Indeed the homogeneous map $D_z(0,z)$
is dominant with nonzero Jacobian by the rank bound and has
opposite simple preimages at a general output $w$. These
persist in $D_z(h,Z)=w$ near $h=0$, giving the assertion
at $t=1$ by scaling.

For the rest of the geometry assume **all admissible lists
have nonnegative total**. The [singular weight calculation][singular]
now gives $d\le\min(6-r,2r-3)$ on any positive-dimensional
singular cone stratum of dimension $d$ and rank $r$.
Thus rank one cannot occur and rank two occurs at only finitely
many projective singular points. Moreover $\dim\Sigma\le2$.
Indeed the [six-dimensional endpoint](../../eight/ranks.tex#L44-L122)
handles the only remaining possibility, dimension three and rank
three. Its weight-zero calculation uses just the nonnegative-total
condition and gives the symmetric three by three determinant.
The descent at the end of that proof actually identifies the
whole rational space with the symmetric matrices up to a scalar
in the determinant. The lifted semilinear action is on a
three-space and acts on matrices by the symmetric square.
In a descended basis, matrices with last row and column zero
give $k(C)\ge3$.

To prove (5), start on $C=0$ with $A=0$. On singular strata
the bounds already suffice. On a smooth conical stratum of
dimension $d$ and Hessian rank $r$, let $K,T$ be the Hessian
kernel and stratum tangent at a general point. The
[smooth weights][weights] give
$$
                    0\le -3+\dim(K\cap T)-3d+4r .
$$
If $d>r$, this forces $d=r+1$ and $K\subset T$ since
$\dim K=6-r$. Thus the gradient restricted to the stratum
has general fibre dimension $6-r$ by generic smoothness.
Every affine gradient fibre has dimension at most two by
intersection at infinity with $\Sigma$. Hence $r=4$, $d=5$.

This last case cannot occur. Differentiating the rank condition
gives $g(K)\subset T^\perp$, a line. On the two-space $K$
there is therefore a nonzero $p$ with $g(p)=0$. The original
point lies in $\ker M(p)$ by symmetry. But this union over
$[p]\in\mathbf P\Sigma$ has dimension at most four, since the
projective locus is at most a curve and rank two occurs only
at finitely many points. This proves the bound on $C=0$.
The [gradient-pair argument](../../nonary/geometry.tex#L113-L124)
gives the entire ambient bound. In detail the incidence
$M(x)y=0$ has the same dimension with or without $C(x)=0$.
After the change to $y+x,y-x$ one compares pairs of equal
gradients with pairs of equal gradients and values. For equal
gradients the extra condition is $C(x)=0$ by expansion. The
value is constant on each irreducible component of a gradient
fibre by Euler and differentiation, so taking both points on
one maximal component preserves dimension. Now cut at infinity
for the constant matrix in (5).

In particular $\det M\not\equiv0$ in both cases, and
$\operatorname{rank} M\ge5$ generically on $C=0$.
For any fixed subspace and any constant symmetric matrix on it,
the locus where its sum with the restriction of $M(x)$ has
corank $d$ has codimension at least $d-2$. Indeed on its kernel
$W$ the span of $g(W)$ has dimension at least $d-2$ since
$\dim\Sigma\le2$. Differentiating the rank equations puts the
tangent in its annihilator. This last proof applies in all
large characteristics, uniformly in the subspace and matrix.
The fixed dimension bounds spread out by reduction and the
degrees in these counts are uniformly bounded.

## The surface of three polar quadrics

We prove (6) in the nonnegative-total case. Let $V$ be the
six-space and let $E\subset V$ be a general three-space. Consider
the surface
$$
                  S=\{[z]:\ell\cdot g(z)=0\quad(\ell\in E)\}.
$$
The map $[g]$ is dominant by (5). If it were birational, $S$
would be an integral rational complete intersection. In fact over
mutually isomorphic opens we get an open of a general plane, and
the remaining points have dimension at most one. For the latter
assertion the base locus has dimension at most one, and off the
base the complement of the chosen open has dimension at most
four before imposing the three general equations. Thus the
intersection has pure dimension two, is generically reduced
and has no embedded components by complete intersection.

We show that its singularities are isolated and, analytically
over the complex numbers, hypersurface double points in three
coordinates of quadratic rank at least two. Away from the base
use Bertini. At $[p]\in\mathbf P\Sigma$ the differentials of
the equations are $M(p)E$. Where the rank of $M(p)$ is $r\ge4$,
failure of independence has codimension $r-2\ge2$ in the
Grassmannian for fixed $p$. Thus these points cause no failure.
Likewise rank three at isolated points causes none.

On any rank-three curve of the base, the three differentials
fail independence at most at finitely many smooth general points
of the curve, with rank exactly two and simple determinant zero
along the curve. To see this remove finitely many exceptional
points first, which are avoided by independence as above.
Trivialize the rank-three image bundle along the smooth curve
locally. For an ordered triple in $V$ the map to the three
columns in this bundle is surjective in each fibre. The rank-two
determinantal incidence is therefore smooth of codimension one
and rank at most one has codimension four. Apply generic
smoothness to the projection onto triples. At any resulting
simple failure take constant combinations of the three equations
with the first two independent and the third differential zero.
The derivative of that last differential along the curve tangent
is nonzero modulo the first two differentials. Eliminate the
first two equations. The residual quadratic part consequently
pairs the curve tangent nontrivially with some vector, and
vanishes on the tangent itself because the curve lies on the
surface. Its rank is at least two.

At an isolated rank-two point, write $K=\ker M(p)$ and take
coordinates $(s,z,w)$ of sizes $1,3,2$ along $p$, the rest of
$K$, and a complement. With weights $-4,0,2$ the weight-zero
part is
$$
                            sQ(w)+D(z)
$$
with $Q$ nonsingular. The ternary $D$ has no radical, since
a small negative weight on an omitted coordinate would give
negative total while leaving every positive-weight term
admissible. Its Hessian is generically nonsingular. Here is a
short proof. A ternary cubic without radical has finite
projective singular locus, since a repeated factor would leave
at most two essential variables. If its Hessian were generically
singular then differentiating at general rank would make every
kernel vector singular for the cubic. Thus the kernel would be
a fixed line on a dense open, a radical direction by symmetry.
Now $E\cap K$ is a general line in $K$. Eliminate two independent
equations. The quadratic term of the remaining equation on $K/p$
is the corresponding general polar of $D$, hence nonsingular.

This proves the assertion on the singularities. By adjunction
$\omega_S=\mathcal O_S$. Its nonzero two-form extends regularly
to a resolution. Indeed the analytic splitting lemma gives
$uv+w^j=0$ at each singularity with $j\ge2$ by isolation.
Successive point blowups resolve these models, lowering $j$ by
two in the only chart that can remain singular. The discrepancy
is zero at each step by adjunction for a surface of multiplicity
two in a smooth threefold. A smooth projective rational surface
has no nonzero regular two-form. This contradiction proves (6).

## Primes and squares

Clear denominators, put $F=G+a y^2$, and write
$$
 A_q(v,h)=q^{-4}\sum_{\alpha\bmod q}^*\sum_{x,y\bmod q}
                  e_q(\alpha F(x,y)+v\cdot x+h y).
$$
Here $v$ has six coordinates, $h$ one, $e_q(b)=\exp(2\pi i b/q)$
and the star indicates units. For upper bounds we can maximize
the absolute value over common unit multiples of $(v,h)$.
As in [the two lists](one-square.md#two-lists-for-primes-and-their-squares),
use two nested sets of conical levels, in $v$ at $h=0$ and in
$(v,h)$ on $h\ne0$. At good primes use the list appropriate
**after reduction**, taking the highest level $i$ containing
the reduction, starting with level zero for the whole space.
We have
$$
                   |A_{p^e}(v,h)|\ll p^{e i/2},\qquad e=1,2,
                                                               \tag{7}
$$
with the following lower bounds.
$$
 \begin{array}{c|rrrr}
 i & 0&1&2&3\\ \hline
 c_i\text{, geometric codimension}&0&1&2&4\\
 \rho_i\text{, rational saving}&0&5/3&4&5
 \end{array}                                                    \tag{8}
$$
The second list stops at two. The first puts zero at level
three. The rational count at level at least $i$, in the
progression $v=v_0+m z$ with $h$ fixed and $z$ in a box of
radius $Y\ge1$, is $O_\epsilon(L^\epsilon Y^{6-\rho_i})$
where $L\ge2$ bounds all data including magnitudes.

Here are the details of the adaptation. In the case $h\ne0$
the [common contact incidence](../../affine-nine/transfer.tex#L20-L97)
gives (7) with the cone dimension of the contact at infinity,
zero if projectively empty. The cutoff at the prime before
the outer factor $p$ is $6+i$ in cohomological degree.
At the square the stationary factor is $p^8$. The vectors
$(z,b)$ of contact satisfy
$$
         v\cdot z+h b=0,\qquad g(z)=0,\qquad
                                    z\cdot dv+b\,dh=0 .
$$
Thus $i\le2$ by (5). In the case $h=0$, $v\ne0$, use
[the finite projection and the normal graph](one-square.md#contact-dimensions)
in six coordinates, with exactly the same weights $2,3,1$.
The cutoff is again $6+i$, including the finite-cover
pushforward. The contact satisfies
$$
       C(z)=0,\qquad v\cdot z=0,\qquad
                     g(z)\wedge v=0,\qquad z\cdot dv=0.
$$
Indeed over the smooth leading locus the weighted charts
eliminate all frequencies except its conormal, and over
$\Sigma$ use the finite-map incidence as there. The square
stationary equations give $y=0$, $G(x)=0$ and
$\alpha\nabla G(x)=-v$. The boundary of their normal
graph satisfies the displayed conditions. The differential
identities hold generically over every subvariety as in
the cited proofs. Fixed projective gradient on a contact
component off $\Sigma$ bounds its cone dimension by
$\dim\Sigma+1$, by vanishing of one nonzero component of
the gradient. At the origin of the first list use the
[individual cubic bound](https://arxiv.org/pdf/2005.04197#page=12)
of $O(p^4)$, a quadratic Gauss sum and the scalar sum.
At the square the stationary set has dimension at most
three including the unit scalar, since $\nabla G=0$ has
dimension at most two by cutting at infinity. This proves
the claimed ranges and estimates.

At the general point of any irreducible frequency subcone of
codimension $c$ in a level, the tangent annihilator contains
the contact by the differential identity. Projection of this
annihilator to $z$ is injective also on the second list
because $h\ne0$. Its image $U$ has dimension $c$ and the
contact lies in the singular cone of $C|_U$. Thus $c\ge i$.
Equality $c=i=3$ would fill $U$ with contact and occur only
in the first list. Since $\dim\Sigma\le2$, this incidence
would have projective dimension $2+2=4$ and dominate $C=0$
because each smooth point determines its frequency. But
$g(U)\subset\langle v\rangle$ gives rank $M\le6-3+1=4$
there by differentiation, contradicting (5).

Use this argument also on the closures of rational points,
where $U$ is rational at general rational points. For $i\ge2$
neither $c=i$ nor $c=i+1$ is possible. The first gives a
rational zero $i$-space, and the second forces the restricted
cubic to vanish or to have a repeated linear factor since
its singular cone has codimension at most one. Such a factor
is unique and rational, giving the same contradiction to (1).

For $i=1$ remove each rational linear component of codimension
one, retaining its proper exceptional cone and level two.
This is the [common drop in level][vertical]. Indeed its
annihilator line consists of contact, so projects to a
singular direction by the formulas above. For the second list
use the theorem on the line itself. For the first list adjoin
the $y$ axis. On this plane there is at least one quadratic
direction. If there are two, the remaining term after
completion is nonzero by irreducibility. Otherwise writing
$G=tB(z)+D(z)$ along the singular line gives $B\ne0$ by
(1) and $\gcd(B,D)=1$ geometrically. Thus the index $j_*$
of that theorem is zero in both cases.

A geometrically irreducible quadric component of codimension
one with dense rational points is impossible as well.
Its projective dual is a quadric spanning a space of vector
dimension at least three. The dual has dense rational points
by the Gauss map, and consists generically of contact since
the annihilator line is filled. On the second list projection
off the $y$ axis leaves span of dimension at least two, all
singular for $C$. Two independent rational singular vectors
give a zero two-space by polarization. The same contradiction
works on the first list if the contact is singular. Otherwise
the map to the contact is generically one-to-one by the
gradient formula, so the dual is dense in the irreducible
cubic $C=0$, impossible for a quadric.

All remaining codimension-one components of the rational
closure therefore have degree at least three. The fixed
$h\ne0$ slice preserves degree and geometric irreducibility
by dehomogenizing. Use the [uniform Pila estimate][pila]
on these components, saving $2-1/3$, and finite projection
on all other components. This proves (8). All sets used in
(7) spread out after deleting finitely many primes.

## A tail bound at all moduli

Allow a fixed scalar substitution
$F'=F(x_0+W x,y_0+W y)$ supported at a fixed finite set $S$
of primes, including the exceptions already made, $2,3$ and
the divisors of $a$. At each prime of $S$ require the
Hessian determinant of $G$ to have fixed finite valuation
on the chosen progression. Write $A'_q$ for the new sums.
All good-prime bounds persist by translation and scaling.
At $S$ the [fixed Hessian estimate][fixed] gives
$|A'_{p^e}|\ll_p p^{e/2}$.

For $q\asymp X$, put $B=X^{1/3}$. Define $r$ as the product
of the full powers at $S$ and all good prime powers with
exponent at least three. Put
$$
 b=b(q,v,h)=r\prod_{\substack{p^e\parallel q,\ p\nmid r\\
                     e=2\text{ or level }i\ge1}} p^e .
$$
We claim, for $\tau=1/100$ and $B\le Z\le X^2$, $|h|\le X^2$,
$$
             \frac1{XZ^6}\sum_{q\asymp X}\sum_{|v|\le Z}
                     b^\tau|A'_q(v,h)|\ll_\epsilon X^\epsilon .
                                                               \tag{9}
$$
All boxes use the maximum norm.

First consider the cube-free part $\ell=q/r$ alone. Take
$\ell\asymp D$, prime to $m$ and $S$, on the progressions
of (8), with $L$ also bounding $D$. We have
$$
 \frac1{D Y^6}\sum_\ell\sum_z b(\ell,v,h)^\tau |A_\ell(v,h)|
            \ll_\epsilon L^\epsilon\max\{1,(D/Y^3)^2\}.        \tag{10}
$$
For fixed $v$ write $J$ for the rational level. As in the
[divisor grouping](one-square.md#cube-free-moduli-in-a-progression)
put prime powers of reduced level greater than $J$ into $d_i$
at their reduced level $i$. Include **all** prime powers
dividing a power of $h$ when $h\ne0$, classified by their
horizontal level. Each $d_i$ has only $O_\epsilon(L^\epsilon)$
possibilities by divisibility of a nonzero level equation
or of $h$. After summing the remaining unrestricted factor,
the cost per frequency divided by $D$, before the weight,
is at most
$$
             (D/\textstyle\prod d_i)^{J/2}\prod d_i^{i/2-1}
$$
up to $L^\epsilon$. For $J\ge1$ this is at most $O(D^{J/2})$.
Charge the whole $D^\tau$ and use $\rho_J/3\ge J/2+1/18$.

If $J=0$ the unrestricted factor only pays the weight at
exact squares. This preserves the trivial sum bound since
$\sum_{m\ge1}m^{-2+2\tau}$ converges. Hence the charge is
at most $d_2^\tau d_3^{1/2+\tau}$ up to epsilon powers.
Use dyadic sizes of $d_i$ and $R_i=\operatorname{rad}(d_i)$,
with $R_i\ge d_i^{1/2}$. The [sieve for unknown divisors][flag]
on levels two and three gives proportion at most
$$
             O_\epsilon\big(L^\epsilon
                \min(Y,R_2R_3)^{-1}\min(Y,R_3)^{-2}\big).
$$
Here the geometric codimensions are two and four, and one
coordinate in each group reveals the divisor. The
[projection and run argument](one-square.md#cube-free-moduli-in-a-progression)
applies unchanged. In particular adjoin the horizontal
levels at $h=0$ to the closures from $h\ne0$. The central
slices still have codimension at least $c_i$ in $v$, and
one can use adapted finite projections retaining $h$.
The congruences are monic up to units since $(m,\ell)=1$.
At $Y\ge D^{1/3}$ the product of charge and proportion is
bounded up to epsilon powers. For $R_3\ge Y$ use $Y^3\ge D$,
for $R_3<Y\le R_2R_3$ use $Y R_3^2\ge D^{1/3}d_3$, and
otherwise use $R_2R_3^3\ge d_2^{1/2}d_3^{3/2}$. Decreasing
$Y$ below $D^{1/3}$ costs at most $(D^{1/3}/Y)^6$ in every
proportion used above. This proves (10).

At the good powers $p^e\parallel r$ write $e=3j+i$,
$i=-1,0,1$. Use the [Taylor majorant](one-square.md#a-shorter-period-at-fifth-powers)
in six coordinates and the Gauss sum for $y$. In that proof
the factor $p^{7j+7(j+i)/2}$ is now $p^{3e}$, leaving
$p^{e/2}$ times the majorant after normalization. Explicitly
a majorant after that factor is
$$
 p^{-j}\sum_{\alpha\bmod p^j}^*
 \sum_{\substack{x_*\bmod p^j\\\alpha\nabla G(x_*)=-v\bmod p^j}}
        p^{(\sum_{a<j}d_a+i d_{j-1})/2} ,
$$
where $d_a$ counts the Smith entries of $\nabla^2 G(x_*)$
divisible by $p^{a+1}$. This bound is independent of $h$ and
holds under all unit scalings. There are majorants of period
$p^\nu$ and mean $O(K^e p^\mu)$ as follows, adding the two
pieces at $e=5$.
$$
 \begin{array}{c|cc}
          &\nu&\mu\\ \hline
   i=0 & j& (j-2)_+\\
   i=1 & j& j-1\\
   i=-1,\ j\ge3 &j&j-3\\
   e=5,\ d_0\le2 &1&1\\
   e=5,\ d_0\ge3 &2&-3/2
 \end{array}                                                    \tag{11}
$$
Indeed averaging over $v$ leaves the weight averaged over
$x_*$. At the first digit the codimension saving is $d_0$
by (5). At later digits it is $(d_a-2)_+$ by the lower
block argument after (5), applied after eliminating entries
of smaller valuation as in the Taylor proof. The initial
net exponent $-d_0/2$ absorbs one later ordinary digit
because $d_1\le d_0$. Other ordinary digits cost at most
one, and a doubled final digit costs at most two. For
$i=1,j=2$ use $-d_0/2+\min(d_1,2)\le1$, and for $i=1,j=1$
the net cost is zero. For the short period at five discard
the second gradient test, charging at most $p^{d_0}$ lifts
for each scalar lift by linearity. The weight on the first
digit is then $p^{3d_0/2}$ before the codimension saving.
This proves (11).

Multiply the majorants by CRT, writing $M=\prod p^\nu$
and $H_r=\prod K^e p^\mu$ at the good powers for each
choice. In each class modulo $M$ apply (10) with
$Y=Z/M$ and $D=\max(1,X/r)$. Summing the classes gives
for the fixed $r$ and choice in (9), up to $X^\epsilon$,
$$
              r^{-1/2+\tau} H_r\max\{1,(M^3/r)^2\}.
$$
When $Y<1$ use one point per class and
$b(\ell,v,h)^\tau|A_\ell|\ll_\epsilon D^{3/2+\tau+\epsilon}$
instead. This suffices since $(M/Z)^6\ll(M^3/r)^2 D^{-2}$.
For each row of (11)
$$
              (-1/2+\tau)e+\mu+2(3\nu-e)_+\le-1-e/12.
$$
Enlarge $S$ to absorb $K^e$ by $p^{e/100}$ at good primes.
Thus the Euler sum converges, including at $S$, proving (9).

## The two Fourier transforms

Write $Y=\{F=0\}\subset\mathbf A^7$. At good primes
$$
 \begin{split}
       A_p(v,h)&=p^{-3}\sum_{P\in Y(\mathbf F_p)}
                          e_p((v,h)\cdot P) \quad ((v,h)\ne0),\\
       A_p(v,0)&=p^{-3}\sum_x\chi(-G(x)/a)e_p(v\cdot x).
 \end{split}                                                    \tag{12}
$$
The second formula includes $v=0$, with the quadratic character
zero at zero. As in the [sliced second moments][moments],
uniformly in $h\bmod p$,
$$
                       \mathbb E_v |A_p(v,h)|^2
                                     \le1+O(p^{-1/2}).         \tag{13}
$$
At $h=0$ use Parseval. Otherwise $p^6$ times the mean is
$\#Y-\#\{G=0\}+\sum_{P\in Y}e_p(2hy)$, by pairing the
two opposite square roots. Both the deviation of $\#Y$ from
$p^6$ and the last sum are $O(p^{9/2})$ by the individual
cubic estimate and the Gauss sum.

We use the [ordinary Fourier theorem](../../affine-nine/fourier.tex#L14-L46)
with the two inputs of [the smooth calculation][moments].
For $h\ne0$ use $\overline{\mathbf Q}_\ell[6]$ on $Y$ in
ambient dimension seven. For $h=0$ use its finite pushforward
to $\mathbf A^6$ and take the anti-invariant summand under
$y\mapsto-y$. On some fixed nonempty conical opens in each
frequency space, contained in level zero, (12) has the form
$$
        \operatorname{Tr}(\mathrm{Fr},\mathcal V_p)+O(q^{-1/2})
                                                               \tag{14}
$$
also over $q=p^j$ with the trace character and the corresponding
$q^{-3}$ normalization. Here $\mathcal V_p$ is zero or lisse
geometrically irreducible of weight zero with fixed rank.
The rank in the first case is at least two. In the second
case if the rank is one, the main term at $p$ is
$$
            \alpha_p(v)e_p(H(v)),\qquad |\alpha_p(v)|=1,\qquad
            \alpha_p(t v)=\chi_p(t)\alpha_p(v),                \tag{15}
$$
where $H$ is a fixed rational homogeneous function of degree
one, allowing zero, and $\chi_p$ is a multiplicative character.

We specify the transfer of this theorem since singularities of
the boundary and the affine locus are both allowed. In the
[common open proof](../../affine-nine/fourier.tex#L48-L138)
use the resolution of $Y$ with compactification over the
ordinary projective closure for the first transform. For
the second use a compactification over the projective **target**
of the finite map to $x$. Indeed $Y$ is finite over that
affine target, so the only boundary needed on the models of
that proof lies over its infinity. Use the same construction
for the smaller models from the blowup triangles. Thus the
boundary charts $1/T,z/T$ there apply on the respective
conical opens after excluding the duals of the image strata.
Here $T$ is a monomial in boundary coordinates. The top
perverse quotient of the constant input is the intersection
complex of weight six and the kernel has weights at most
five. Finite pushforward and taking the indicated summand
preserve the assertion on weights. The second top quotient
is simple, being the middle extension of the rank-one
anti-invariant system off the branch by the strict support
and cosupport bounds for finite maps. Fourier equivalence
with shift by the ambient dimension then gives (14) after
twisting by three. The uniform rank bounds follow as there
from the total Betti bound and exactness on the open.

The [linear projection proof](../../affine-nine/fourier.tex#L140-L235)
uses the same boundary models. At a finite target value $s$
the graph there has equation $z=sT$, a product pair, and
all vanishing cycles come from the interior. For the second
transform stratify the affine $x$ target, using the proper
maps from the resolutions to that target. General conormal
fibres are finite since conormals have the ambient dimension.
The tameness proof by resolving the projection on the
models and spreading out is unchanged. Consequently each
rank is fixed, the sum of the nonnegative finite Euler jumps.
An ordinary constrained critical point on the smooth locus
in the first calculation contributes one. In rank one the
[unique surviving value argument](../../affine-nine/fourier.tex#L237-L289)
gives (15), including the common character on all scaling
orbits.

For the rank in the first calculation let $h$ approach zero
with $v$ general. Scale the critical equations by
$x=h^{-2}X$, $y=h^{-3}Y_0$, and multiplier $\lambda=h^{-4}\mu$
where $\nabla F=\lambda(v,h)$. The limiting equations are
$$
                 g(X)=\mu v,\qquad 2aY_0=\mu,\qquad
                                     C(X)+aY_0^2=0 .
$$
By (6) there are at least two simple projective preimages,
all off $C=0$ for general $v$. Each gives one simple nonzero
scale since the two terms of the last equation have degrees
three and four in that scale. Thus there are at least two
simple critical points with nonzero multiplier persisting
for general $h$. They are ordinary Morse points by the
bordered Hessian criterion. We do not need finiteness of
the singular locus of $Y$.

Let $U_p(v,h)$ denote $|A_p(v,h)|$ on level zero and zero
elsewhere. The [fourth moment comparison][fourth] now gives
some $\eta>0$ on a positive-density Chebotarev set of primes,
$$
                  \mathbb E_{h\ne0}\mathbb E_v U_p(v,h)
                                           \le1-\eta.           \tag{16}
$$
When the second rank is at least two the analogous inequality
holds at $h=0$. When it is zero this follows from (14).
Indeed the comparison uses (12) on the conical opens of
(14), so its fourth moment identity with the two counts on
the product with $Y^4$ holds with the same dimensions and
twists. Geometric irreducibility and rank at least two give
the two invariant tensors. At primes splitting the fixed
lattices modulo three, the fourth moment is at least
$2-O(p^{-1/2})$ as in that proof. Together with (13) and
boundedness on level zero this gives the strict saving.
Restoring any level-zero points left out of the conical opens
costs $O(1/p)$ in these means. Only the **average** over
nonzero $h$ is needed.

## Completion and the signed limit

With $B=X^{1/3}$ and some $\delta>0$, uniformly in
$|h|\le X^2$ we have
$$
 \frac1{XB^6}\sum_{q\asymp X}\sum_{|v|\le Z}|A'_q(v,h)|
                  \ll (Z/B)^6+X^{-\delta}\qquad(Z\ge1).       \tag{17}
$$
For every **fixed** $h$, on each fixed box in $v/B$ and
fixed compact interval in $q/X$ inside $(0,\infty)$,
$$
                 \frac1{XB^6}\sum_q\sum_v A'_q(v,h)=o(1).     \tag{18}
$$
The same holds against any fixed continuous compactly supported
weight by (17). For $h\ne0$ one can take absolute values in
(18), and likewise for $h=0$ unless the second rank is one.

Here are the details. In (17) discard $b>X^{1/20}$ by (9)
for $Z\le X^2$, enlarging to $B$ when needed. Use a sufficiently
small epsilon. For the rest take $Z'=\max(Z,X^{1/4})$ and
write $q=b k$ with $k$ squarefree and all its factors at level
zero. For fixed $b$ the corresponding complete majorant at
$b$ is periodic modulo $b$ and has mean at most
$$
      H_b\ll H_r r^{1/2}
             \prod_{p\parallel b/r} K p^{-1/2}
             \prod_{p^2\parallel b/r} K
$$
summing over the choices in $H_r$. Indeed at primes of exact
exponent one in $b/r$ retain the level at least one condition.
At each fixed last coordinate the codimensions in (8) hold
by scaling or by the horizontal list. Thus (7) gives these
full means. We have $\sum_b H_b b^{-1+\tau}<\infty$ by (11)
and the same Euler calculation.

In each class modulo $b$ complete the smallest primes of
$k$ up to product $X^{1/5}$ since $Z'/b\ge X^{1/5}$.
The [initial product argument][initial] uses only the
pointwise bound on level zero and (13). Thus the mean on
the class of the product on $k$ is bounded by a constant
times $K^{j(k)}\prod_{p\mid k}(1+K/\sqrt p)$ where $j(k)$
counts primes omitted by completion. This has bounded
second moment in $k\le2X/b$ by the omitted-prime tail bound
there. It works for any fixed CRT scalars for each modulus.
Consequently the contribution for this $b$ before normalization
is $O(X(Z')^6 H_b/b)$. This proves (17) up to $X^2$, and for
larger boxes one may simply complete the entire modulus, using
the summable $H_b/b$ without any cutoff. The same calculation
with $K^2$ and (13) gives a bounded mean over $k$ of the
box mean of the **square** of the ordinary product for each
fixed $b$.

This also permits restriction to fixed $b$ for (18), with
tail $O(U^{-\tau}+X^{-\delta})$ beyond $U$. In a fixed
finite list of good primes of (16) exclude divisors of $Wb$
and, for $h\ne0$, of $h$. For all large $X$ the listed primes
dividing $k$ are completed. At $p\parallel k$ the actual last
frequency is $h/(Wb(k/p))$ by CRT. Apply the
[unit recovery calculation][unit]. The reductions of $k/p$
range uniformly over the units conditional on $p\parallel k$,
independently for the finite list by CRT modulo their squares.
Thus (16) gives a strict mean saving over the completed factors.
Cauchy–Schwarz with the preceding second moment of the
majorant leaves a bound tending to zero as the finite list
increases, by divergence of the sum of reciprocal primes.
This proves all the absolute assertions.

### The possible horizontal phase

It remains to handle $h=0$ in rank one. We give the dimension
changes in the [signed argument](../../affine-nine/limit.tex#L10-L102).
For fixed $b$ restrict the ordinary factors of $k$ above a
fixed cutoff $H_0$ to the conical open of (15). For primes
up to $B$ this removes proportion $O(\sum_{p>H_0}p^{-2})$
of $(k,v)$ by completion and divisibility of $k$. For primes
above $B$ the proportion is $O(1/B)$ by divisibility of a
nonzero polynomial value of polynomial height, including
separately the vectors on its zero set. Cauchy–Schwarz with
the box second moment just proved makes the cost arbitrarily
small. Replace (14) by (15) at these primes. The total
normalized error at fixed $b$ is bounded by a constant times
$\prod_{p>H_0}(1+Kp^{-3/2})-1$ in the limit, expanding the
product of the local error bounds and completing the fixed
small primes as in the cited proof. Absorb the small prime
part into $b$, still fixed, retaining arbitrary bounded
coefficients periodic in $v$ modulo $b$.

Using (15), CRT and the scalar substitution, the ordinary
product is now a scalar of modulus one times
$$
            \prod_{p\mid k}\mathbf1_{U_p^*}(v)\alpha_p(v)
               \ e_k\big(\overline{Wb}\,(H(v)-x_0\cdot v)\big)
$$
where $U_p^*$ is the conical open for (15) and the bar denotes
a modular inverse. The fixed period can be enlarged to $Wb$.
When $H(v)=z\cdot v$, the complete mean of
$A_p(v,0)e_p(-z\cdot v)$ is $O(p^{-3})$ by (12).
Restriction to $U_p^*$ costs $O(p^{-1/2})$ by (13).
Thus the local coefficient in the product has mean
$O(p^{-1/2})$, as required in the linear phase case.

We apply the [reciprocal prime theorem](../../affine-nine/reciprocals.tex#L9-L190)
in six coordinates. To verify this use, write the nonlinear
phase as a quotient $P/A$ of relatively prime integral forms
and use the [linear shift argument](../../affine-nine/values.tex#L8-L89).
Remove an arbitrarily small proportion where $A=0$ or
$\gcd(P,A)$ exceeds a fixed cutoff by the same codimension-two
sieve. Equality of two shifted values requires $A(v)/A(w)$
in a fixed finite set, leaving $O(B^{11})$ candidates.
For $v-w=m d$ with $d$ primitive of length at most $B^{1/3}$,
the number of pairs including the diagonal is
$O(B^{6+1+5/3})$. For the other candidates random integral
coefficients of size at most $B^{19/10}$ give collision
probability $O(B^{-19/10-1/3})$ by the primitive congruence
there. Thus some shift leaves $O(B^{263/30})$ exact
coincidences, with $263/30<9$.

All remaining estimates of the reciprocal prime proof use
the corresponding volume factors. More explicitly on each
class of its auxiliary modulus $s=X^{o(1)}$ put
$V_0=(B/s)^6$. The exact coincidences in the normalized
collision estimate cost at most
$O(B^{3+263/30}/V_0^2)=o(1)$. For nonzero differences use
$O(K^{\omega(d)}d^{11})$ zeros modulo squarefree $d\le B^{1/2}$
of the cleared coincidence polynomial in twelve variables.
It remains nonzero modulo large primes uniformly in the
shift by nonlinearity. Completion costs
$O(V_0^2 K^{\omega(d)}/d)$, giving the same logarithmic
bound by the divisor packing there. The high moment of the
reciprocal primes is one-dimensional and unchanged, and
summing the $s^6$ classes restores the box volume. For linear
phase the pairwise completion error is still $O_b(L^2/B)$
relative to volume on a marked prime dyad $L$. Thus the
theorem gives $o(XB^6)$ in both cases. Remove the cutoffs
in the order of the signed argument to obtain (18).

## Local points and the circle argument

First every local point in (3) can be approximated by smooth
ones. Translate a singular point to zero, writing the equation
as $Q_2+F_3=0$. When the nonsingular quotient of $Q_2$ has
a smooth null vector, use the implicit function theorem on
$Q_2(z)+t F_3(z)$ at such a vector, then scale by $t$.
If $Q_2=0$ the direction $e_y$ is a smooth zero of $F_3$
since the nonzero coefficient of $y^2$ must come from a
$y^2 u_i$ term. Scale that direction.

Otherwise the rank of $Q_2$ over $\mathbf Q_p$ is at most
four by the [local quadratic bound][local]. If its kernel
lay in the critical locus of $F_3$, cutting by $u=0$ would
leave a subspace of dimension at least three inside
$\Sigma\times\mathbf A^1_y$. By (5) this forces the $y$
axis to belong to that kernel. Then the squared coefficient
vanishes at the translated origin and the same $y^2u_i$
argument makes the axis smooth, impossible. Thus in the
kernel take a vector where $F_3$ or a derivative is nonzero
and perturb it along a general line to $w$. The points
$-Q_2(w)w/F_3(w)$ tend to zero since the numerator vanishes
to order at least two and the denominator to order at most
one. They are smooth by simplicity on their radial lines.

For (2), choose a scalar subprogression at $S$, including
all lattice, denominator and approximation primes. The
valuation condition used in (9) can be imposed while
retaining smooth integral local points everywhere. In fact
projection to $x$ is dominant, the Hessian determinant of
$G$ is nonzero by (5), and smooth local opens are Zariski
dense. Choose local points first and then shrink and use CRT.

Take $Q=P^{3/2}$ and a smooth nonnegative compactly supported
weight $w$ positive at a real zero of $W^3 C(x)+aW^2 y^2$
with $y\ne0$ and invertible Hessian, which exists by (5)
and oddness. As in [the two-scale delta formula][delta],
the count on this progression divided by $\gamma_Q P^{9/2}$
with $\gamma_Q\to1$ is
$$
 \sum_{q\ll Q} q^{-3}\int p(q/Q,t)
      \sum_{v,h} A'_q(v,h) J_P(t,Pv/q,Qh/q)\,dt .
$$
The support of $w$ is sufficiently small for the real estimates
there. The zero frequency gives a positive limit. Indeed
(17) at $Z=1$ gives absolute convergence of the singular
series since $XB^6=X^3$, and its local factors are positive
by smooth local solubility. The real integral is positive by
construction.

For nonzero frequencies take dyads $q\asymp X$ and
$1+|t|\asymp T$. Put $V=XT/P$, $D=XT/Q$. Then (17)
and the decay estimates give
$$
            O_N\big((1+D)^{-N} T^{-5/2}
                           ((V/B)^6+X^{-\delta})\big)
$$
as in [the nonzero frequency calculation][delta], decreasing
$\delta$ if needed. Here is the only uniformity change.
For $|h|>X^2$ use $|A'_q|\ll X^4$ trivially and sum the
$v$ weight at cost $O(1+V^6)$. The product of the two
decays in $D$ and $|h|/D$ supplies arbitrary extra powers
of $(1+|h|)^{-1}$, sufficient to absorb both this loss
relative to (17) and summation over $h$.

Thus the tails are negligible in the same order. The second
term is dyadically summable and each fixed dyad tends to zero
for nonzero frequency. In the first use
$T^{-5/2}(V/B)^6=(X/Q)^{1/2}D^{7/2}$. It remains to treat
$X\asymp Q$, bounded $T$, bounded $v/B$ and finitely many
$h$. Here apply (18) against the continuous limiting weight.
Indeed $P^{-3}F'(Pz_x,Qz_y)$ converges smoothly on the fixed
support, and the integral kernel on the compact range of
$q/Q,t$ is continuous. Approximate by boxes, controlling
the error by (17). Thus the count is asymptotic to a positive
constant times $P^{9/2}$. This proves the theorem for (2).

Finally for (3) use the [parallel sections argument][parallel].
On every fibre with nonzero squared coefficient completion
gives (2) with the same top $C$. The general fibre and total
space are geometrically integral, the latter since no
parameter factor divides the fixed cubic coefficients.
At the finitely many fixed places choose smooth local points
on smooth parts of such fibres, using density in local opens,
and retain solubility for nearby parameters. At every
sufficiently large unlisted prime, uniformly over integral
parameters, $F(x,0,u)$ has a smooth zero modulo the prime.
Its top $C$ is geometrically irreducible at good primes, so
the affine equation is too and the singular locus has smaller
dimension of bounded degree. Uniform Lang–Weil as in the cited
argument suffices. This also handles new divisors of the
squared coefficient. Choose parameters by approximation,
integral elsewhere, and apply (2) to that fibre with the
transported lattice. Approximation in arbitrary local opens
gives Zariski density by avoiding any given proper closed
subset at one extra place.

[Exact checks](check_six_square.py) cover the weight tables,
the collision margins and examples of both geometric cases.
The argument still needs the hyperplane in (4) for the
octonary application. In particular it gives no such
reduction when the full octonary leading form has no nonzero
rational zero.

[two]: ../../../../research/cubic-norm-strips/binary-affine.md#decision-theorem
[linear]: ../../../../research/cubic-norm-strips/status.md#one-linear-variable
[binary]: ../../../../research/cubic-norm-strips/binary-fibers.md#theorem
[plane]: ../../../../research/cubic-norm-strips/infinite-plane.md#theorem
[smooth]: ../../../../research/cubic-norm-strips/square-six.md#theorem
[local]: ../../../../research/cubic-norm-strips/square-six.md#local-points
[delta]: ../../../../research/cubic-norm-strips/square-six.md#the-delta-formula
[parallel]: ../../../../research/cubic-norm-strips/square-six.md#parallel-sections
[moments]: ../../../../research/cubic-norm-strips/square-fourier.md#geometry-of-the-two-transforms
[fourth]: ../../../../research/cubic-norm-strips/square-fourier.md#comparing-fourth-moments
[initial]: ../../../../research/cubic-norm-strips/square-moduli.md#completing-a-short-initial-product
[unit]: ../../../../research/cubic-norm-strips/square-moduli.md#recovering-the-last-unit-by-varying-the-modulus
[fixed]: ../../../../research/cubic-norm-strips/quinary-means.md#the-fixed-primes-and-good-squares
[weights]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/excesstwo.tex#L35-L71
[singular]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/singularbudget.tex#L18-L77
[vertical]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/verticallevels.tex#L1-L137
[pila]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/strictcontact.tex#L65-L81
[flag]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/flagsieve.tex#L45-L146
