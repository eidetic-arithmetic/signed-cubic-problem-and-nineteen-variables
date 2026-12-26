# Crossing the three residue classes on a cubic

## Theorem

Let $D$ be a smooth projective cubic over a number
field $F$, with an $F$-point. At a finite completion
$k$ assume that after some tower of quadratic
extensions the equation in local linear coordinates
and up to a scalar is
$$
\begin{aligned}
 C={}&XY(X+Y+\pi L(z,w))\\
   &+\pi X(q(z)+c(z,w)+\pi q'(w))
      +\pi Y(s(z)+d(z,w)+\pi s'(w))\\
   &+\pi A(z)+\pi^2(B(w)+M(z,w)+N(z,w)).
                                                               \tag{1}
\end{aligned}
$$
Here $\pi$ is a uniformizer at that stage. All forms
are integral, $L$ linear, $q,q',s,s'$ quadratic,
$c,d$ bilinear, $M,N$ of bidegrees $(2,1),(1,2)$
respectively, and $A,B$ cubic. Assume
$$
 \{\dim z,\dim w\}=\{2,3\}\ \text{or both are three},
 \qquad \bar A,\bar B\ \text{anisotropic over the residue field}.
$$
Thus the number of variables is seven or eight.
There is **no restriction on any mixed coefficient**
in (1) and no excluded residue characteristic.

Then one can replace the component at $k$ arbitrarily
in the closure of $D(F)$ in any finite product of
local point sets. In fact a dominant rational map
from affine space over $F$ has dense local image
at $k$.

This family has **no line even after any further
quadratic tower**. The obstruction to ordinary chords
is quite concrete, but a twisted cubic crosses it.
The proof uses [the exceptional net](twisted-net.md#local-theorem)
and lifts a curve by solving four equations of
different weights.

## The three regions

An anisotropic binary cubic over a finite field is
separable irreducible. An anisotropic ternary cubic
is a product of three conjugate independent linear
forms. Indeed an integral smooth plane cubic has a
point by Hasse, an integral singular one has a unique
singularity rational over the base, and a remaining
rational line would give a point as well. The three
conjugate forms must be independent by descent of
their common kernel. Thus both anisotropies persist
over residue extensions of degree prime to three.

Normalize the original valuation by $v(\pi)=1$.
In any extension of degree prime to three the sizes
$$
                  \min(v(X),v(Y)),\quad
                  v(z)+1/3,\quad v(w)+2/3
$$
have distinct fractional classes modulo the value
group, for nonzero blocks. Here and below vector
valuation means the minimum over its entries.
The only terms besides the pure blocks that
can have exact weighted degree three with no
extra valuation are $\pi X c,\pi Y d$. These
involve all three blocks. If a tail has the least
size it dominates by anisotropy. Thus on every
point one can normalize $X,Y$ to minimum valuation
zero and the two other sizes are positive. The
projection reduces to exactly one of the three
roots of $XY(X+Y)$, and the derivative in the
binary coordinates is nonzero on reduction.
There can be no line. Projection onto $X,Y$
would be injective on its vector plane and hence
surjective, impossible after enlarging the residue
field if necessary. Any ordinary chord with two
different projections has all three, since in the
basis of the two endpoints the binary restriction
reduces to a separable cubic with the three
different projected roots. Thus one region is
closed under taking ordinary chords of its points.

It suffices to treat $\dim w=3$. If necessary
pass to a ramified quadratic extension $\lambda^2=\pi$
and put $w=w_{\rm new}/\lambda$, leaving $z$
unchanged. The old $w$ now has weight $1/3$ for
$\lambda$, the old $z$ has weight $2/3$. Interchange
their names. All terms have weight at least three
in the sense just used, giving again (1).

Work henceforth at a finite stage with uniformizer
$\pi$ in (1), allowing large unramified extensions
of degree a power of two. Every local point there
has integral tails in the normalization. Given
two points from different regions, take them as
the first two basis vectors, leaving the tail
vectors unchanged. On that binary space the form
is $XY(uX+vY)$ with $u,v$ units, so restore
$XY(X+Y)$ by units. If there are now $X^2,Y^2$
terms times linear tail forms, remove them by
adding multiples of the first two vectors to the
tail vectors, since the two derivatives of
$XY(X+Y)$ have unit coefficient matrix on the
two squares. These multiples are divisible by
$\pi$. Formula (1) is retained. Indeed every
old term with two $w$ factors was divisible by
$\pi^2$ and every old term involving tails by
$\pi$. Substituting the new tail shifts in the
binary variables does not change either leading
pure tail cubic up to units. In particular the
adjustments to the two-$w$ terms from the chord
itself contain at least two factors of $\pi$.
Thus it suffices to join the $X,Y$ axes in (1).

## The six coefficients

Seek a parametrized twisted cubic joining those
axes by putting
$$
 \begin{split}
 X&=1+\pi\alpha t,\qquad Y=\pi(\beta t^2+\rho t^3),\\
 Z&=z t+\pi h t^2,\qquad W=l t+w t^2,\qquad \rho\text{ a unit}.
 \end{split}                                                    \tag{2}
$$
The expressions are homogenized to degree three.
Require $z,w$ nonzero on reduction, so that the
four columns are independent. The coefficients
of degrees $0,1,8,9$ vanish by construction.
For degrees $2,3,4,5,6,7$ divide respectively by
$$
                   \pi,\quad\pi,\quad\pi^2,\quad
                   \pi^2,\quad\pi^2,\quad\pi^3.
$$
All six equations are integral. In the next
calculation we omit bars on residue forms.
Degrees two and seven give
$$
      \beta=-q(z)-c(z,l),\qquad
      \alpha=-(s'(w)+d(h,w))/\rho.                             \tag{3}
$$
Degrees three and six give
$$
       \rho+c(z,w)+A(z)=0,\qquad
       \rho^2+\rho d(z,w)+B(w)=0.                              \tag{4}
$$
For the two middle equations only the following
parts are needed. After (3), degree five is
independent of $h$ and affine linear in $l$ with
linear term
$$
             dB_w(l)+\rho d(z,l)-(2\rho+d(z,w))c(z,l).
                                                                    \tag{5}
$$
Degree four is affine linear in $h$ with linear term
$$
             dA_z(h)+c(h,w)-(2+c(z,w)/\rho)d(h,w).               \tag{6}
$$
Here $dA,dB$ denote differentials, and $d(-,-)$
is the bilinear coefficient. For example the
quadratic binary part in the expansions of degrees
four and five gives $2\alpha\rho+\beta^2$ and
$2\beta\rho$, and the corrections from $XQ,YR$
give in degree four
$q'(w)+c(h,w)+\alpha c(z,w)+\beta(s(z)+d(z,l))$,
in degree five $\beta d(z,w)+\rho(s(z)+d(z,l))$.
The $L,M,N$ terms do not enter either linear term
(5),(6). These identities are checked
[symbolically](weighted_twist.py).

## A norm surface in the residue field

Choose $z$ with $A(z)\ne0$ and $dA_z\ne0$. Write $a=A(z)$, put $w=\rho v$
and abbreviate $c_v=c(z,v),d_v=d(z,v)$. Then (4)
is equivalent at nonzero factors to
$$
           aB(v)=(1+c_v)(1+d_v),\qquad
                      \rho=-a/(1+c_v).                          \tag{7}
$$
This surface is geometrically integral. Its leading
part is the product of three conjugate independent
linear coordinates. A geometric factorization must
partition these coordinates in a way invariant under
the transitive cyclic permutation. Hence only three
affine linear factors are possible. In that case the
three shifts are nonzero by the constant term.
The homogeneous quadratic part must vanish on each
of the three coordinate axes and be nonzero. But
$c_v d_v$ cannot do this. A nonzero base-field
linear form is nonzero at every coordinate axis
by conjugacy. This is the desired contradiction.

The surface has a smooth dense open with $B(v)\ne0$
and both rows (5),(6) nonzero. For (6) multiply by
$1+c_v$ and use (7), giving a vector of polynomials
of degree at most two with nonzero constant $dA_z$.
The choice of $z$ is available on a dense open
since $A$ is separable in two variables or a product
of independent coordinates in three. At three one
does need to avoid a possible gradient zero of the
binary cubic.
For (5) divide by $\rho$ and multiply by $1+c_v$,
obtaining
$$
       -a\,dB_v+(1+c_v)\big(d(z,-)-(2+d_v)c(z,-)\big).
$$
The three partials of $B$ are linearly independent
since it is a product of three independent variables.
Their values cannot be confined to the span of the
two fixed covectors. Hence this vector too gives
a nonzero polynomial of degree at most two. The
cubic surface cannot be contained in either zero set.

By [Ghorpade–Lachaud, Theorem 11.1](https://arxiv.org/abs/0808.2169)
and bounded degrees the required open has residue
points over every sufficiently large residue field
in the tower. The bound is uniform in (1).
The two equations (4) have independent differentials
in $w,\rho$ by elimination and smoothness in (7).
Now solve the fifth coefficient for $l$, then the
fourth for $h$, using (5),(6). Together with (3)
this is rank six. Hensel lifting proves existence
in (2), including in residue characteristics two
and three.

## Smoothing the span

The calculation also gives smoothness of the
parameter space of parametrized curves on $D$
at the lifted curve. Indeed in an $n$ by $4$
matrix of columns the ten equations are the ten
coefficients of the restricted binary form.
Varying the end columns supplies the constant and
last coefficient by smoothness. With those columns
fixed, the $Y$ entry of the first interior column
and $X$ entry of the second supply degrees one
and eight by the ordinary chord. Keeping them zero,
the six derivatives just found supply the remaining
six degrees over the local field, where division
by $\pi$ is harmless. Varying $\rho$ also preserves
the two end points and all four extreme equations.
Thus the space has dimension $4n-10$ and is smooth
here.

We need to approach the curve by twisted cubics
whose spans cut **smooth** cubic surfaces. Here
is the argument for this point. Work near the
given matrix over the large finite local stage.
For the span $W$ of any nearby such matrix the
surface $S=D\cap\mathbb P(W)$ has no singular
point over any extension of degree prime to three.
Indeed $W$ contains two points projecting to
different binary roots. Normalize these as in
(1). At every point over such an extension the
two binary partials do not vanish together, by
the weight comparison. The binary coordinate
directions belong to $W$. The surface is
geometrically integral. Otherwise there is a
plane over the base field giving a line, or three
conjugate planes whose rational points must be
singular. Both alternatives are excluded.

If the singular locus contained a curve, it would
be a single line defined over the base. Indeed
joining pairs of singular points gives lines on
the surface. A nonlinear planar curve would thus
give a plane, and a nonplanar one would fill
three-space. For the latter assertion projections
from any point of the curve give cones over the
curve lying on the surface, which would therefore
have all those points as vertices. Two distinct
singular lines would likewise give a plane or
three-space. Thus singularities are isolated.
There are at most four by
[the four-singularity bound](residue-lines.md#lines-through-a-general-point),
whose proof applies in characteristic zero too.
The degree restriction leaves, on a singular
surface, exactly three conjugate singular points.

We bound the space of matrices with such spans.
The Grassmannian of four-spaces has dimension
$4(n-4)$ and singular sections form a proper closed
subset by smoothness and Bertini. On a fixed
surface with three isolated singular points, consider
twisted cubics either avoiding them all or passing
through all three. These are the only possibilities
for a curve over the local field, by conjugacy.
Each of these families has dimension at most two
geometrically, as follows.

For a twisted cubic $T$ the derivative from
$N_{T/\mathbb P^3}$ to $\mathcal O(9)$ on the
parameter line has image $\mathcal O(9-e)$ where
$e$ counts its common zeros with multiplicities.
These are the zeros of the surface gradient on $T$.
For a curve avoiding the singularities $e=0$.
For a curve passing through all three the orders at
the three marks are equal for a curve defined over
the local field. They are each one. Indeed after
factoring the squared diagonal from the polar
as in [the residual point map](twisted-net.md#four-initial-points)
the bidegree is $(4,1)$, so $e\le4$. The polar
is nonzero and has the same common divisor in
the first parameter as the four gradient entries,
since the coordinate cubics are a basis.

Thus it suffices in the second family to count
the locally closed stratum with three simple zeros.
The kernel in the normal bundle is a line subbundle
of degree $10-(9-e)=1+e$, by the Euler and tangent
sequences for the twisted cubic. Infinitesimal
deformations of the embedded curve on the fixed
surface give sections of this kernel. At each of
the three required points the normal displacement
must vanish, since the point stays on the curve.
This subtracts three from degree four in the second
case, leaving at most two sections in either case.
Equivalently one can mark the preimages, since
the parametrization is an embedding and movement
of a mark accounts only for tangent displacement.
This proves the dimension bound on the indicated
strata.

Allow four more dimensions for choice of
parametrization and common scalar. The matrices
in question are therefore in constructible sets
of dimension at most
$$
                    4(n-4)-1+2+4=4n-11.
$$
These are geometric incidence counts, using either
avoidance or the three simple marked points for
the fiber bounds. Consequently their closures cannot
contain any local open at our smooth matrix of
dimension $4n-10$. This proves the smoothing
assertion, with the two endpoints allowed to move
an arbitrarily small amount.

## From the curves to all points

Over the upper completion take the
[initial rational map](twisted-moves.md#the-first-open-set)
with image containing an open neighborhood of the
rational seed. Use a single
[four-input operation](twisted-moves.md#a-single-map)
over the corresponding number field. The kernel
of the four skew rows can be parametrized without
a fixed minor by taking arbitrary linear combinations
of the signed maximal-minor relations on each five
columns. These span at every rank-four matrix.
Affine representatives may likewise be normalized
by independent variable linear forms. Thus the
same rational map works for all the sections.

For any point in either other region, join it to
the seed by (2). Approximate that curve by curves
on smooth sections as just proved. Their first
endpoints remain in the initial open, so the
[twisted net theorem](twisted-net.md#local-theorem)
puts the second endpoints in the new image closure.
Taking limits covers both other regions. Apply
the same operation once more with the new map
as input. For every target there is a starting
point in a different region in the interior of
the preceding closure. All three regions occur by
the binary restriction. Approximation of four
inputs from a closure suffices by continuity on
the ordinary parameter opens. Hence the second
map has dense local image.

The entire tower used has quadratic steps. Descend
this map by [coalescing conjugates](tower-lines.md#descent-of-the-map)
and apply the two-center argument there. This gives
the stated unrestricted replacement.

[The checks](weighted_twist.py) verify the six
weighted equations and the two rows symbolically,
and find usable residues for twelve samples at
each of $2,3,5,7,11,13$. The proof allows a larger
unramified quadratic tower even if the starting
residue field is already large enough in a sample.
