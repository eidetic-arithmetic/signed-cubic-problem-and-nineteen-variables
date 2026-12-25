# Weak approximation at the finite places of a smooth cubic

## Theorem

Let $D:C=0$ be a smooth cubic in $\mathbb P^{n-1}$
over a number field $F$, with $n\ge7$ and
$D(F)\ne\varnothing$. In the closure of the
rational points in **any finite product** of
completions we can change **any nonarchimedean
component arbitrarily**, preserving all the others.

In particular $D(F)$ is dense in the product of all
the finite local point sets. No reduction conditions,
lines, block decompositions, bounds on ramification
or restrictions on residue characteristics are needed.
The proof starts with a rational point. The
[consequences for integer equations](#integer-equations)
distinguish the rational and integral existence
questions.

The proof uses two different operations with the
same net of quadrics of Alexeev and Schreieder,
[Two proofs of the Cassels–Swinnerton-Dyer conjecture for cubic surfaces, §4](https://arxiv.org/abs/2609.15930).
On a plane one can pull back to a cone and get
[an elliptic trace](plane-trace.md#pulling-the-equation-back-to-four-coordinates).
At a twisted cubic the exceptional net instead has
[two free linear syzygies](twisted-net.md#the-two-free-linear-syzygies),
and one can recover the whole local surface by
approaching the exceptional net.

## An ordinary chord

It suffices to start with rational $O$, keep its
other specified components to arbitrary accuracy
and aim for a target $P$ making an ordinary chord
with $O$. Such targets are dense by the two polar
tests and smoothness. Approximate a tuple in the
closure first by a rational seed and use limits.
Write $k$ for the selected completion, $K$ for
the union of its towers of quadratic extensions
and $\Gamma=\mathbb Z[1/2]$ for the value group
of $K$, with $v(k^\times)=\mathbb Z$. All lifts
in the argument will only require finite stages.

In coordinates on the chord with $O,P$ the two
axes the restriction is $XY(X+Y)$ up to changes
of scale. Choose complementary vectors eliminating
the $X^2,Y^2$ coefficients of their linear terms
by the two binary derivatives. Write
$$
 C=XY(X+Y+L(u))+XQ(u)+YR(u)+T(u),                           \tag{1}
$$
where $L,Q,R,T$ have degrees $1,2,2,3$ on the
remaining space $V$ of dimension $n-2$. Define
$$
             h(u)=\min\{v(L(u)),v(Q(u))/2,v(R(u))/2,v(T(u))/3\}.
$$
An infinite value off zero gives a line with $O$,
so [the local line theorem](tower-lines.md#replacement-theorem)
applies over the indicated tower. Whenever $h(u)$
is finite and in $\Gamma$ normalize it to zero by
scaling $u$. If any of $Q(u),R(u),T(u)$ then has
valuation zero, [the visible plane theorem](binary-plane.md#theorem)
gives exactly the desired replacement.

Assume for the rest of the proof that neither
case occurs over $K$. Thus whenever $h(u)\in\Gamma$
for a nonzero $u$, **only $L$ attains the minimum**.
On $\ker L$ every nonzero vector has
$$
             h(u)=v(T(u))/3\notin\Gamma .
$$
If this holds on all of $V$, take $V_0=V$.
Otherwise take $V_0=\ker L$ and choose $u_0$ with
$L(u_0)=1$ and $h(u_0)=0$, passing to a finite
quadratic stage if necessary. In this case write
$u=t u_0+u'$ with $u'\in V_0$. We call this case
the triangle, since the first three variables
reduce to $XY(X+Y+t)$.

## The two nonzero valuation classes

Reset the normalization at this stage so its
uniformizer $\pi$ has value one. The property
of lying outside $\Gamma$ is unchanged.
On $V_0$, $T$ is anisotropic. Its function
$v(T)/3$ is ultrametric. Indeed every independent
pair gives an irreducible binary cubic whose three
roots have the same valuation over a henselian
field. The factorization gives both the ultrametric
inequality and the predicted lower bounds on the
two mixed coefficients. See also
[the lattice argument](visible-plane.md#at-least-one-direction).

The lattice $h\ge0$ at this finite stage is full
by compactness of the unit sphere. Between this
lattice and its multiple by $\pi$ only grades
$1/3,2/3$ occur. Choose a lattice basis lifting
bases of their successive quotients, and denote
the corresponding variables by $z,w$. In this
basis the norm of a vector equals
$$
                   \min(v(z)+1/3,v(w)+2/3).
$$
This follows by scaling to the first nonzero
grade and using linear independence there. The
initial pure cubics $A,B$ after extracting
$\pi,\pi^2$ from their respective blocks have
anisotropic reductions. The coefficient bounds
for $T$ also follow by evaluating on combinations
of the basis vectors over arbitrarily large finite
unramified quadratic towers. More explicitly the
mixed binary bounds applied to the two block
vectors give orders at least two for $z^2w,zw^2$.
Inside a block all sums of integral basis vectors
still have at least the stated height by the
ultrametric inequality. These inequalities hold
also over every unramified quadratic tower, since
anisotropy of $T$ was over $K$. Evaluating at
arbitrarily many residue tuples proves the
coefficient assertions. By Chevalley–Warning
each grade has dimension at most three. Their
sum is at least $n-3\ge4$, so both are nonempty.

Here are the bounds for all the other terms.
Use weight $1/3$ per $z$, $2/3$ per $w$ and
zero on $X,Y,t$. Each coefficient has valuation
at least the sum of its weights. In the
triangle case the pure $Q,R,T$ coefficients
in $t$ vanish on reduction by $h(u_0)=0$. For the positive weights
the verification is as follows.

* For $L,Q,R$ on $V_0$ use their bounds by $h$.
  For any $z,w$ the ultrametric inequality over
  $K$ applied to the basis vectors gives at least
  the displayed minimum. Choose coordinates with
  valuations strictly above $-1/3,-2/3$ respectively
  approaching those thresholds. All the evaluated
  coefficients are integral, and arbitrary large
  residue fields after scaling give the asserted
  bounds on each monomial.
* In the triangle case fix such a tail vector
  $u'$. The pure tail evaluations of $Q,R,T$
  have positive valuation, as do their evaluations
  at $u_0$. In the three polynomials obtained at
  $u_0+s u'$ every mixed coefficient has positive
  valuation too. Otherwise shrink $s$ until all
  coefficients are integral and some mixed one
  a unit. This is possible in $\Gamma$ since
  the mixed powers of $s$ are one and two.
  Then choose a unit multiplier in a large
  residue field avoiding cancellation. This
  contradicts the failure of the plane test,
  since $L=1$. Vary the tail scales as above.

Thus without $t$ we have exactly
[the weighted model](weighted-twist.md#theorem)
in the full dimension, with block sizes at least
two and one block of size three. This proves the
theorem in that case. In the triangle case we may
write $S=X+Y+t$ and record all the terms at exact
weight, meaning coefficient valuation equal to
the weight sum. They are
$$
        XYS+\pi A(z)+\pi^2 B(w)
             +\pi(XC_1+YC_2+SC_3)(z,w),                      \tag{2}
$$
where the $C_i$ are bilinear and only their
residues matter. Every omitted monomial has
strictly larger valuation. We may interchange
the two block sizes by a ramified quadratic step
[as in the weighted calculation](weighted-twist.md#the-three-regions).
Consequently the only sizes to handle are
$(1,3),(2,2),(2,3),(3,3)$, with the first two
possible only in seven variables.

## Chords in the triangle

First consider any pair of smooth points on the
main plane $z=w=0$ in characteristic zero that
reduce to different open sides of the triangle
in (2). Permute the three main coordinates so that
the line between their reductions is
$$
                            S=\alpha X+\beta Y
$$
with $\alpha,\beta$ nonzero. In what follows one
endpoint is fixed, so that $\alpha$ is fixed and
$\beta$ varies along the other side. These points
are available by smooth lifting on the main plane
itself.

On the chord normalize the binary restriction
back to $XY(X+Y)$. On reduction this amounts to
substituting $X/\alpha,Y/\beta,X+Y$ for the old
coordinates $X,Y,S$ and multiplying by $\alpha\beta$.
Complete these two columns by a third main
coordinate $t$ with unit coefficient of $XYt$,
equal to one after normalization, and remove the
$X^2,Y^2$ terms linear in the extra variables
as in (1). This is done by integral operations.
Indeed take the third vector initially in the old
$S$ direction. The shifts for the square terms
all vanish on reduction, and the other binary
adjustments lift the displayed substitution by units.
Thus on $t=0$ we are again in
[the model for the six coefficients](weighted-twist.md#the-six-coefficients)
with residue forms
$$
 \begin{aligned}
 A_*&=\alpha\beta A,\qquad B_*=\alpha\beta B,\\
 c&=\beta C_1+\alpha\beta C_3,\qquad
 d=\alpha C_2+\alpha\beta C_3.                                 \tag{3}
 \end{aligned}
$$
Indeed shifts in the main coordinates by tail
forms have coefficients divisible by $\pi$,
strictly higher than either individual weight.
All exact-weight terms are therefore still
given by (2) after the indicated main substitution.

We will show that for every fixed $\alpha$, all
but boundedly many $\beta$ admit the lifted
twisted cubic through the two endpoints, over
a sufficiently large unramified extension of
degree a power of two. In (3) and the next two
sections work in the residue field.

## The two binary blocks

The residue incidence from
[the weighted lift](weighted-twist.md#a-norm-surface-in-the-residue-field)
is
$$
       (1+c(z,v))(1+d(z,v))-A_*(z)B_*(v)=0.                  \tag{4}
$$
For two binary blocks we claim this is geometrically
integral for all but boundedly many $\beta$ as above.

Work over the algebraic closure. Factor $A,B$ up to
constants into linear forms $U_i(z),V_j(v)$ for
$i,j\in\mathbb Z/3$. Normalize each triple to sum
zero, possible since the directions are distinct.
Every factor of (4) has nonzero constant, normalized
to one. Each factor is invariant under inverse
scalings of the two blocks. Indeed the scaling
torus is connected and permutes the finitely many
normalized irreducible factors. The highest terms
of a factor therefore use equal numbers from the
two triples. Frobenius cycles each triple and the
top product is squarefree. If there is a nontrivial
factorization, the resulting partition of the
three $U_i$ must be into singletons. Thus, after
permutation of the second triple, the left side
of (4) has to be
$$
                      \prod_i(1+\lambda_i U_i V_i).
$$
In particular $\lambda_0\lambda_1\lambda_2=
K_0(\alpha\beta)^2$ for a fixed nonzero constant
$K_0$. On $U_i=0$ the restrictions of $c,d$ are
the two remaining bilinear terms in some order,
by comparing sum and product. Frobenius implies
that the order is cyclically consistent. After
reversing indices if needed,
$c|_{U_i=0}=\lambda_{i+1}U_{i+1}V_{i+1}$.
Using $U_0,U_1$ as coordinates the first two
conditions give
$$
             c=\lambda_1 U_1 V_1-\lambda_2 U_0 V_2.
$$
Setting $U_2=0$ and using $V_0+V_1+V_2=0$ forces
all three $\lambda_i$ equal.

Now $c+d=\lambda\sum U_iV_i$ with a nonzero
fixed tensor on the right multiplying $\lambda$.
Read any of its nonzero entries. By (3) this
makes $\lambda$ an affine polynomial in $\beta$,
but its cube has to equal $K_0\alpha^2\beta^2$.
This is a nonidentity in all characteristics, so
at most three values work per permutation. This
proves the claim.

On this geometrically integral incidence the two
rows (5),(6) of
[the six equations](weighted-twist.md#the-six-coefficients)
are generically nonzero. The row involving $dA_*$
has nonzero constant in $v$ after clearing
$1+c$, as before, since $A_*$ is separable.
For the other, after clearing as there, the vector
is
$$
 -A_*(z)\,d(B_*)_v+(1+c)\big(d(z,-)-(2+d)c(z,-)\big).
$$
If the constant in $v$ vanishes identically,
$d=2c$. Then the linear part is nonzero unless
$c=0$ or the characteristic is two. In either
of those exceptions the derivative of $B_*$
remains, and is nonzero as a polynomial. Neither
row has degree over two in $v$ and hence neither
vanishes identically on (4). The derivative of
(4) in $v$ is generically nonzero too by the
leading term. Take the open with both norm
values nonzero. The same bounded-degree point
estimate and triangular Hensel lift as in the
weighted calculation now apply, allowing $z$
to vary in the residue incidence.

## The one-dimensional block at three

When the second block has size three,
(4) with a fixed $z$ with $A_*(z)\ne0$ is
geometrically integral by
[the norm surface argument](weighted-twist.md#a-norm-surface-in-the-residue-field).
All the derivative checks there apply if one
can choose $d(A_*)_z\ne0$. The only remaining
case is size one in characteristic three. Take
$z=1$. In row (6) the coefficient of $h$ is
now
$$
            \rho(c+d-cd),\qquad
            \rho=-A_*(1)/(1+c),
$$
where $c,d$ are evaluated at $(1,v)$. This is
generically nonzero unless both linear forms
vanish, by degree two and integrality of (4).
By (3) simultaneous vanishing as forms is
avoidable for all but at most one $\beta$ unless
$C_1=C_2=C_3=0$.

In the last case restore the third main coordinate
$t$ from (3), setting it equal to $\pi j T'$
in the curve formula, with $T'$ the parameter of
[that formula](weighted-twist.md#the-six-coefficients).
Here $j$ is a new free scalar. The only change
to the six reduced equations is the addition of
$\rho j$ in degree four. Indeed the $XYt$ term
contributes this, while $X^2t,Y^2t$ were eliminated.
The coefficient of $tzw$ is divisible by $\pi^2$
by the vanishing of all three bilinear forms.
All other terms have excess order at their
respective degrees by (2). The
[monomial verification](finite_seven.py) spells
out the thirteen possible types. Thus degree
four is solved with $j$ in place of $h$, and
the same rank-six lifting works.

In each case we have the four independent columns
and the surjective differential in the
[smoothing argument](weighted-twist.md#smoothing-the-span).
This argument applies in the full ambient space.
To check its singularity hypothesis, restrict to
the four columns, subtracting the two main axis
components from the middle columns. The resulting
four-variable form is the weighted model with
two one-dimensional tails of weights $1/3,2/3$.
Indeed the leading values on the two middle
columns are $A_*(z)$ and $B_*(w)$, where
$w=\rho v$, both units, and the possible extra
coordinate $\pi j$ is of higher order. The same
coefficient bounds and leading units hold in
nearby bases. Thus on every nearby four-space,
over any extension of degree prime to three the
weight comparison still forces binary dominance
and a nonvanishing binary derivative. Small
variations of the binary cubic preserve its
three simple roots. Consequently the bound on
singular sections used in that argument applies
verbatim. This justifies approaching our twisted
cubic by ones spanning smooth cubic surfaces.

## Finishing the approximation

The original binary points $O,P$ are on two
different open sides of $XYS=0$. Choose a point
$U$ on the main plane reducing to the third open
side, over a sufficiently large unramified
quadratic tower. As it varies on that side the
parameter $\beta$ above, with the first endpoint
fixed, ranges over the nonzero residue field
elements. This holds separately for $O$ and $P$
by permutation of coordinates. Avoid the bounded
exceptional lists for both. All open residue
incidences used above have bounded degrees, so
one sufficiently large field works by
[Ghorpade–Lachaud, Theorem 11.1](https://arxiv.org/abs/0808.2169).
Lift $U$ smoothly. We obtain the two links
$O,U$ and $U,P$.

Start with [the map through the seed](twisted-moves.md#the-first-open-set)
over a number field realizing the chosen quadratic
tower. Apply the four-input net as in
[the weighted proof](weighted-twist.md#from-the-curves-to-all-points).
The first link puts ambient neighborhoods of
$O,U$ in the local image closure. Indeed the
rank-six solve with the two extreme interior
conditions can be made keeping the endpoints fixed
projectively. It persists for small variations
of those endpoints on $D$ by the implicit function
theorem in characteristic zero. To be precise, the
scale $\rho$ of the second end column is still
a variable. The two extreme interior conditions
are solved by the two transverse binary directions.
The next six equations have independent differentials
in the remaining parameters, with the constant and
last coefficient already zero. For every nearby
pair one can then use the smoothing argument and
take limits of the two endpoints. The twisted cubic
on each smooth section meets the initial open at
its first end. Thus both endpoints are in the
closure by [the local net theorem](twisted-net.md#local-theorem).
The net uses all skew parameters as in the weighted
proof, so this is one map.

Repeat the operation, using the second link and
also the first to keep the neighborhood of $O$.
Descend through all quadratic extensions by
[coalescing conjugates](tower-lines.md#coalescing-conjugate-intersections).
Finally apply the [two-center construction](good-planes.md#descending-the-neighborhoods)
at $O,P$. This completes the proof.

## Integer equations

For a translated cone $C(x-b)=0$ with rational
vertex and full rational lattice coset condition,
a supplied rational point on the smooth projective
$C=0$ now suffices to decide the lattice problem
from seven variables. Test the vertex separately.
Otherwise test local nonvertex points at the
finitely many lattice and denominator primes.
Approximate their directions by the theorem and
scale the rational representative simultaneously
to the required local points. Then dilate about
$b$ by a positive integer clearing the remaining
denominators and sufficiently close to one at
the chosen primes. Both steps are ordinary
approximation and congruences. Conversely such
local points are necessary for a nonvertex
solution. This allows arbitrary simultaneous
finite approximation at those points.

For arbitrary lower terms the
[integral tangent criterion](tower-lines.md#an-integral-criterion)
now permits arbitrary finite local directions,
provided the seed is chosen in the indicated real
component. As explained there a rational seed
can be moved into an indefinite open at the real
place over $\mathbb Q$. This application retains
the transverse tangent assumptions. The
[trapped example](trapped.md#the-obstruction)
explains why these do not follow merely from
local integral solubility. The theorem here also
does not prove the initial Hasse principle.

## Verification

Run [the new checks](finite_seven.py) for the
cyclic factor calculation, extra monomials at
three and valuation thresholds. The supporting
files include [the weighted equations](weighted_twist.py),
[the rank-drop test](twisted_net.py),
[component calculations](component_trace.py),
[residue lines](residue_lines.py),
[plane enlargement](visible_plane.py) and
[the elliptic trace](plane_trace.py).
