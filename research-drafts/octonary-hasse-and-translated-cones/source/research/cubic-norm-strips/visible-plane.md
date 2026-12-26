# Enlarging a good plane without a ramified cubic extension

## Theorem

Let $k$ be a finite extension of $\mathbb Q_p$ and
$C$ a smooth projective cubic in $n\ge7$ variables.
Suppose $C$ restricts on a three-space to an integral
form $G$ with smooth plane cubic reduction. Over an
unramified extension of degree a power of three
followed by a tower of quadratic extensions, there
are **two further vectors** giving an integral
restriction in five variables whose reduction

* still restricts to $\bar G$ in the original coordinates,
* has no geometric vertex.

Thus we obtain a geometrically integral cubic
threefold of singular dimension at most one in the
residue field. Indeed any nontrivial factorization
would restrict to one on $\bar G$, and a singular
surface would meet the smooth plane section.
The result includes two and three. No hypotheses on
the mixed coefficients or on reduction of the full
equation are used.

The order of the extensions matters for
[descent along the section](plane-trace.md#replacement-theorem).
For the proof work in the union $K$ of such towers,
with the valuation normalized to have group $\mathbb Z$
on $k$. It is a field, closed under taking quadratic
extensions and finite unramified cubic extensions
of its finite stages. To see the common tower
property, finite towers of quadratic extensions
remain such after any base change, omitting trivial
steps. For a finite stage with residue degree $f$
over $k$, adjoining the unramified extension of
degree $3f$ of $k$ gives the unramified cubic over
that stage, by the residue fields. All powers of
two in the unramified extension can come after the
powers of three. Consequently its value group and
residue field are
$$
 \Gamma=\mathbb Z[1/2],\qquad
 \kappa=\bigcup_{i,j\ge0}\mathbb F_{q^{2^i3^j}},
                   \qquad q=\#\kappa_k .
$$
Only finitely many elements of the union are needed
for the conclusion. Every cubic polynomial over
$\kappa$ has all its roots there.

## Measuring one direction

Begin more generally with a subspace $W$ on which
$G=C|_W$ is integral with **independent first
derivatives in reduction**. This holds for the initial
plane. Indeed a missing derivative in coordinates
with last variable $z$ would give a singular point at
the common zero of the two other derivatives by
Euler and Bézout, except in characteristic three.
There the equation would be $a z^3+g(x,y)$.
The two binary derivatives are $y l,-x l$ with
$l$ linear by Euler. At a common zero choose $z$
to solve if $a\ne0$. If $a=0$ there is a vertex.

Take an integral complementary space to the span
of the partials in the quadratics on $W$, still
complementary on reduction. Choose the complement
$V$ to $W$ in the full variable space so that
$$
 C(X+t y)=G(X)+A_y(X)t+B_y(X)t^2+T(y)t^3,\qquad y\in V,         \tag{1}
$$
has $A_y$ in that complementary space over $K$.
This just subtracts vectors in $W$ via the partials.
The maps $A,B,T$ have degrees $1,2,3$ in $y$ and
are homogeneous. For a polynomial in $X$ use the
minimum valuation of its coefficients, with
$v(0)=+\infty$. Put
$$
                   h(y)=\min(v(A_y),v(B_y)/2,v(T(y))/3).
$$
It scales by $h(u y)=v(u)+h(y)$.

If $h(y)=+\infty$ for a nonzero vector then
smoothness gives $dT_y(w)\ne0$ for some $w\in V$,
since $B_y=0$. Replace $y$ by $y+\epsilon w$.
The order of $T$ is exactly $v(\epsilon)+v(dT_y(w))$
for small nonzero $\epsilon$, and those of $A,B$
are at least $v(\epsilon)-O(1)$. Thus one can get
a finite $h\in\Gamma$ with only the cube term leading.
If two directions are wanted at once, take a large
multiple of $y$ and a small multiple of $w$ instead.
Namely use $u y,u^{-2}w/dT_y(w)$ with $v(u)$
sufficiently negative. The reduction is $G+s^2 t$
in new variables $s,t$. All other new coefficients
vanish by (1) and the orders. This form has no vertex,
even at two, by independence of the old partials
and direct translation in $s,t$.

For finite $h(y)\in\Gamma$ normalize to $h(y)=0$.
Then the reduction in one more variable is not a cone.
A vertex must have nonzero last coordinate by
independence on $W$. Normalize the putative vertex to
$(X_0,1)$. Its directional derivative on $W$ gives
$d\bar G_X(X_0)+\bar A_y(X)=0$, forcing $X_0=0$
and $\bar A_y=0$. But translation in the last
coordinate does not preserve this polynomial, as
one sees by setting the starting coordinate to zero.
This argument also shows that the new derivatives
are independent unless
$$
                   \bar A_y=2\bar B_y=3\bar T(y)=0 .            \tag{2}
$$

### At least one direction

Whenever $\dim V\ge3$ there is a finite height in
$\Gamma$. Suppose otherwise. We have disposed of
infinite height. Thus every nonzero $y$ has
$h(y)=v(T(y))/3\notin\Gamma$. In particular $T$
has no nontrivial zero. The following dimension
observation will also handle one of the small
characteristics.

Take a finite stage containing the coefficients,
then allow all unramified extensions of degrees
$2^i3^j$ of that stage. This is a discretely valued
henselian field with residue $\kappa$. Normalize the
valuation on this field to have group $\mathbb Z$.
For any cubic form $T$ without nontrivial zeros there,
$\nu(y)=v(T(y))/3$ satisfies the ultrametric inequality.
On independent $y,w$ the binary restriction is irreducible,
so all roots of $T(y+s w)$ have the same valuation
by uniqueness of extension of a henselian valuation.
Taking the product of the three factors proves the
inequality, also for arbitrary scalings. Dependent
vectors are immediate.

For each possible fractional part $0,1/3,2/3$ the
graded piece of this norm has dimension at most one
over $\kappa$. Indeed at equal height the coefficients
of $T(y+s w)$ have at least the common order, by the
equal root valuations. After division by an element
of that order the reduction is a cubic with nonzero
constant and leading terms. It has a nonzero residue
root, giving cancellation. This shows proportionality
in the graded piece.

These dimensions sum to the dimension of the
space. Here are details to avoid any completeness
issue over the union. On each **finite** stage the
unit sphere for an ordinary basis norm is compact,
so $\nu$ is bounded above and below there. The
module $\nu\ge0$ is a full lattice by these bounds,
and its quotient by uniformizer multiplication
has a three-step filtration with the indicated
graded dimensions. The same calculation holds over
the unramified union once there is a uniform bound
on that sphere. In our application such a bound
follows from smoothness. Indeed whenever
$h(y)=v(T(y))/3$ for all $y$, a primitive $y$ with
$v(T(y))$ very large has $B_y$ of large valuation.
Also $dT_y(w)$ has valuation at least
$(2v(T(y))+v(T(w)))/3$ for each fixed basis vector $w$,
by the same factorization, or directly for dependent
vectors. Thus all derivatives of $C$ at $(0,y)$ have
large valuation, impossible by the homogeneous
Nullstellensatz for the fixed smooth form in
characteristic zero. The lower bound follows from
the coefficients. Over the union the valuation ring
is a discrete valuation ring, so the lattice
argument applies. Equivalently the conclusion on
dimensions here is used only for $T$ satisfying
this uniform bound.

Consequently $\dim V\le3$ in that situation, and at
most two if the integral class is missing. In the
case under consideration it is missing, proving
the one-direction assertion.

## Adding two directions

Return to the plane, so $m=\dim V\ge4$. If any
normalized direction gives independent derivatives
in the four variables, use the one-direction
assertion again, with that enlarged $W$ and a new
complement. If $p\ge5$ this always works by (2).
At three, failure would mean that whenever
$h(y)\in\Gamma$ only $T$ is leading. Thus
$h(y)=v(T(y))/3$ for all $y$. We may assume there
is no infinite height off zero, so the preceding
dimension bound $m\le3$ contradicts $m\ge4$.

At two we may similarly assume that every nonzero
vector of height in $\Gamma$ has **only $B$ leading**.
Write $a=h(y), b=h(w)$ for independent vectors.
In the expansion of $C(X+s y+t w)$ take the
coefficients of
$$
                         st,\quad s^2t,\quad st^2 .
$$
If any has valuation less than $a+b,2a+b,a+2b$
respectively, two directions suffice immediately.
Indeed choose $u<a,v<b$ in $\Gamma$ with
$$
      u+v\le v_{11},\quad 2u+v\le v_{21},\quad u+2v\le v_{12},
$$
where $v_{ij}$ denotes the valuation of that coefficient.
Require equality at just one face. This is possible
since the intersection cuts off a neighborhood of
$(a,b)$ in the lower rectangle and has interior
far to the lower left. Equivalently move from an
interior point to a strictly violating point inside
the rectangle, avoiding the finitely many pairwise
intersections. On each face a dyadic parameter is
dense and the second coordinate is obtained by
division by at most two. Scale the directions by
elements of valuations $-u,-v$. The only surviving
new term is then $st L(X)$ with $L\ne0$, or one
of the two mixed cubes. Each is vertex free, by
restricting the directional derivative to $W$ and
then checking the two new translations.

### A linear projection at every nondyadic height

It remains to treat the case where all three mixed
inequalities hold. They also hold for dependent
vectors by homogeneity. Then $h$ is ultrametric
by expansion at $y+w$. If $a=h(y)\notin\Gamma$,
the functional
$$
                  f_y(w)=\frac{dT_y(w)}{3T(y)}
$$
satisfies $f_y(y)=1$ and $v(f_y(w))\ge h(w)-a$
by the mixed estimate and $v(3)=0$. Hence
$$
          h(t y+w)=\min(v(t)+a,h(w)),\qquad w\in\ker f_y .
$$
Indeed applying the functional gives the upper
bound $v(t)+a$, and the ultrametric inequality
gives equality when the heights differ.

On this kernel no nonzero $w$ can have height in
$a+\Gamma$. Otherwise scale it to height $a$.
All coefficients of $T(w+t y)$ have valuation
at least $3a$ by the mixed inequalities, with
equality at the ends. After division and reduction
there is a unit root over $\kappa$. Lifting that
scalar raises the valuation of $T$ strictly and
the orders of $A,B$ already exceed their thresholds
at both ends. For $B$ the mixed coefficient has
order at least $2a$, hence strictly greater since
$2a\notin\Gamma$. This contradicts the equality
on the kernel.

Repeat in the remaining subspace for any other
nondyadic class. The group $(\tfrac13\Gamma)/\Gamma$
has just two nonzero elements. Thus we obtain a
subspace of dimension at least $m-2\ge2$ with
all nonzero heights in $\Gamma$. Choose a nonzero
$y$ there normalized to height zero and a coefficient
functional $\lambda$ with $\lambda(B_y)$ a unit.
In this subspace choose an independent $w$ with
$\lambda(B_w)=0$. Indeed on a line of vectors
$w_0+t y$ with $w_0$ independent this is a genuine
quadratic, and $K$ is quadratically closed. Normalize
$w$ to height zero too. The reductions of $B_y,B_w$
are independent by the choice of $\lambda$ and
the leading-term hypothesis. The mixed inequalities
give integrality on the span. The coefficient of
the linear terms in $X$ involving the new variables
is a vector of binary quadratics with independent
values at the two axes. It cannot be invariant by
translation along any nonzero direction over the
algebraic closure, since then every component would
be a multiple of the same linear square. The old
derivatives still exclude any vertex with a nonzero
old component. This proves the theorem.

[The checks](visible_plane.py) test 1,061 exposed
mixed terms with dyadic scalings, 15,625 polar
inequalities and derivative ranks including
the exceptional models in characteristics two
and three.
