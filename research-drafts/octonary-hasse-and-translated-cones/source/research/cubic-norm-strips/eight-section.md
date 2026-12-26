# First rational points on a Zariski-open set of eight-variable cubics

## Theorem

There is a nonempty Zariski open set in the space of
cubic forms in **eight variables**, defined over $\mathbb Q$,
such that over any number field $k$ with $\zeta_3\notin k$,
every form in the open set satisfies the **Hasse principle**
for a nonzero projective point. In fact such a form satisfies
weak approximation at the finite places, and the finite
coordinates can be changed independently of any prescribed
archimedean coordinates already in the closure.

In particular over $\mathbb Q$ this decides all the associated
**translated cones on arbitrary full lattice cosets**.
No rational point is supplied in any of these assertions.
The open condition is geometric. It does not require a
rational line, a prescribed additive decomposition or
a bound on the coefficients. We give concrete sufficient
tests on an individual form.

The two main arithmetic inputs are
[degree-five descent](degree-five.md#theorem) and the
[number-field two-binary theorem](number-field-pair.md#theorem),
the latter using [OpenAI, Finiteness of Tate–Shafarevich
groups of abelian varieties over number fields, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf).
Degree-five descent in turn uses
[Alexeev–Schreieder, Theorem 1.2](https://arxiv.org/abs/2609.15930).
Once a first point is obtained, the finite-place assertion is
[the seven-variable approximation theorem](finite-seven.md#theorem).
The present proof does not require a circle method estimate
in eight variables.

## The polar construction

Let $M$ have dimension eight and write $C(x)=T(x,x,x)$
with $T$ symmetric trilinear. Let $B=\operatorname{Gr}(2,M)$
of dimension twelve. For $U\in B$ set
$$
         f_U=C|_U,\qquad D_U=\{z:T(U,U,z)=0\}.
$$
When the three linear equations are independent $D_U$
has dimension five. For a basis $u_1,u_2$ of $U$ take
the pencil on $D_U$ given by
$$
                         T(u_1,z,z),\quad T(u_2,z,z).
$$
If $f_U$ is not a scalar cube of a linear form or zero
over the algebraic closure, $U\cap D_U=0$ by taking
directional derivatives of $f_U$.

If the pencil determinant is squarefree, the
[sixteen lines lemma](pencil-lines.md#lemma) gives a
finite étale cover by choices of a two-space $V\subset D_U$
totally isotropic for both forms. On $U\oplus V$ the
original equation is exactly
$$
                          f_U(u)+g_V(v)=0,\qquad g_V=C|_V .       \tag{1}
$$
The cover need not have a rational section. It is enough
that a suitable $V$ be defined over a tower of the
degrees in that lemma.

## Sufficient geometric tests

Assume $C$ defines a smooth projective hypersurface.
Use the following tests over the algebraic closure.

1. At the general $U$ the three equations are independent,
   the pencil determinant is squarefree, $f_U$ is separable,
   and $g_V$ is separable for every one of the sixteen
   choices. On this open set the cover $I$ of pairs
   $(U,V)$ is geometrically irreducible.
2. On the function field of that cover
   $\operatorname{disc}(f_U)\operatorname{disc}(g_V)$
   is **not a square**, even after extending constants
   to their algebraic closure. Basis changes do not
   affect this test since the exponent on each determinant
   of a basis change is six.
3. The following closed set $Z\subset B$ has codimension
   at least two. Include all $U$ where $f_U$ is zero
   or a pure cube up to scalar. Also include the image
   of the projective incidence
   $$
        T(U,U,V)=T(U,V,V)=0,\qquad C|_V=0,\qquad V\in B .
   $$
   Here we do not require good pencil reduction.

These are tests by polynomial and function field operations.
For instance in test 2 one may form the finite étale double
cover by adjoining the square root on a basis chart and
test geometric irreducibility there. We prove first that
these conditions suffice and then that they hold on
a nonempty open set.

## Specializing the two-space

Suppose $C$ has a local point everywhere. We choose
a $k$-rational $U$ in the open set of test 1 with
the following properties.

* At a finite set $S$ of finite places the binary
  cubic $f_U$ has a local simple root.
* Outside $S$ the reduction of $U$ avoids $Z$,
  using the defining incidence in test 3 in reduction.
* The sixteen choices form a single Galois orbit over
  $k(\zeta_3)$. For one, equivalently each, such choice
  the product of the discriminants is nonsquare over
  $k(\zeta_3,V)$.

Choose a standard affine chart $\mathbb A^{12}$ of $B$.
Take $S$ to contain small places through residue size
eleven, primes of denominators of $C,T$, and all
exceptions to the codimension bound on the reductions
of the closed incidence image and the pure-cube locus.
Projection of the incidence is proper. Equivalently
spread out its closed image and the inclusion of the
incidence into its inverse image after excluding finitely
many primes. Include enough small primes so that $Z$
misses a residue vector in the chart at every remaining
prime, by the elementary polynomial bound from one
nonzero defining equation. The choices at $S$ are open
and nonempty. Through a smooth local point take a line
transverse there, then perturb into the chart. A simple
local root persists.

Here are details of combining the infinitely many
avoidances with irreducibility. Over the good parameter
set in the chart take the degree-32 finite étale cover
given by the sixteen lines and the extra square root.
By tests 1 and 2 it is geometrically irreducible.
A general affine line in the parameter chart avoids
$Z$ geometrically and has geometrically irreducible
pullback on the good locus.

For the second assertion, one can use Bertini or argue
as follows. For a geometrically integral finite étale
cover of a dense open in $\mathbb A^m$, $m\ge2$, take
the incidence of a point upstairs and an affine line
through its image. In the fiber square over the space
of lines the locus with distinct images is given by
two points upstairs, since their images determine the
line. It is irreducible of dimension $2m$. Equal images
give dimension at most $m+(m-1)$. If the geometric
generic line had reducible pullback, the pairs on the
same component and on different components would give
distinct top-dimensional parts over the generic field
of lines. Indeed the fibers are smooth and the distinction
is Galois invariant. This contradicts the count. Spreading
geometric integrality over an open set gives the assertion.

Choose a general line $a+t b$ with coordinates integral
outside $S$, with $a$ fitting the local requests at $S$.
First choose $a$ in the open projection of the good
line parameters, then take $b$ general with additional
congruences. At the finitely many new primes where
$a$ reduces into $Z$, choose $b$ with $a+b$ outside
$Z$ in reduction. Such choices are Zariski dense by
ordinary approximation and CRT on a lattice. The
geometric avoidance on the affine line gives avoidance
modulo every further prime outside a finite list by
clearing a Nullstellensatz identity on the line.
At every exceptional prime outside $S$ one of
$t=0,1$ works by construction. Use CRT on $t$,
taking it sufficiently close to zero at $S$.

Finally take $t=t_0+M h$ in this progression with
$h\in\mathbb Z$ and $0\ne M\in\mathcal O_k$.
Apply integral Hilbert irreducibility in $h$ to the
full normal closure over $\mathbb Q(h)$ of the
function field of the line cover including
$k(\zeta_3)$. The substitution is invertible over $k$.
Use the [integral specialization form](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/productsection.tex#L137-L145)
as in [the field argument](moving-quintic.md#specialization-and-approximation),
avoiding finitely many poles and bad fibers. Retaining
the full Galois group retains the action over the
specified constants, so the 32 points remain transitive
over $k(\zeta_3)$. This proves all three requirements.

## A first point

Choose a line $V$ defined over a tower as in
[the pencil lemma](pencil-lines.md#degrees-of-the-field-steps)
and write $L=k(V)$ for its actual field of definition.
This distinction is useful. The tower may be larger.
Transitivity over $k(\zeta_3)$ implies
$$
             [L:k]=16,\qquad \zeta_3\notin L .
$$
The nonsquare product condition says exactly that the
two Hessian characters of (1) differ modulo the
cyclotomic character over $L$. Indeed the Hessian
character of a separable binary cubic is given by
$-3$ times its discriminant, and the square classes
becoming trivial in $L(\zeta_3)$ are $1,-3$.
The sign on the second form in (1) is immaterial.

At the places above $S$ equation (1) already has a
point by the root on the first side. Elsewhere choose
local bases of the saturated lattices of the two spaces.
The polar equations survive reduction. By the avoidance
of $Z$ the first form is neither zero nor a pure cube,
and the second form is nonzero. If the first has a
repeated root in reduction it has a simple rational
root there as well and we lift it. Otherwise every
unit is represented by the first form locally. Indeed
homogenizing a unit level gives a smooth plane cubic
in the residue field, with more than three points
by Hasse and hence a point off infinity, which lifts.
The second form represents at least one unit by its
degree. This proves local solubility over $L$ everywhere,
including the automatic archimedean conditions.
In particular the argument does **not** require squarefree
reduction of the pencil at these primes.

The [two-binary theorem](number-field-pair.md#theorem)
now gives a point over $L$. It is a point of $C=0$
over the larger tower, so descend it to $k$. This
proves the Hasse assertion and permits
[finite-place approximation](finite-seven.md#theorem).
Over $\mathbb Q$ the [translated-cone test](finite-seven.md#integer-equations)
is now unconditional on a seed in this range.
If some local projective point set is empty, only
the vertex can work. The vertex must always be
tested separately. Local projective solubility itself
is decidable by smoothness and good reduction outside
a finite set.

## Why the tests hold generically

Here we work geometrically in characteristic zero.
The coefficient space has dimension 120. For fixed
$U$ separate the coefficients according to their
degree in complementary variables. A general binary
part has independent derivatives. The part linear
in the complementary variables makes the three
equations defining $D_U$ independent. Then
$U\oplus D_U$ has dimension seven. On $D_U$ both
quadrics are arbitrary independently, using the terms
of degree two in the complementary variables, since
$D_U$ injects into $M/U$. Thus their determinant
is squarefree generically. Finally the cubic in
complementary variables is arbitrary, so it gives
a separable restriction to each of the sixteen lines
simultaneously. This proves the open part of test 1.

### Geometric irreducibility of the cover

For ordered disjoint two-spaces $(U,V)$ the mixed
coefficients cut out twelve independent linear conditions
on $C$. In the dual of coefficient space their span is
$$
        R_{U,V}=(\operatorname{Sym}^2 U)V+
                           U(\operatorname{Sym}^2 V)
                           \subset\operatorname{Sym}^3(U+V).
$$
Consider the incidence of **two** ordered pairs with
one cubic. Write $A=U+V$, $A'=U'+V'$ and
$r=\dim(A\cap A')$. For $r=0$ the 24 conditions are
independent, giving an irreducible vector bundle of
dimension $48+120-24=144$ over the open set of such
configurations. For $r>0$ the loss of parameters
on the pairs is $r^2$ by the Grassmannian dimension
formula. The gain in the coefficient fiber is at most
$$
       \dim\left(R_{U,V}\cap\operatorname{Sym}^3(A\cap A')\right).
$$
This follows by taking bases adapted to the intersection.
The projection of $A\cap A'$ to one of $U,V$ has rank
at least $\lceil r/2\rceil$, and the corresponding pure
cubic projection kills $R_{U,V}$. Thus for $r=1,2,3$
the gain is at most
$$
        \binom{r+2}3-\binom{\lceil r/2\rceil+2}3
                       =0,3,6
$$
respectively. For $r=4$ the bound twelve suffices.
In every case this is strictly smaller than $r^2$.

Consequently on the good open in test 1 the fiber square
of the universal incidence over coefficient space has
only one component of dimension 144. Such a component
is required since the general fiber of the incidence
itself is finite étale over an open of the Grassmannian
and has dimension twelve. If this fiber were geometrically
reducible, pairs in the same and in different geometric
components would again give distinct parts of dimension
144, since the fiber is smooth. This proves geometric
irreducibility for the geometric generic coefficient
and hence on a nonempty open of coefficient space.

### A simple discriminant zero

For fixed $U$ one can instead give $f_U$ a double
and a simple root. It still has independent derivatives.
All the remaining open choices in the first paragraph
are possible. The discriminant divisor of $f_U$ is
smooth there. It also cuts the $U$-space transversely
for a general such choice. In fact at the double root
$p\in U$ its first variation is a nonzero multiple
of the variation of $C(p)$. The other coefficients
of the discriminant differential vanish in coordinates
with the double root $(1,0)$, as follows from the
binary discriminant formula. Independence of the
three linear equations implies $dC_p\ne0$, and $dC_p$
already vanishes on $U$. Moving $U$ therefore varies
$C(p)$ to first order.

The incidence of such a discriminant zero thus projects
dominantly to coefficient space, by the surjective
differential of the projection there. For a general
$C$ the cover by the sixteen lines extends étale
across this point of the parameter space, by the
simple determinant. All the second discriminants are
units there. Consequently the product has order one
on a divisor upstairs. The open cover in test 1 is
dense in this extension near the divisor, so this
proves test 2.

### The avoidance codimension

For fixed $U$ the pure cubes including zero have
codimension two in the space of binary cubics.
For disjoint $(U,V)$ the vanishing of $C|_V$
adds four independent conditions to the twelve
mixed conditions. Thus the general coefficient has
such pairs in dimension at most $24-16=8$.
For nondisjoint pairs a nonzero vector of $U\cap V$
kills a directional derivative of $f_U$, already
in the pure-cube case. Hence $Z$ has dimension
at most ten generically. This proves test 3.

All the generic conclusions hold on a common
nonempty open. One can shrink the base in the
preceding finite-type families using constructibility
of geometric irreducibility and fiber dimensions,
and the same reasoning over $\mathbb Q$ gives an
open defined over $\mathbb Q$. Smoothness is itself
nonempty open. This completes the proof.

## Checks and limits

Run `python3 -B pencil_lines.py`,
`python3 -B eight_section.py` and
`python3 -B degree_five.py`. For a simple branch test
use variables $X,Y,h,Z_0,\ldots,Z_4$ and
$$
 C=X^2Y+101Y^3+hY^2+XQ_0(Z)+YQ_1(Z)+\sum c_i Z_i^3
$$
with the pencil of the lines script and
$c=(17,78,41,45,25)$. All sixteen second discriminants
are units modulo 101 when the first has valuation one.
This tests the branch calculation. It is not a
substitute for the geometric generic argument.

The theorem leaves special eight-variable forms
outside the tests and does not by itself decide
arbitrary **affine** equations in eight variables.
A rational point at infinity need not lie in any of
the required integral tangent configurations.
