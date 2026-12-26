# The whole surface in a limit of four-point constructions

## Local theorem

Let $k$ be a completion of a number field. Let
$S:F=0$ be a smooth cubic surface over $k$ and
$T\subset S$ a twisted cubic over $k$. Let $\Omega$
be an open subset of $S(k)$ meeting $T(k)$.
Using **four independent points in $\Omega$** and
one free skew parameter in the four-point construction
of Alexeev and Schreieder, the closure of the outputs
contains **all of $S(k)$**.

In particular the construction is local in its
four inputs. They can be required to approach four
fixed general points of $T$ in the open set, even
if that set is arbitrarily small. The mechanism
is a rank drop, and a surjectivity statement at
the rank drop. See [applications to rational
approximation](twisted-moves.md#replacement-theorem).

## The net

We use the formulas of
[Alexeev–Schreieder, Two proofs of the Cassels–Swinnerton-Dyer conjecture for cubic surfaces, §4, Lemmas 4.2, 4.5 and 4.6](https://arxiv.org/abs/2609.15930).
Write $G$ for the matrix with the four chosen
vectors as columns $P_i$, indexed from zero.
Choose a skew matrix $U$ satisfying
$$
           \sum_{j\ne i} dF_{P_i}(P_j)u_{ij}=0
                          \qquad(0\le i\le3).                 \tag{1}
$$
Require all six upper entries nonzero, and define
the net by the three quadrics
$$
        Q_{ij}(U)=\frac{x_0x_i}{u_{0i}}
                 +\frac{x_ix_j}{u_{ij}}+\frac{x_jx_0}{u_{j0}},
                         \qquad 1\le i<j\le3.
$$
Let $(a,b,c,d,e,f)$ denote the six entries in
lexicographic order and put
$\Delta=abef-acdf+bcde$.
For $\Delta\ne0$ the net cuts out the four
tangent double points in the coordinates given
by $G$, a complete intersection. Thus there is
a unique solution in linear forms $H_j$ of
$$
               F(Gx)=\sum_{j=1}^3 H_j(x) Q_j(U)(x).            \tag{2}
$$
Here $Q_j$ denotes the ordered list of three
quadrics. If the $H_j$ have rank three their
common zero, mapped by $G$, gives the output
on $S$. Conversely for any invertible $G$ and
$U$ with nonzero entries above the diagonal,
(2) implies $P_i\in S$ and (1) just by evaluating
and differentiating at the vertices. This converse
also holds for $\Delta=0$.

## Four initial points

Parametrize $T$ by $p(t)=(1,t,t^2,t^3)$ in
suitable coordinates. A twisted cubic with a
rational point is parametrized this way since
its hyperplane series is the complete degree-three
series on a projective line. Choose general
distinct $P_i=p(t_i)$ in $\Omega$. With
$V_i=\prod_{h\ne i}(t_i-t_h)$ put
$$
                       u_{ij}=\frac{1}{(t_i-t_j)V_iV_j}.
$$
By differentiating Lagrange interpolation the
coefficients of $P_j$ in $p'(t_i)$ for $j\ne i$
are $V_i^2 u_{ij}$. Thus (1) holds. The quadrics
contain $G^{-1}T$, since they vanish to order two
at four points of a degree-three curve. They span
its quadratic ideal in degree two by independence
and dimension. In particular $\Delta=0$.

The four equations (1) have rank four for these
general points. To see this consider the residual
point map $r$ on $T$ cut out by the tangent plane
of $S$ at $p(t)$ after subtracting $2p(t)$.
In bihomogeneous coordinates on the two parameter
lines the polar $dF_{p(t)}(p(s))$ has bidegree
$(6,3)$. Divide out the square of the diagonal.
The remaining $(4,1)$ form is never identically
zero as a function of $s$ at any $t$, by smoothness
and the span of $T$. Hence $r$ is a morphism of
degree four. Write $A_{ij}=dF_{P_i}(P_j)$.
All off-diagonal entries are generically nonzero
and
$$
                   A_{01}A_{12}A_{20}\ne A_{02}A_{21}A_{10}
$$
generically. Specialize $t_1=r(t_0)$ with
$r^2(t_0)\ne t_0$ and take $t_2$ general.
These tests exclude a row relation in (1).
They are available in every such open by density
of an infinite subset of a curve. In particular
the skew solutions form a two-dimensional vector
space varying regularly near our configuration.

## The two free linear syzygies

With these $G,U$ fixed, (2) is solvable and
its solutions form an affine plane. In standard
coordinates $(w,x,y,z)$ on the twisted cubic its
ideal quadrics are
$$
           wy-x^2,\qquad wz-xy,\qquad xz-y^2.
$$
Their linear syzygies have basis
$(y,-x,w),(z,-y,x)$. Indeed their cross product
gives the three quadrics up to common sign.
For a dimension check the twelve linear multiples
span all ten cubic relations. One can reduce the
monomials of a given sum of indices, numbering
the variables from zero, to the single product
with indices as equal as possible by the three
quadratic relations. The ten remaining monomials
restrict independently. These statements carry
over by changes of variables and basis of the net.

For any $P\in S(k)\setminus T(k)$ put $Z=G^{-1}P$.
At $Z$ the syzygies span the perpendicular space
to $(Q_j(Z))$, by the cross product. The values
of any solution of (2) are in this space by
$F(P)=0$. There is consequently a **unique** choice
from that affine plane with $H_j(Z)=0$ for all
three $j$. If $P$ is outside the finitely many
geometric lines on $S$, these linear forms have
rank three. Otherwise their common zeros contain
a line through $Z$, sent into $S$ by (2).
The line finiteness also follows from the normal
bundle of a line on a smooth cubic surface having
degree $-1$ by adjunction.

## Moving off the exceptional net

Fix this choice of $H$. Regard (2) as twenty
coefficient equations. At our solution their
differential **in $G,H$ alone** has rank twenty.
We prove this assertion, since the limiting
values need not follow from the dimension of the
syzygy space alone.

Varying $H$ gives all ten cubic relations of
$G^{-1}T$. Modulo these, varying $G$ must supply
all degree-nine sections on the parametrizing
line. In the original ambient coordinates this
is exactly the map
$$
                 M\longmapsto dF_{p(t)}(M p(t)),
                 \qquad M\in\operatorname{Mat}_{4\times4}(k).
$$
To verify surjectivity use the restricted Euler
sequence. The sixteen entries supply all sections
of the tangent bundle of $\mathbb P^3$ restricted
to $T$, since the four coordinates form a basis
of degree-three sections and $H^1(\mathcal O)=0$
on the line. These sections surject onto sections
of the normal bundle of $T$ in $\mathbb P^3$,
since $H^1(\mathcal O(2))=0$ for the tangent bundle
of the line. Finally the normal sequence for
$T\subset S\subset\mathbb P^3$ is
$$
 0\longrightarrow \mathcal O(1)\longrightarrow
 N_{T/\mathbb P^3}\xrightarrow{dF}\mathcal O(9)
 \longrightarrow0
$$
on that line. Indeed $T^2=1$ on the surface by
adjunction. The kernel again has vanishing first
cohomology, proving the assertion.

By the local implicit function theorem we can
therefore vary $U$ arbitrarily near the given
skew matrix and solve (2) with $G,H$ approaching
the chosen values. Choose $\Delta\ne0$ tending
to zero. All columns remain in $\Omega$ projectively
and condition (1) holds automatically. Its rank
four persists, as does rank three of $H$. Thus
these are actual ordinary outputs of the rational
formula, tending to $P$. The omitted curves have
empty interior in the smooth local surface, so
taking the closure proves the theorem.

[The exact calculation](twisted_net.py) tests
two smooth rational surfaces, the skew equations,
both ranks ten and twenty, and the reconstruction
of a prescribed point by the two syzygies.
