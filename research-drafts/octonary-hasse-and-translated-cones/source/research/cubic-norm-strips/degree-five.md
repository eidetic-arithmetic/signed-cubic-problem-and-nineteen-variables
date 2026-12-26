# Degree-five descent on a cubic hypersurface

## Theorem

Let $k$ be any field of characteristic zero. Let $X$
be a cubic hypersurface in projective space over $k$,
of **arbitrary dimension**, possibly singular.
If $X$ has a point over a field extension of degree
five, it has a point over $k$.

It follows that a tower with successive degrees
$2,4,5$ in any order suffices. A point of degree at
most four already lies in a rational projective space
of dimension at most three, by expanding its coordinates
in a field basis. For degrees prime to three in that
range use [Alexeev–Schreieder, *Two proofs of the
Cassels–Swinnerton-Dyer conjecture for cubic surfaces*,
Theorem 1.2](https://arxiv.org/abs/2609.15930).
When the span is smaller one can extend it to a
three-space if available, or use the elementary
low-dimensional argument below. The substance here
is the case of **five independent conjugates in
projective four-space**. The theorem does not assume
a zero-cycle conjecture for cubic threefolds.

### Idea

In the four-point construction of Alexeev–Schreieder
§4 a skew matrix specifies four tangent directions
and gives a dependence on quadratic evaluations.
For five points the same dependence has another use.
It makes the five tangent jets a divisor **linearly
equivalent to twice a hyperplane on an elliptic normal
quintic**. Therefore a cubic through those jets cuts
out five more points forming one hyperplane section.
This puts the remaining cycle on a cubic surface.

The key assertion is that a general skew matrix actually
gives such a curve, uniquely. We prove this by recovering
the quadrics of the curve from the tangent directions,
then counting parameters. No rational choice of a
two-torsion point on a prescribed elliptic curve is needed.

## Five skew tangents

Work over an algebraically closed field of characteristic
zero. Let $P_1,\ldots,P_5$ be the coordinate vertices of
$\mathbb P^4$. Let $U=(u_{ij})$ be an alternating matrix of
size five up to overall scale, with all off-diagonal
entries nonzero. Write $u_i$ for its $i$-th row.
Specify at $P_i$ the length-two scheme
$$
                       e_i+\epsilon u_i,\qquad \epsilon^2=0.
$$
Write $Z$ for their union.

**Lemma.** For general $[U]\in\mathbb P^9$ there is a unique
smooth elliptic normal quintic $E\subset\mathbb P^4$
containing $Z$ for which
$$
                   2H\sim2D,\qquad D=P_1+\cdots+P_5,             \tag{1}
$$
where $H$ is the hyperplane class on $E$.
The construction commutes with permutations of the coordinates.

First produce curves carrying such a matrix. Take an
elliptic curve with five ordered distinct points, write
$D$ for their sum, and take **nonzero** two-torsion
$T$ in its degree-zero Picard group. Use the complete
linear system of the degree-five bundle
$\mathcal L=\mathcal O(D)\otimes T$.
It embeds the curve. The five evaluations at the points
are independent because $H^0(T)=0$. Send the points to
the coordinate vertices, with the freedom of a diagonal
projectivity. The section $X_j$ then vanishes at all
$P_i$ for $i\ne j$ and once more at $P_j+T$ in the
group law. For general choices these are simple zeros.
Thus every off-diagonal tangent coordinate is nonzero.

The length-two tangent directions admit **skew**
representatives. Choose a section $s$ of $\mathcal L^2$
of divisor $2D$ and a nonzero regular differential
$\omega$. For any quadric $Q$ through the vertices, apply
the residue theorem to $(Q|_E/s)\omega$. In the chart
$X_i=1$ choose a local tangent vector $v_i$ from a
uniformizer. The residue at $P_i$ is
$\lambda_i\,dQ_{e_i}(v_i)$ for a nonzero scalar independent
of $Q$. There are no other poles. Taking $Q=X_iX_j$
shows that $u_{ij}=\lambda_i(v_i)_j$ is skew. Its projective
class is unique since all entries under consideration are
nonzero. This is the row-dependence calculation of
[Alexeev–Schreieder, Lemma 4.5](https://arxiv.org/abs/2609.15930)
with five rows.

## Recovering the five quadrics

For an arbitrary such skew matrix put $b_{ij}=1/u_{ij}$
for $i\ne j$. The quadrics through $Z$ form a six-dimensional
space $W$, spanned by the ten triangle quadrics
$$
             Q_{ijk}=b_{ij}X_iX_j+b_{jk}X_jX_k+b_{ki}X_kX_i .
                                                                    \tag{2}
$$
Indeed the square coefficients are zero. Multiplying
the other coefficients by $u_{ij}$ identifies the
five derivative conditions with the zero row sums
of a skew matrix. The four independent row conditions
leave dimension six, and the six triangles through
one vertex are an independent list.

Suppose $E$ realizes the tangent data as above.
The restriction of $W$ to $E$ is a subspace of
$H^0(E,\mathcal L^2(-2D))$, of dimension one by (1).
**Every triangle has nonzero restriction.** If $m,l$
are the omitted indices, the three sections $X_i,X_j,X_k$
give a basis of
$H^0(E,\mathcal L(-P_m-P_l))$ by independence and
Riemann–Roch. This complete degree-three system embeds
$E$ as a plane cubic, which cannot lie on the nonzero
conic (2).

Write $Q|_E=\sigma(Q)s$ for $Q\in W$. The functional
$\sigma$ is determined up to scale by $U$. Indeed
at any omitted $m$, the triangle is singular at $P_m$,
and its coefficient of order two on $E$ is
$Q_{ijk}(u_m)$ in the parameter with tangent $u_m$.
Thus on all four triangles omitting $m$ one has
$$
                     \sigma(Q_{ijk})=c_m Q_{ijk}(u_m)           \tag{3}
$$
with a single nonzero $c_m$. All readings are nonzero
since $s$ has order exactly two. Any two omitted
indices share a triangle, so these equations fix
every ratio $c_m/c_l$. The triangles span $W$.
It follows that the five-dimensional space
$W_0=\ker\sigma$ of quadrics containing $E$ is determined.

These quadrics recover $E$ uniquely. Restrict them to
a general hyperplane. No nonzero member is divisible by
its equation, since $E$ is irreducible and nondegenerate.
The five section points are in general linear position
inside this hyperplane. Any four impose independent
conditions on hyperplanes of $\mathbb P^4$ by Riemann–Roch
in degree one. Thus in the three-space they form a
projective frame. Its quadrics have dimension five and
cut out exactly the frame. For example take the four
vertices and $(1,1,1,1)$. The equations say that all
six pair products are equal, proving the assertion on
the support. Consequently two different curves giving
$W_0$ are impossible, by taking a general hyperplane
avoiding their finite intersection.

## Dominance

The family just used has dimension
$$
                           1+4+4=9 .
$$
For precision use a Legendre parameter, $P_1$ as origin,
one of the nonzero two-torsion sections, four moving
points on the curve and a projective diagonal scaling
of the five coordinates. This gives an algebraic
family on an open set. The coordinate sections can
be chosen rationally on a chart by the isomorphism
of the evaluation spaces. Extracting the skew matrix
also uses just the tangent lines and linear algebra.

Its map to $\mathbb P^9$ has finite fibers on this
open set. Indeed the embedded marked curve is recovered
above. It recovers the two-torsion class as $H-D$.
There are only finitely many Legendre presentations with
the specified origin up to isomorphism and finitely many
origin-preserving automorphisms. For each such identification
the coordinate scaling is determined projectively since
the curve spans the space and an automorphism of the
ambient space fixing it pointwise is trivial.
Thus the map is dominant, and its image contains a
nonempty open set. This proves the lemma. One can
intersect the open set with its finitely many permuted
copies. Uniqueness also proves equivariance.

## Imposing an arbitrary cubic

Return to $k$. Suppose a point of degree five has
five independent conjugates. Their span is defined
over $k$. Work inside this $\mathbb P^4$, using the
actual conjugate vectors as basis over a splitting field
so that the Galois action permutes them. The cubic
$F$ vanishes at the vertices. The tangent conditions
are the five **linear** equations
$$
                \sum_{j\ne i} A_{ij}u_{ij}=0,\qquad
                         A_{ij}=dF_{e_i}(e_j).                 \tag{4}
$$
For a general cubic through the five vertices the
solution space meets the open set of the lemma.

Here is the genericity argument. Over the algebraic
closure the twenty ordered entries $A_{ij}$ are free
coefficients of $X_i^2X_j$, and the ten squarefree
coefficients are free as well. The incidence of (4)
over the off-diagonal nonzero locus of $[U]$ is an
irreducible vector bundle, since each row cuts out
one independent equation on the coefficients.
It dominates the cubic space. In fact the five equations
in the ten skew variables have rank five generically
**even after deleting any one column**. For a fixed
deletion the remaining complete graph minus an edge
has a five-cycle. Specialize one ordered coefficient
to one in each row along the directed cycle and the
others to zero. This gives a signed permutation minor.
The finitely many resulting open conditions hold
simultaneously generically. Hence the kernel is contained
in no coordinate hyperplane. This proves dominance.
Restricting this irreducible incidence to the open set
of the lemma therefore still dominates the cubic space.

For the generic cubic over the function field of the
$k$-space of cubics through the orbit, the projective
kernel in (4) is a projective space **over that field**.
Indeed this is the linear map on the alternating tensors
of the permutation space with values in the row space,
both with their Galois descent data. Its rational points
are dense, so choose $[U]$ in the good open set. The
unique geometric curve $E$ is Galois invariant and
descends. The divisors $H,D$ are defined over the same
field and (1) holds there. For example the geometrically
trivial bundle $\mathcal O(2H-2D)$ has a nonzero section
over the field by base change, hence is trivial.

By (4) the cubic cuts at least $2D$ on $E$. If it
contains $E$, take any hyperplane section of $E$.
Otherwise its residual divisor has class
$$
                              3H-2D\sim H
$$
and hence is a hyperplane section over the field, since
the embedding is complete. In both cases there is an
effective cycle of degree **five in a rational hyperplane**
on the cubic. This hyperplane is a three-space. If the
whole three-space lies on the cubic we are done. Otherwise
one of the closed points of the cycle has degree prime
to three, so [Alexeev–Schreieder, Theorem 1.2](https://arxiv.org/abs/2609.15930)
gives a rational point.

Finally write the generic cubic as $F+\sum t_i F_i$
using a $k$-basis of the forms through the orbit and
independent variables. Specialize the $t_i$ successively
to zero. At each step scale homogeneous coordinates by
a power of the uniformizer to make them integral with
one unit, then reduce. This gives a point on the original
cubic, without any general-position hypothesis on its
polar rows.

## Smaller spans and towers

If the orbit spans at most a three-space and the ambient
space has dimension at least three, enlarge the span
if needed and use the same surface theorem. In a plane
a smooth cubic with a degree-five point has a rational
divisor of degree one by subtracting from two line
sections. Apply Riemann–Roch. A geometrically integral
singular plane cubic has a unique singular point,
hence a rational one. A reducible plane cubic has a
rational line or consists of three conjugate lines.
In the latter case a degree-five field cannot split
off one of the lines, so a point over it must lie
on all three, giving a rational point. The binary case
is immediate by degrees. For a point of degree four
the plane argument uses the divisor of that point minus
a line section. This proves the tower assertion.

## Explicit recovery and finite checks

Let $B=(b_{ij})$ with zero diagonal and let
$p_m=(-1)^{m-1}\operatorname{Pf}(B_{\widehat m})$.
For a triangle with ordered complement $m,l$ a convenient
normalization is
$$
             \sigma(Q_{ijk})=
                    \operatorname{sgn}(m,i,j,k,l)p_m p_l b_{ml}.
$$
Indeed (2) at $u_m$ is the four-row Pfaffian in the
order $m,i,j,k$ times $u_{mi}u_{mj}u_{mk}$.
Thus (3) holds with $c_m=p_m\prod_{j\ne m} b_{mj}$.
This formula is only needed on the dense open where
these Pfaffians are nonzero.

Run `python3 -B degree_five.py`. The script checks the
tangent kernel, all triangle comparisons and the
five-quadric Hilbert functions in six finite fields.
For each sample cubic it recovers the residual linear
equation and checks the degree-five section in degrees
two through four. These are checks on the formulas.
The proof of dominance and specialization is in
characteristic zero.
