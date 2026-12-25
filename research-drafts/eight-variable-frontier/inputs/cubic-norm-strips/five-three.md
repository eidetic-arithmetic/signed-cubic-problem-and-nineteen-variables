# Five plus three for arbitrary levels

## Theorem

Let $y$ be five variables, $x$ three variables and
$$
                       F=G(y)+H(x)
$$
a rational cubic polynomial. Suppose that $G_3$ defines
a smooth projective cubic and $H$ has three active
variables. **There is no other hypothesis on $H$.**
All lower terms within either block are arbitrary.

On any full lattice coset **integer solubility is
decidable**. Smooth integral points at all finite places
give Zariski dense integer points, with simultaneous
approximation at finitely many smooth points. If $H_3$
is nonzero and squarefree over the algebraic closure, on a
suitable full subcoset, for nonnegative smooth product
weights in suitable real boxes, positive at a leading
zero, the count is
$$
 \sum_{F(Y)=0,\;Y\in\mathbb Z^8} w(Y/P)
         = P^5\mathfrak S\mathfrak J+O(P^{5-\eta}),
                       \qquad \mathfrak S\mathfrak J>0           \tag{1}
$$
in subcoset coordinates. Here $\eta>0$.

In particular the three-variable block can have a
singular leading curve, a product of three independent
linear forms, or a squarefree binary leading form with
the last variable present only in the lower terms.
There is no requirement that the five-variable cubic
split further or have a rational zero. This differs
from the [two ternary blocks](bridged.md#theorem)
with a unit of extra cancellation from separate
variables. Here the extra cancellation comes entirely
from a [minor arc estimate for a general quinary sum](quinary-means.md#the-estimate).

### Choosing patches for a squarefree top

As in the [coset and singular point reductions](bridged.md#geometry-and-the-local-decision),
use scalar progressions in all eight variables and
clear denominators. The leading critical codimension
is at least seven, since the second leading form has
no repeated factor. Hence the leading and full
polynomials are geometrically irreducible. In the
smooth local case pass to a sufficiently small
subcoset at the exceptional primes of the quinary
estimate, preserving all approximation requirements.
We can choose a point with $\det\operatorname{Hess}G\ne0$
in each smooth neighborhood. Its top determinant
does not vanish identically by finiteness and
separability of the leading gradient, and the
projection of $F=0$ to $y$ is dominant. Take the
subcoset so the valuation of the determinant is
constant on the whole new local lattice at that
prime. This explains why there is no input condition
on the Hessian at the finitely many exceptional primes.

Take real boxes near $G_3(y)+H_3(x)=0$ with
$G_3(y)H_3(x)\ne0$ and the quinary Hessian invertible.
These exist by choosing the directions separately and
matching values by real scaling. Euler gives nonzero
gradient. Shrink to meet the further finite plane
avoidance below. The major arcs with $\delta=1/40$
give the right side of (1) by the [major arc calculation](bridged.md#major-arcs).
Its series estimates need only critical codimension
at least five and positivity comes from Hensel lifting
near the smooth local points. The real integral uses
the gradient condition alone.

## The ternary norm in the circle integral

Write
$$
      R(\alpha)=\sum_{x\in\mathbb Z^3} w_1(x/P)e(\alpha H(x)).
$$
We need
$$
                    \int_0^1 |R(\alpha)|^2\,d\alpha
                                    \ll_\epsilon P^{3+\epsilon}.   \tag{2}
$$
The [uniform counting theorem](four-count.md#theorem)
applies to $H(x)-H(x')$ because the leading critical
codimension is at least four. This is where we use
[OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf)
through [the uniform family argument](affine-count.md#the-uniform-counting-input).
There are only finitely many exceptional rational
affine four-planes for the fixed collision polynomial.

No such plane projects onto both whole triples.
In fact, if the first projection were onto, the
four-dimensional direction space would contain a
nonzero $(v,0)$ by the dimension of the other target.
Differentiating the full affine identity in this
direction gives $\partial_v H=0$ on the entire
first triple, contrary to activity. The second
projection is treated in the same way. Choose the
real box for $x$ to avoid the finitely many proper
linear projection directions. For large $P$ the
rescaled affine planes are then disjoint from the
support. This proves (2) by orthogonality. In
particular a linear factor of $H_3$ poses no
problem, even when there is an exceptional plane
elsewhere.

By Cauchy–Schwarz on the minor arcs, (2) and the
[quinary estimate](quinary-means.md#the-estimate) give
$$
       \left|\int_{\mathfrak m} T(\alpha)R(\alpha)\,d\alpha\right|
                        \ll_\epsilon P^{5-\eta_0/2+\epsilon},
$$
where $\eta_0$ is the exponent there. This proves (1).
Shrinking local boxes off any prescribed proper
closed subset gives density. Finally the
[singular prime lemma](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L35-L88)
gives a decision for all inputs in the theorem.

## Repeated factors and degree drop

If $H_3$ is zero or has a repeated geometric factor,
its restriction to a rational plane is identically
zero. Indeed the repeated linear factor is unique
up to scalar. Choose rational coordinates $x=(s,d,e)$
with this plane at $s=0$. Now $H$ is quadratic or
lower in $d,e$, with coefficients depending on $s$.
If this binary quadratic is generically nonsingular,
apply the [binary block theorem](binary-fibers.md#theorem)
with parameter $s$ and cubic block $G$.

Otherwise use the common kernel direction of that theorem
as $d$. Its coefficient is a nonzero polynomial $A(s)$
by activity and the absence of a $de$ term. Thus
$$
                 F=G(y)+A(s)d+B(s,e).
$$
At all sufficiently large primes **every level of $G$**
has a smooth affine residue point. Indeed the projective
leading form is smooth, so all these hypersurfaces are
geometrically integral with at most finitely many
singularities, uniformly by the finite gradient. Apply
the uniform [residue argument](binary-fibers.md#parallel-specializations).
Take smooth local points at the remaining primes and
any prescribed places. Perturb so $A(s)\ne0$, possible
by geometric irreducibility of $F$ and density of smooth
neighborhoods. Fix $s,e$ by approximation, integral
elsewhere. At every new prime of $A(s)$ solve
$G(y)=-B(s,e)$ to the needed precision by the residue
argument and Hensel. Take $y$ by CRT and solve for $d$
by division. This proves approximation, and the
singular-prime argument again gives decision.

The same reduction proves **decision** for a repeated
or absent $H_3$ with arbitrary additional mixed terms
of degree at most two between the blocks, provided the
full equation still has eight active variables. Apply
both alternatives of the binary block theorem. With
mixed terms we make no general approximation claim
in the degenerate alternative.
