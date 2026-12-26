# Five plus three with a singular quinary block

**Continuation.** [Every split of five and three](split.md#theorem) removes the remaining restrictions in the decision below. The proof there uses the estimates of this note.

## The decision

Let a rational cubic in eight active variables split as
$$
                  F=G(x)+H(y),\qquad \dim x=5,\quad \dim y=3 .
$$
Put $C=G_3$ and $D=H_3$. Write $k(C)$ for the largest vector
dimension of a rational zero space. Integral solubility on any
full rational lattice coset is decidable if **any** of the following
holds.

* $k(C)\le1$.
* $C$ has no nonzero rational singular point.
* $D$ has a nonzero rational zero.

In particular the decision covers every such split polynomial
whose top has no nonzero point at some finite place. The lower
coefficients in both blocks are unrestricted. The new step is a
[minor arc second moment](#minor-arc-bound) allowing singularities
in the quinary top. Compare [the smooth case](../../../../research/cubic-norm-strips/five-three.md#theorem).
The two equal copies in a second moment force a rational zero
five-space even when $C$ is anisotropic.

Here is the analytic assertion used in the decision. Suppose that

1. the top of $F$ has zero radical,
2. $k(C)\le2$, and if $k(C)=2$ the form $C$ has no rational
   projective singularity,
3. $G_2(e)\ne0$ at every rational projective singularity of $C$.

Then smooth integral points locally at every finite prime suffice
for Zariski dense integral points and simultaneous approximation
at such smooth points. There is a positive asymptotic with power
saving in suitable subprogressions.

To get the decision, first remove the case of a
[missing direction](one-square.md#decision-theorem). Search in
parallel for a rational zero three-space of the full top and for
an active linear direction, using respectively the
[plane decision](../../../../research/cubic-norm-strips/infinite-plane.md#theorem)
and [the linear decision](../../../../research/cubic-norm-strips/status.md#one-linear-variable).
If neither exists then the first two hypotheses above follow under
any of the three alternatives, since a rational zero of $D$ adds
one dimension to any zero space of $C$. The third follows as well.
The remaining parallel searches for an integral point or a prime
without a smooth local point therefore suffice, by the
[singular prime lemma][singular]. All exits are sound even when
the analytic hypotheses are unknown.

For instance take $K=\mathbf Q[\sqrt[3]2]$ with cubic norm $N$.
Allow all lower terms within the two blocks of
$$
       G_3=N(u)+7(r^3+2s^3),\qquad H_3=49N(v),
                           \qquad u,v\in K.
$$
Modulo seven the norm is from the cubic field and the binary cubic
is anisotropic. The three nonzero summands have valuations in
distinct classes modulo three over $\mathbf Q_7$. Thus even a local
direction at infinity is absent. Each of $G_3,H_3$ is singular
geometrically, and $H_3$ is geometrically reducible. The decision
and the smooth-point approximation assertion both apply.

## The quinary Hessian

Assume the three analytic hypotheses. Put $g=\nabla C$,
$M=\nabla^2 C$, $B=\nabla^2 G$ and $\Sigma=\{g=0\}$.
We use
$$
       \det M\not\equiv0,\qquad \dim\Sigma\le2 .                 \tag{1}
$$
These are [the rank and singular bounds](../../eight/ranks.tex#L1-L34)
with $m=5$, $k(C)\le2$, zero radical. The top $C$ is absolutely
irreducible. A rational linear factor contradicts $k(C)\le2$
and three conjugate linear factors contradict zero radical.
The singular cone contains at most one rational line through the
origin. Indeed two distinct rational lines there would give a
zero two-space by polarization, contrary to the second hypothesis.

We need two further geometric estimates, uniformly at all good primes.

* The condition that $B$ have corank $d$ has codimension at least $d$.
* In each later digit of a symmetric matrix lift, the lower block
  with updated corank $d$ costs codimension at least $d-1$ in the
  five new coordinates.

For the second assertion the rank calculation concerns a constant
matrix plus $M(z)$ restricted to the old kernel subspace, as in
[the digit proof](one-square.md#a-shorter-period-at-fifth-powers).
All later kernels lie in the first kernel of $B$ modulo the prime.
The degrees are uniformly bounded.

First suppose every admissible weight list for $C$ in geometric
coordinates has nonnegative sum. Admissibility assigns nonnegative
weight to each occurring monomial. Use
[the weight argument on singular strata](../../nonary/determinant.tex#L28-L43)
and [the smooth, gradient-pair and block arguments](../../nonary/geometry.tex#L99-L139).
On a conical rank-$u$ stratum of dimension $s$ inside $C=0$ one
has $s\le u$. At smooth points use $5-3-3(s-u)\ge0$, and on
positive dimensional singular strata use $s\le\min(2,2u-3)$.
The gradient-pair calculation extends the estimate to the whole
space, and cutting at infinity allows the constant part of $B$.
For a lower kernel $W$ of dimension $d$ the tangent to the
updated rank stratum annihilates the span of $g(W)$ by
differentiating minors and polarizing. This span has dimension
at least $d-1$, by the block weights of total
$5-3(d-\dim\langle g(W)\rangle)\ge0$. The bounds spread as in
those proofs.

If a negative total occurs, [convex weight descent](../../eight/ranks.tex#L27-L50)
gives a rational singular direction. Indeed with at most two negative
weights, the positive mass is strictly less than twice the largest
negative magnitude, so the corresponding variable occurs only
linearly. Hence $k(C)=1$ and there is just one negative weight.
The quadratic coefficient of this variable has rank one. A
nonzero minor of size $b$ would imply that $b$ times the negative
magnitude is at most twice the positive mass, forcing $b<2$.
Thus in rational coordinates we have
$$
         C=x_0 l^2 + A(l,z),\qquad \dim z=3,
                \qquad N(z)=A(0,z)\text{ anisotropic}.          \tag{2}
$$
Anisotropy follows by adjoining $x_0$. Over the algebraic closure
$N$ is smooth projectively or a product of three independent
coordinates. Indeed an irreducible singular plane cubic has a
unique singular point, which would be rational, and dependence
of the three conjugate factors would give a rational radical.

For either type of $N$ the rank-$u$ locus of its Hessian has
dimension at most $u$. In the smooth case differentiate the rank
stratum and use finiteness of $\nabla N$ on the kernel as in
[the smooth digit bound](../../../../research/cubic-norm-strips/quinary-means.md#prime-powers-and-short-boxes).
For a product the determinant is a nonzero multiple of the
product and rank at most one requires the origin. Cutting at
infinity allows any constant matrix shift. At $l\ne0$ the rank
of $M$ in (2) is two plus the rank of $A_{zz}$, by eliminating
the first two rows. At $l=0$ the rank is at least that of
$N_{zz}$, with equality for at most one $x_0$ at fixed $z$,
by the nonzero slope in the $ll$ entry. These bounds give the
first digit assertion, again allowing the constant shift.

For the later digits the first kernel cannot contain the
$x_0$ axis since $G_2$ there is nonzero. For a subspace $W$
of this kernel contained in $l=0$, its projection into $z$
is injective. The span of the gradient of $N$ on a subspace
of dimension $b$ has dimension at least $b-1$. For smooth
$N$ this follows from finiteness. For the product it follows
from the three pairwise products, since no two-space lies in
the singular cone and on the whole space the products are
independent. Thus $\dim\langle g(W)\rangle\ge\dim W-1$.
If $W$ is transverse to $l=0$, use this on the intersection
and add one by the component $l^2$ of $g$. This proves the
later bound in (2) too, in every good characteristic.

## Contacts for a collision

In ten variables put
$$
    R(x,x')=G(x)-G(x'),\qquad R_3=C(x)-C(x').
$$
The singular cone of $R_3$ is $\Sigma\times\Sigma$ of dimension
at most four, so $R_3$ and $R$ are geometrically integral.
The Hessian of $R_3$ has generic rank ten **on** $R_3=0$,
by (1) and the diagonal. At good prime powers define
$$
     S_q(v)=\sum_{s\bmod q}^*\sum_{Y\bmod q}
                   e_q\big(sR(Y)+v\cdot Y\big),\qquad
     A_q(v)=q^{-11/2}\max_\lambda^*|S_q(\lambda v)|.
$$
Use the same notation as in [the seven-coordinate argument](one-square.md#two-lists-for-primes-and-their-squares).
For $e=1,2$ we have nested conical levels with
$$
                     A_{p^e}(v)\ll p^{ei/2}                     \tag{3}
$$
when $v$ reduces to exact level $i$, and with the following
geometric codimensions and rational savings.
$$
\begin{array}{c|rrrrrr}
 i&0&1&2&3&4&5\\ \hline
 c_i&0&1&2&3&4&6\\
 \rho_i&0&3/2&3&9/2&6&8
\end{array}                                                      \tag{4}
$$
Thus in a progression $v=v_0+m z$ with $z$ in a ten-dimensional
box of radius $Y\ge1$, rational level at least $i$ costs at most
$O_\epsilon(L^\epsilon Y^{10-\rho_i})$ points, with $L\ge2$
bounding all the data and all coordinate magnitudes.

Use [the common conormal and normal graph incidence](../../affine-nine/transfer.tex#L20-L97)
in ten variables. Here the affine dimension is nine, the cutoff
in compact support cohomology $9+i$, and the stationary factor at
the square $p^{11}$. As there, $i$ is the dimension of the
contact cone at infinity. Contact vectors $u$ satisfy
$$
      R_3(u)=0,\qquad \nabla R_3(u)\wedge v=0,\qquad
                   v\cdot u=u\cdot dv=0 .
$$
Each component not entirely singular has dimension at most five,
since on it the zero locus of one nonzero gradient coordinate
cuts out its singular part in codimension one. At zero reduction
take level five by the [individual cubic bound, §3.5 (24)](https://arxiv.org/pdf/2005.04197#page=13)
applied before the scalar sum with singular dimension four.
At the square the affine gradient vanishes on a locus of dimension
at most four by intersection at infinity, plus one scalar.

On any frequency subcone of codimension $c$, at a general point
its tangent annihilator $U$ has dimension $c$ and contains the
contact. Thus $c\ge i$. If $c=i\ge2$ and the contact fills $U$
with general point smooth, its projective family has dimension
$(9-i)+(i-1)=8$ and dominates the projective $R_3=0$ by uniqueness
of the smooth gradient direction. Differentiating along $U$ gives
Hessian rank at most $10-i+1$, impossible. This proves the $c_i$
in (4), since at $i=5$ entirely singular contact is impossible.

### The rational saving

Work component by component in the Zariski closure of rational
points in each level. The tangent annihilator $U$ is rational at
a general rational frequency $v=(v_1,v_2)$ of that component.
We treat positive dimensional components, assigning the origin
the last level.

At level one a rational linear component of codimension one
has fixed annihilator, a singular axis since the gradients on
it lie along every general frequency in the component. Remove
that component except its proper exceptional cone and the old
level two by [the common vertical drop][vertical] for one
coordinate. At level two equality $c=2$ would fill $U$ with
singular vectors by the rank ten argument. The only rational
singular two-space is the sum of the two copies of a rational
singular axis of $C$, if present. The frequency component must
therefore lie in its orthogonal and hence equal that linear space
of codimension two. On this plane of singular vectors the quadratic
term has rank two by hypothesis. Apply [the same drop][vertical],
retaining the exceptional cone and the old level three. The
residual polynomial there after square completion cannot vanish
identically by absolute irreducibility of $R$, so the index of
the drop is zero. One may make the level-one replacement after
the level-two replacement, always retaining all higher levels.
The resulting lists satisfy (3) after excluding finitely many
primes. A remaining nonlinear rational hypersurface saves $3/2$
by [the progression form of Pila's estimate][pila].

We use two observations about rational subspaces in one copy
of the five coordinates.

* A rational space containing a two-dimensional cone of singular
  vectors of $C$ has dimension at least four. Dimension two
  would give a rational singular plane. In dimension three
  the restriction is nonzero by $k(C)\le2$, and has a singular
  divisor. It must have a repeated rational linear factor,
  and the two-dimensional cone is dense in that plane.
  Again we would have a rational singular plane.
* If a rational three-space has its gradients all on a fixed
  rational line, then $C$ vanishes on that space or restricts
  to a pure cube. In the latter case if the gradient line
  restricts nontrivially, the gradient vanishes identically
  on the plane cut out by that linear functional. Both
  alternatives contradict our hypotheses. Indeed the derivative
  of the restriction is everywhere proportional to the
  functional, so it is a polynomial in that one coordinate.

Consequently an entirely singular contact of dimension at least
three projects in at least one block to a two-dimensional cone
and its rational span there has dimension at least four. It
cannot lie in $U$ of dimension four since the projection would
be injective. A four-dimensional singular contact is a product
of two components of dimension two, hence requires $c\ge8$
by taking spans of both axes.

This proves $c\ge4$ at level three. Equality on a linear frequency
component would now require smooth contacts of dimension three
in the fixed four-space $U$. Their union has dimension at least
$(9-4)+(3-1)=7$ projectively by uniqueness of the gradient
direction, impossible. Pila on nonlinear components gives the
claimed $9/2$. Codimensions alone throughout imply uniform box
savings by finite linear projection.


### The two high levels

It remains to treat contact components of dimension $j=4,5$
with general point smooth. For a nonzero block frequency $v_i$
its corresponding projection lies in
$$
                     Z_{v_i}=\{z:g(z)\parallel v_i\},
$$
including the zeros of $g$. Hence that projection has dimension
at most three, by (1) and cutting by a gradient coordinate.
The possible directions of $v_i$ with projection dimension
$r\ge2$ lie in a cone of dimension at most $5-r$ in the
five-dimensional frequency space, for a projection generically
outside $\Sigma$. Indeed the projectivized gradient is generically
finite by (1). Its positive dimensional fibres in the smooth
domain of definition occupy a subset of dimension at most three
there, and the projective fibre dimension is at least $r-1$.
For a missing block frequency, say $v_1=0$, the first projection
lies in $\Sigma$. Thus the second has dimension at least $j-2$,
giving total frequency codimension at least seven at $j=4$ and
eight at $j=5$.

Let both frequencies be nonzero. The two projection dimensions
$r,s$ satisfy $r+s\ge j+1$. The common nonzero gradient scalar
is fixed by either projection and varies by scaling. Hence one
projection, say the first, has dimension three. Its rational span
in $\pi_1 U$ has dimension at least four by the second observation
above. Fix a general first coordinate. The fibre of dimension
$j-3$ in the second copy lies in a translate of
$K=\ker(\pi_1|_U)$ and has constant gradient. Intersecting its
closure at infinity gives a cone of singular vectors of $C$ of
dimension at least $j-3$ inside this rational $K$.

For $j=5$ this gives $\dim K\ge4$ and $c\ge8$. For $j=4$ it gives
$c\ge6$ unless $K$ is a rational singular line. Suppose the latter,
with generator $e$. The general fibre then fills an affine line
parallel to $e$. Thus its second coordinates lie in $\ker M(e)$
by differentiating the constant gradient on the line. The gradient
on this kernel is invariant under the $e$ direction. If
$\operatorname{rank} M(e)\ge2$ the possible $v_2$ thus have
dimension at most two, and the possible $v_1$ have dimension at
most two from projection dimension three. This again gives
$c\ge6$.

For $\operatorname{rank}M(e)=1$ use (2), which follows directly
from the rank and the existence of the singular axis even without
the weight test. We claim that only finitely many projective
directions of the gradient have a three-dimensional cone in a
fibre outside $\Sigma$. At $l\ne0$ normalize $l=1$, so the
$x_0$ derivative fixes the gradient scalar. The three $z$ equations
have dimension at most one by intersection at infinity with
$\nabla N=0$, and the remaining equation fixes $x_0$. At $l=0$
the gradient is independent of $x_0$. If its $z$ part is nonzero
then $[\nabla N]$ must have a positive dimensional projective fibre
in the $z$ plane. There are only finitely many such fibres since
this map is generically finite, also for the product of three
coordinates. On each curve component, the ratio of the $l$
derivative to a nonzero $z$ derivative must be constant for
a three-dimensional cone to survive. The case with zero $z$
part gives only the $l$ direction. This proves the claim.
Now $v_1$ has at most one dimension and $v_2$ at most three
since $s\ge2$. This proves $c\ge6$ in the last case and
establishes (4).

## A sieve on the two equal copies

Put $v=v_0+m z$ as in (4) and sum over good cube-free
$\ell\asymp D_0$, $(m,\ell)=1$, with $D_0\ge1$ included in
the height bound. Then
$$
   \frac1{D_0Y^{10}}\sum_\ell\sum_z A_\ell(v)
       \ll_\epsilon L^\epsilon\max(1,(D_0/Y^3)^{10/3}).          \tag{5}
$$
It suffices to treat $Y\ge D_0^{1/3}$ by enlarging smaller boxes.
Use [the progression sieve](one-square.md#cube-free-moduli-in-a-progression)
with the new table. At rational level $J$ the cost per frequency
after summing the unrestricted modulus and normalizing by $D_0$
is, up to $L^\epsilon$,
$$
      (D_0/\textstyle\prod d_i)^{J/2}\prod d_i^{i/2-1},
$$
where $d_i$ is the product of the exact prime powers at reduced
level $i>J$, $R_i=\operatorname{rad}(d_i)\ge d_i^{1/2}$.
There are $O_\epsilon(L^\epsilon)$ choices per frequency by
divisibility of a nonzero defining value of the next level. Fix
dyadic sizes throughout. For $J\ge3$ the cost is $O(D_0^{J/2})$,
paid for by (4). At $J=0$ it is at most $d_3^{1/2}d_4d_5^{3/2}$.
The [sieve with unknown squarefree divisors][flag] saves
$$
       \min(Y,R_3R_4R_5)^2\min(Y,R_4R_5)\min(Y,R_5)^2 .
$$
This suffices. In logarithms replace $Y$ by $D_0^{1/3}$,
$R_i$ by $d_i^{1/2}$, and check the simplex $\prod d_i\le D_0$,
allowing fixed factors. The logarithmic saving is concave.
At the three nonzero vertices the savings in powers of $D_0$
are $2/3,1,5/3$ against $1/2,1,3/2$ respectively.

At $J=1$ the cost is at most $D_0^{1/2}d_4^{1/2}d_5$.
If $R_4 R_5>Y$, use the last display with $R_3=1$, saving
$Y^3\min(Y,R_5)^2\gg D_0 d_5^{1/2}$, enough.
Otherwise count the actual progressions modulo $R_4R_5$.
There are at most $O(R_4 R_5)$ choices of the radicals. For
each, bounded-degree counting at the primes and CRT restrict
the residue classes to a proportion at most
$O_\epsilon(L^\epsilon R_4^{-4}R_5^{-6})$. On each remaining
class use the rational count (4) with scale $Y/(R_4R_5)$.
The saving is therefore
$$
            Y^{3/2} R_4^{4-1-3/2} R_5^{6-1-3/2}
               \ \ge\ D_0^{1/2} d_4^{1/2} d_5
$$
up to the same epsilon losses. At $J=2$ the cost is at most
$D_0 d_5^{1/2}$. If $R_5>Y$ use the saving $Y^5$ from the
unknown divisor. Otherwise count the progressions as above
for saving $Y^3 R_5^{6-1-3}$. This proves (5).

## Higher powers

As in [the shorter period argument](one-square.md#a-shorter-period-at-fifth-powers),
include fixed exceptional primes in a scalar subprogression on
which $\det B$ has fixed finite valuation at those primes, using
the same subprogression for both copies. There $A_{p^e}\ll_p p^{e/2}$
at every exponent. At other primes the change affects (3) only by
unit scaling and a phase. Continue to denote the resulting sums
by $S_q,A_q$.

Let $e=3b+j\ge3$, $j=-1,0,1$. The
[Taylor bound](one-square.md#a-shorter-period-at-fifth-powers)
now uses ten coordinates and no separate Gauss sum. Summing each
unit scalar in absolute value, we have
$$
 A_{p^e}(v)\le p^{e/2}p^{-b}\sum_{\alpha\bmod p^b}^*
 \sum_{\substack{U\bmod p^b\\ \alpha\nabla R(U)=-v\bmod p^b}}
                   p^{(\sum_{i<b}d_i+j d_{b-1})/2},             \tag{6}
$$
where $d_i$ counts the elementary divisors of the ten-coordinate
Hessian at $U$ divisible by $p^{i+1}$. This formula uses $R$
before substitution at the good primes. Indeed the scalar sums
before normalization cost $p^{10e/2}$ times the weighted gradient
count, and $10e/2+e-11e/2=e/2$. The Hessian blocks lift separately,
so the [quinary estimates](#the-quinary-hessian) give first-digit
saving $d_0$ and later saving $(d_i-2)_+$ in the exponent, uniformly
over previous digits. Thus after removing $p^{e/2}$ the majorant has
period $p^\nu$ and mean at most $K^e p^\mu$ as follows, adding the
two rows for fifth powers.
$$
\begin{array}{c|cc}
        &\nu&\mu\\ \hline
 e=5,\ d_0\le3&1&3/2\\
 e=5,\ d_0\ge4&2&-2\\
 j=-1,\ e\ge8&b& b-3\\
 j=0&b&b-1\\
 e=4&1&0\\
 j=1,\ e\ge7&b&b
\end{array}                                                       \tag{7}
$$
Indeed averaging over frequency classes leaves the average over $U$
of the displayed weight as an upper bound. At $j=0$ the first digit
costs $-d_0/2$ and each other digit at most one after the savings.
For $j=1$ the doubled last digit costs at most two, or zero if first.
For $j=-1$, $b\ge3$, combine the first two digits using
$d_1\le d_0$ for total cost at most zero. The last weight is
omitted. At $e=5$ keep full periods if $d_0\ge4$, costing
$-d_0/2$. Otherwise shorten by one digit, allowing at most
$p^{d_0}$ lifts of $U$ per scalar lift by the first Hessian.
Discarding the last gradient test at this price costs $d_0/2$
in the exponent after averaging, yielding (7).

For $q\asymp X$ and a box of radius $X^{1/3}$ in the ten
frequencies this proves
$$
  \frac1{X X^{10/3}}\sum_{q\asymp X}\sum_{v\text{ in box}}
          A_q(v)\ll_\epsilon L^\epsilon X^{1/16},              \tag{8}
$$
where $L$ bounds $X$ and the box height. Indeed write $q=r\ell$
as in [the complete modulus average](one-square.md#the-complete-modulus-average)
with $r$ including the full powers at the exceptional primes and
the powers of exponent at least three elsewhere. For each choice
of rows in (7), let $M_0=\prod p^\nu$ be the period and
$H_r=\prod K^e p^\mu$ the mean bound over the good factors.
Applying (5) in these progressions with
$Y=\max(1,X^{1/3}/M_0)$ costs
$$
      \ll_\epsilon L^\epsilon r^{-1/2}H_r
                             \max(1,(M_0^3/r)^{10/3}) .
$$
If $M_0>X^{1/3}$ include the factor $(M_0/X^{1/3})^{10}$
from the number of classes against $(X/r)^{10/3}$ in (5),
giving the same bound. After extracting $X^{1/16}$ the exponent
at each good power before $K^e$ is
$$
         -9e/16+\mu+\tfrac{10}3 (3\nu-e)_+\le -1-e/50 .
$$
The closest row is $e=8$. Enlarge the fixed exceptional set so
$K\le p^{1/100}$ elsewhere and sum the convergent Euler product.


## Minor arc bound

Take a smooth weight $w$ on a sufficiently small real box with
invertible quinary Hessian $M$, and the scalar subprogression just
specified, writing $G'$ for the substituted polynomial. Let
$$
             T(\alpha)=\sum_{x\in\mathbf Z^5} w(x/P)e(\alpha G'(x)).
$$
On the complement $\mathfrak m$ of the arcs around reduced
fractions with $q\le P^\delta$, of radius $P^{-3+\delta}$, for
$0<\delta\le1/40$, we have
$$
                  \int_{\mathfrak m}|T(\alpha)|^2\,d\alpha
                          \ll P^{7-\eta},\qquad \eta>0 .         \tag{9}
$$

Indeed (8) tiles boxes of any radius $W\ge X^{1/3}$ up to
polynomial height, giving
$\sum_{q\asymp X}\sum_{|v|\le W}|S_q(v)|
\ll_\epsilon P^\epsilon X^{11/2+1/16}W^{10}$.
This is stronger than the complete sum bound required in
[the positive integrand argument](../../../../research/cubic-norm-strips/quinary-means.md#using-positivity-before-poisson-summation).
Cover the minor arcs by Dirichlet intervals with
$X\asymp q\ll P^{3/2}$, $U\asymp1+P^3|\alpha-a/q|\ll P^{3/2}/X$.
At fixed $q$ and displacement the sum may include every reduced
numerator since the squared integrand is nonnegative. Poisson on
both copies gives the complete sum $S_q$ with factor $P^{10}q^{-10}$
and real decay
$U^{-5}(1+P|v|/(XU))^{-N}$ by the invertible Hessian. As in that
argument, relaxing $1/16$ to $1/10$, the normalized cost after
division by $P^7$ is
$$
             \ll_\epsilon P^\epsilon X^{-17/5} U^{-4}
                               \max(X^{1/3},XU/P)^{10}.
$$
The first radius gives $X^{-1/15}U^{-4}$, with $X$ or $U$ at
least a constant times $P^\delta$. The second gives at most
$P^{-1}X^{3/5}\ll P^{-1/10}$. This proves (9).

## Returning to eight variables

The ternary top $D$ has no repeated factor, since a repeated
linear factor would leave at most two essential variables.
Consequently the critical codimension of the full top is at
least $8-2-1=5$. In particular $F$ is geometrically integral.
At all fixed primes choose smooth local points in the prescribed
opens where $\det B\ne0$, possible by (1), dominance of projection
onto the five variables and density of smooth local opens. Use
CRT to take a product of scalar progressions meeting the lattice
requirements and fixing those valuations. Choose small real boxes
on a smooth real zero of the new top with nonzero values on the
two blocks and invertible quinary Hessian. This is possible by
(1), oddness and independent real scaling, also avoiding any fixed
finite union of proper ternary linear spaces.

Use the [ternary collision argument](../../../../research/cubic-norm-strips/five-three.md#the-ternary-norm-in-the-circle-integral)
unchanged for the second block. For clarity, in the collision of
two copies its critical codimension is at least four. The
[uniform counting theorem](../../../../research/cubic-norm-strips/four-count.md#theorem),
using [OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf),
gives a second moment $O_\epsilon(P^{3+\epsilon})$ off finitely
many affine four-planes. Any such plane projecting onto a whole
triple would give a translation direction of that ternary polynomial
by taking a nonzero vector in the kernel of the other projection.
Hence the real supports can avoid their projection directions.
By Cauchy–Schwarz and (9) the minor integral is $O(P^{5-\eta'})$
for some $\eta'>0$.

The [major arc calculation](../../../../research/cubic-norm-strips/bridged.md#major-arcs)
uses only critical codimension at least five, smooth local points
and nonzero real gradient on the support. It gives a positive
main term of order $P^5$ with power saving. This proves the
assertion, including approximation by choosing the local boxes,
and density by avoiding any proper closed subset at one prime.

The [arithmetic checks](check_five_three.py) cover the anisotropic
example, the short progression sieve and all digit transitions in
(7). The unresolved split case after the stated decisions requires
a rational zero plane and a rational singular point on $C$, with
an anisotropic $D$. There is no claim here for arbitrary mixed
terms between blocks.

[singular]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L35-L88
[vertical]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/verticallevels.tex#L1-L137
[pila]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/strictcontact.tex#L65-L81
[flag]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/flagsieve.tex#L45-L146
