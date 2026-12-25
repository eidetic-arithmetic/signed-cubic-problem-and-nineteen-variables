# Integral points from a tangent at a finite point

## Theorem

Let $F$ be a rational cubic, $P$ an affine rational zero,
and put $T=\ker dF_P$ in the vector space of translations.
Use the full space if the derivative is zero. On $T$ write
$$
              F(P+W)=B(W)+C(W)
$$
with $B$ quadratic and $C$ cubic, both homogeneous.
Assume the following.

* $r=\dim T\ge7$ and $\operatorname{rank}B\ge5$ on $T$.
* $D:C=0$ in $\mathbb P(T)$ is smooth and has a rational point.

Fix a full rational affine lattice coset in the original
space and open boxes inside it at any finite set of primes.
The following **finite test suffices** for integral solutions
in that coset and boxes, Zariski dense on $\{F=0\}\cap(P+T)$.
For each finite prime ask for
$$
 \begin{split}
  &v\in D(\mathbb Q_p),\quad W\in T(\mathbb Q_p),\quad
            dC_v(W)=0,\qquad C(W)B(W)\ne0,\\
  &\hspace{25mm} P-\frac{B(W)}{C(W)} W
                      \quad\text{in the required local set}.    \tag{1}
 \end{split}
$$
Equivalently the local set must contain a point of the tangent
section with nonvanishing cubic displacement from $P$,
such that the displacement belongs to a tangent hyperplane
of $D$. Indeed the displacement itself can serve as $W$.
There is no condition on the reductions of $P$ outside this
test. We allow $P$ to be outside the lattice.

In particular this is a density theorem on the **whole
cubic** when $P$ is singular. For $r\ge8$ one may replace
the rational point assumption by local solubility of $D$
using [the smooth Hasse theorem](smooth-eight.md#theorem),
with its stated arithmetic inputs including [OpenAI,
Finiteness of Tate–Shafarevich groups of abelian varieties
over number fields, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf).
We give a [family of applications](trapped-node.md#theorem)
with no rational line at infinity. We give no negative
conclusion from failure at one particular $P$.

The important distinction from [the tangent at infinity](moving.md#theorem)
is the hyperplane in (1). At a singular point taken as
origin the old equation on the output $R$ would be
$dC_v(R)+B(v)=0$. Here it is $dC_v(R)=0$.
The two conditions can be disjoint at a finite prime.

### Freedom at the old places

Choose a rational lattice basis for $T$ and clear a common
denominator of $B,C$. In these coordinates the output map
$$
           \Psi(W)=P-B(W)W/C(W)
$$
is unchanged. It gives the third point on the line through
$P$ in a projective direction in $T$, birationally on
$BC\ne0$. The hypersurface on $P+T$ is geometrically
integral by its smooth irreducible leading form.

Take $S$ containing the specified primes, the exceptions
for the lattice and coordinates, all denominators of
$P$, primes up to a sufficiently large fixed bound, and
bad reduction of $D$. Thus off $S$ an integral displacement
in our coordinates suffices. For any good primitive $v$
the tangent section in reduction is geometrically integral
since its singular set is finite by finiteness of the
Gauss map, as in
[the uniform argument](moving.md#the-local-conditions-persist).
In particular on that hyperplane **every unit value** of
$C$ is attained integrally for all sufficiently large
primes. Indeed $C(W)-m t^3$ there is geometrically
irreducible by restriction to $t=0$ and a smooth point
in the chart $t=1$ exists by [Ghorpade–Lachaud, Theorem
11.1](https://arxiv.org/abs/0808.2169) and the lower dimension
of the singular locus, uniformly by the degrees.
Alternatively smoothness in the chart follows by Euler
for $p>3$. Lift by Hensel.

Thus at every prime outside $S$ we can take a rational
direction on $D$, use $C(W)=1$ locally and avoid $B(W)=0$
by perturbing $W$ on the hyperplane. The restriction of
$B$ is nonzero by rank. This proves the finiteness of the
test, using local field decision at $S$. At each of those
places (1) persists in an open of the direction $v$ since
the single linear equation on $W$ varies smoothly and
the other requirements are open.

Choose a rational $v$ simultaneously in the required opens,
in a real component containing an indefinite second form,
and satisfying
$$
                 \operatorname{rank}(B|_{H_v})\ge5,
                 \qquad H_v=\ker dC_v .
$$
For this use [finite-place approximation in seven
variables](finite-seven.md#theorem), starting in an indefinite
real open by the [real argument](tower-lines.md#an-integral-criterion).
The rank requirement is a nonempty open condition. If $B$
is nonsingular the loss is at most two. If it is singular
a general $H_v$ is transverse to its radical and retains the
full rank, since no nonzero directional derivative of $C$
vanishes identically on $D$. We may also require $v$ itself
to have nondegenerate indefinite second form. We have
infinitely many distinct choices of tangent hyperplane,
by real openness of the available neighborhood
[using two chords](moving.md#moving-a-rational-direction-at-the-real-place)
and finiteness of the Gauss map.

## The prime to cancel

On the chosen $H_v$ the projective intersection
$$
                       B(W)=C(W)=0                              \tag{2}
$$
is geometrically integral. Here is a useful rank argument.
The homogeneous coordinate ring of the quadric is factorial
over the algebraic closure. Indeed split off $XY$ so
$B=XY+B_0$, with $\operatorname{rank}B_0\ge3$. Then $X$
is prime by irreducibility of $B_0$, and localization at $X$
is factorial. To recall the elementary criterion, factor
elements in the original noetherian domain into irreducibles.
An irreducible other than $X$ stays irreducible on localization
by clearing powers of $X$ and using its primality. It is then
prime there and also downstairs by the same cancellation.
This proves the assertion.

The section $C|_{H_v}$ has only finitely many projective
singularities as above. If its image in the quadric ring
vanished or factored nontrivially, homogeneity would give
$$
                         C|_{H_v}=L R+B M
$$
for linear $L,M$ and quadratic $R$, allowing a zero term.
On the common zero locus of $L,R,B,M$ the section would
be singular. This locus has dimension at least $r-6\ge1$
in the projective hyperplane of dimension $r-2$, impossible.
Thus $C$ is prime on the quadric, proving the assertion.

After $v$ is fixed, (2) consequently has a smooth point
with independent gradients at all sufficiently large
residue primes by good spreading and the same finite-field
estimate. These further exceptions need only be avoided by
**one** new prime. At all other primes off $S$ the earlier
uniform unit argument remains valid independently of $v$.

Choose $m\in\mathbb Q^\times$ approximating the nonzero
local $C(W)$ at $S$, with exterior ideal a single sufficiently
large prime $l$ to order one. Explicitly multiply the prescribed
powers of primes in $S$ by a prime in a suitable reduced
progression, using Dirichlet's theorem. Adjust each local
$W$ by a scalar close to one so $C(W)=m$ exactly, by the
openness of cubing near one. This does not change $\Psi(W)$.
At $l$ start with the good smooth point of (2), and lift on
$H_v$ to
$$
                    C(W)=m,\qquad B(W)\equiv0\bmod l .
$$
At the remaining primes off $S$ represent the unit $m$
integrally on that hyperplane.

Apply [the moving tangent theorem](moving.md#theorem)
to the **level** $C(W)=m$ in $r$ variables, initially with
direction $v$. The projective closure is smooth since
$m\ne0$, and on its affine part the tangent requirement
is exactly $dC_v(W)=0$. The two differentials are independent
by evaluation on $W$. The open conditions at $S$ and at $l$
can be encoded by a full rational lattice coset in $W$
using the Chinese remainder theorem, including denominators
at $S$. Consequently there are Zariski dense solutions on
this level retaining the conditions even when the direction
moves. At $l$ the single power in $m$ is canceled by $B$.
At every other prime off $S$ the displacement is integral
because $m$ is a unit. At $S$ we retained the output boxes.
Finally the map from this level to projective directions
is dominant, so $\Psi$ gives the stated density.

The proof uses no hypothesis about the size of a first
integral solution. One can enumerate a witness after the
positive test. See `python3 -B affine_tangent.py` for
the formulas and auxiliary-prime calculation.
