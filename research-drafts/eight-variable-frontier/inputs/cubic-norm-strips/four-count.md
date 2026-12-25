# Four cubes at a moving level and a uniform cubic estimate

## Theorem

Let $F$ be a cubic polynomial in $n\ge4$ variables,
with arbitrary complex coefficients. Assume only
$$
      r=\operatorname{codim}_{\mathbb A^n}
                       \{\nabla F_3=0\}\ \ge4
$$
over $\mathbb C$. In any box of side $B\ge2$ there are
$$
                   O_{n,\epsilon}(B^{n-3+\epsilon})             \tag{1}
$$
integer zeros **outside the rational affine
$(n-2)$-planes on $F=0$**. There are boundedly many
such planes. The constant in (1) is independent of all
coefficients and the position of the box. Again one
may count in the coordinates of any full lattice coset.

In particular, uniformly for **every nonzero $k$**,
$$
    \#\{x\in[-B,B]^4\cap\mathbb Z^4:
                a_1 x_1^3+\cdots+a_4 x_4^3=k\}
                     \ll_\epsilon B^{1+\epsilon}
                   \quad(a_1a_2a_3a_4\ne0).                    \tag{2}
$$
The projective closure is smooth. A plane in a smooth
cubic threefold is impossible since the two normal
quadrics on the plane have a common zero. At level zero
the estimate holds off the rational planes. This
distinction is necessary even for ordinary cubes.

We use the [uniform family argument](affine-count.md#the-uniform-counting-input)
from [field-counts](../field-counts/points.tex#L92-L129)
and [OpenAI, Vojta's conjecture and strong Bombieri–Lang,
Theorem A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf).
The essential geometry is in four variables.

## When a single line is the whole boundary

In four variables let $X\subset\mathbb P^4$ be the
closure and let $D$ be the smooth cubic surface at
infinity. Both are integral. In particular $X$ is
smooth on a neighborhood of $D$.

**Lemma.** If an integral surface $W\subset X$ meeting
the affine chart has its entire boundary supported on
one line $L\subset D$, then $W$ is a plane.

Write $m=\deg W$. Near $D$ the surface is Cartier,
and $W|_D=mL$ by taking degrees. By adjunction on $D$,
$L^2=-1$, so $\mathcal O_X(W)|_L=\mathcal O_L(-m)$.
The normal sequence on $L$ is
$$
  0\longrightarrow \mathcal O_L(-1)
   \longrightarrow N_{L/X}\longrightarrow\mathcal O_L(1)
   \longrightarrow0 .
$$
If the defining section of $W$ vanishes to order
at least $j$ on $L$, its degree $j$ term is a
section of
$$
                 \mathcal O_L(-m)\otimes
                             \operatorname{Sym}^j(N_{L/X}^*).
$$
Every line quotient in the induced filtration has
degree at most $j-m$. Thus for $0\le j<m$ the
term is zero. Induction puts the section in the
$m$-th ideal power all along $L$.

Consequently $W$ has multiplicity at least $m$
at **every** point $P$ of $L$, using the local
hypersurface description in a smooth threefold.
If projection from $P$ has two-dimensional image
on $W$, two general hyperplanes through $P$ cut
a proper zero-cycle of degree $m$ with a point
away from $P$. At $P$ they cut the smooth
threefold transversally to a smooth curve and the
section vanishes on it to order at least $m$.
This is impossible. Thus $W$ is a cone with
vertex $P$, since through a general point the
whole line to $P$ belongs to $W$, and then by
closure the same holds through every other point.
Using two distinct vertices on $L$ and one point
off it puts a plane in $W$, proving the lemma.

## Lifting from the reduced boundary

For the uniform family input take $a=1$ and remove
the union of the geometric planes in each fiber.
This is a relative open, since containment of a
plane through a point is a projective incidence.
In the minimal family argument keep only points
in this open. The extracted family meets it in
its general fiber by the same shrinking argument
as in [the minimal family lemma](../field-counts/points.tex#L359-L429).
We must verify the adjoint condition on every
positive-dimensional $W$ meeting that open.

For curves lift from a single point at infinity.
For $X$ lift from $D$ where $K_D+H=0$. Both use the
[same residue sequence and vanishing](affine-count.md#a-section-from-just-one-boundary-component)
with $H$ the hyperplane pullback. For a surface take
a log resolution $Y\to W$ and let $\Delta$ be
the whole reduced inverse boundary, a nodal curve.
It is connected. Indeed the full boundary $A\sim H$
has $H^1(Y,\mathcal O_Y(-A))=0$ by duality and
big and nef vanishing, so $H^0(\mathcal O_A)$
consists of constants.

Now $\deg H|_\Delta\ge2$, since otherwise exactly
one component maps onto a line, with degree one,
and all others map to points. By connectedness
the whole image would be that line, contrary to
the lemma and the chosen open. Riemann–Roch gives
$$
        h^0(\Delta,\omega_\Delta(H))
          \ge p_a(\Delta)-1+\deg H|_\Delta\ge1 .
$$
Here $p_a(\Delta)=h^1(\Delta,\mathcal O_\Delta)\ge0$.
The adjunction sequence for the entire Cartier
divisor $\Delta$, and $H^1(Y,K_Y+H)=0$, lift this
section to $K_Y+\Delta+H$. This proves the
required condition, including singular $W$.

The uniform input first gives (1) off geometric
planes for rational coefficients of height $B^{O(1)}$.
For [interpolation](affine-count.md#discarding-the-coefficient-bound)
use the integer points off the geometric planes
as rows. Impose smoothness at infinity and, **for each
of those points**, the condition that no plane
through it lies in the new cubic. The latter is
open, with complement cut out by equations of
bounded degree in the coefficients, by the fixed
universal plane incidence. On the row kernel choose
one nonvanishing equation at the given cubic for
each condition. Their product has degree $O(B^4)$.
A grid of that degree plus one per coordinate in
the small rational kernel basis still gives a
rational cubic of height $B^{O(1)}$ satisfying
every condition. This proves uniformity over
complex coefficients.

## Slicing and the number of planes

Choose four linear coordinates $x$ and $n-4$
remaining coordinates $t$ so that the homogeneous
cubic $G(x)=F_3(x,0)$ cuts out a smooth cubic
surface in $\mathbb P^3$. This is possible by the
critical codimension and Bertini. The coordinate
matrix can have bounded integer entries by
interpolating its determinant times the
discriminant of the restriction. Its image on
$\mathbb Z^n$ has bounded index. Split into the
bounded number of translates of this image and
use boxes of side $O_n(B)$ in the new coordinates.

The lines of $G=0$ form a bounded finite set.
Indeed each line has normal bundle $\mathcal O(-1)$
in the surface, so has zero tangent space in
the line scheme, which has fixed defining degrees.
For its corresponding vector plane $U$ take a
complement $V$ in the four-space. An affine plane
in the slice with that direction must be
$x\in b+U$, $b\in V$. Its degree-two condition on
$u\in U$ is
$$
             dG_u(b)+Q_t(u)=0,
$$
where $Q_t$ is the quadratic part in $x$ and
depends affinely on $t$. The map $b\mapsto
dG_{\bullet}(b)|_U$ is injective. Otherwise the
two normal quadrics on the line are dependent,
so have a common zero, contradicting smoothness.
Thus two of these equations prescribe $b=b(t)$
affine linear in $t$. This proves uniqueness per
direction also when $n=4$.

The remaining plane conditions are polynomials
in $t$ of bounded degree. If any is nonzero,
there are $O_n(B^{n-5})$ exceptional slices for
this direction when $n>4$, and none when $n=4$.
Their planes contribute $O_n(B^{n-3})$ by
projection to two coordinates. Otherwise
$x\in b(t)+U$ describes one affine $(n-2)$-plane.
Conversely every such plane must occur this way.
Its direction intersects the four-space in
dimension at least two and at most two, as $G$
contains no projective plane. It therefore
projects onto the entire $t$-space and is forced
by the same normal equations. These observations
also bound the number of geometric $(n-2)$-planes.
On any plane not defined over $\mathbb Q$ the
rational points span at most an affine
$(n-3)$-space, which costs $O_n(B^{n-3})$ as well.

Sum the four-variable estimate off geometric
planes over the $O_n(B^{n-4})$ slices and add
these contributions. This proves (1).

## Two binary polynomials

Let $f,g$ be binary polynomials of degree three
with separable top forms. Uniformly in $k$ the
solutions of
$$
                     f(x)-g(y)=k
$$
in a box of side $B$ consist of $O_\epsilon(B^{1+\epsilon})$
points and the contributions of just the following
rational planes.

* Graphs of invertible affine maps $y=T(x)$ with
  $f-g\circ T=k$ identically.
* Products of two affine lines on which $f,g$
  are constant with the specified difference.

Indeed the top form in four variables is smooth.
If one projection has dimension two, its inverse
on the plane gives a graph. The other projection
must also have dimension two by separability.
Otherwise both have dimension one and the plane
is the product. For homogeneous $f,g$ at $k\ne0$
there are no planes since the closure is smooth.

For example for $I=[-B,B]\cap\mathbb Z$, $N=|I|$,
$S(\alpha)=\sum_{x\in I}e^{2\pi i\alpha x^3}$,
$$
 \int_0^1 |S(\alpha)|^4 e^{-2\pi i k\alpha}\,d\alpha
   =\mathbf1_{k=0}(3N^2-3N+1)+O_\epsilon(B^{1+\epsilon})
                    \qquad(k\in\mathbb Z).
$$
At zero the only rational graphs permute the two
variables, by the Hessian determinant proportional
to $xy$. The only rational constant line has
$x+y=0$. The three planes meet pairwise along
lines with $N$ points each and all three meet at
the origin. This proves the stated main term.

[The script](four_count.py) checks the normal
maps, the exceptional planes and the first counts.
In the six-variable example
$$
 x^3+y^3+z^3+t^3+(x+y)u^2+(z+t)v^2+u+v
$$
the leading critical locus has codimension exactly
four. The restrictions at fixed $u,v$ have a plane
only for $u+v=0$, when $x+y=z+t=0$ works. Thus
the exceptional slices really can contribute order
$B^{n-3}$ without an affine $(n-2)$-plane on the
full cubic.
