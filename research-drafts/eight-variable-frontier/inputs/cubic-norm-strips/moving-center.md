# A line over a small extension at infinity suffices in eight variables

## Integral decision theorem

Let $F$ be a rational cubic in $n\ge8$ variables with
homogeneous cubic part $C$. Suppose
$$
             D:\ C=0\quad\text{in }\mathbb P^{n-1}
$$
is smooth and **contains a projective line over a tower
of field extensions of successive degrees two, four or
five** starting over $\mathbb Q$. A rational line suffices.
No condition on the lower terms is needed. Then

* on any full rational lattice coset, smooth integral
  local points at all finite primes suffice for integral
  solubility, with arbitrary simultaneous finite
  approximation at such points and Zariski density,
* integer solubility is decidable, including singular
  points.

No condition is imposed on the quadratic part along the
line, and there is no extra quartic or local tangent
test. Compare [the projection from a rational line](line-quartic.md#theorem).
The degree hypothesis concerns fields in a tower, with
no requirement on the normal closures.

More generally it suffices that for a general rational
hyperplane $H$ the section $D\cap H$ has a rational point.
Here general means every rational hyperplane in a nonempty
Zariski open. This suffices for example if $D$ contains

* a curve of any genus defined over $\mathbb Q$, of
  degree prime to three, contained in a rational
  projective four-space, or
* a curve defined over $\mathbb Q$ of degree five in any span.

Indeed a line over the tower meets every rational hyperplane
over that tower. Descend by [the degree-five theorem](degree-five.md#theorem)
including its lower degree steps using
[Alexeev–Schreieder, Theorem 1.2](https://arxiv.org/abs/2609.15930).
For a curve in a four-space intersect with the hyperplane to
get an effective cycle of degree prime to three on a rational
three-space. The same surface theorem gives a point,
with the identically zero restriction immediate. For a
degree-five curve one constituent point has degree one,
two, four or five. These arguments on cycles also apply
after a tower as above.

We use the [smooth eight-variable Hasse theorem](smooth-eight.md#theorem)
and [finite approximation in seven variables](finite-seven.md#theorem),
with their arithmetic inputs, in particular
[OpenAI, Finiteness of Tate–Shafarevich groups of abelian
varieties over number fields, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf).
The line hypothesis is used only for the rational point
on a moving hyperplane section of $D$.

## Geometric conditions on the center

Write $X:G=0$ in $\mathbb P^n$ for the homogenization,
with last coordinate $s$. It is geometrically integral
by the leading form. Its singular set is finite since it
misses $s=0$. A cone has its vertex in the affine chart
and is a translate of $C$, with rational vertex by
uniqueness. In that case use the translated-cone argument
in [the seven-variable theorem](finite-seven.md#integer-equations)
with any rational point of $D$, available by hypothesis.
For the rest suppose $X$ is not a cone.

At a general affine point $P$ let $T_P=\ker dF_P$ on
the space of translations. We claim that
$$
                      P\longmapsto [dF_P]                        \tag{1}
$$
is dominant onto the space of hyperplanes at infinity.
It is also the restriction of the full projective polar
row to the variables at infinity. The image closure contains
the dual of $D$ by evaluation at infinity. This dual has
dimension $n-2$ by finiteness of the Gauss map. If (1)
is not dominant its image closure therefore equals the dual.

In this last case at a general $P$ take a point $v\in D$
with $dC_v$ proportional to $dF_P$.
View $P$ in homogeneous coordinates with $s=1$ and $v$
with $s=0$. One may work locally on a generically étale
cover choosing $v$, by separability in characteristic
zero. Use the [polar notation](center-poles.md#local-lemma).
Then $L_P(v)=0$. On differentiating this condition in
$P$, the term involving the derivative of $v$ vanishes,
since $L_P$ on the variables at infinity is proportional
to $dC_v$. Consequently $b_P(v,-)$ vanishes on
$\ker L_P$ and so is proportional to $L_P$. This follows
first on affine tangent vectors, then also on the radial
vector by polarization. In particular
$B_P(v)=L_v(P)=0$. It follows that the **full** linear
forms $L_v,L_P$ are proportional, since both kill $P$.
The line joining $P$ and $v$ lies on $X$, and all three
coefficients of the gradient along that line are
proportional to $L_P$. The common binary quadratic
factor has a geometric zero, giving a singular point
of $X$ on the line.

There are only finitely many such singularities. For
each, containment of its line with $P$ in $X$ is a
closed condition on $P$. Thus one of them joins to
every point of $X$, the excluded cone. This proves (1).

It follows that $D_P:C|_{T_P}=0$ is smooth for general
$P$. Also the quadratic part of $F$ at $P$ on $T_P$
has full rank generically. Indeed it represents the
differential of (1) up to the factor two, identifying
the dual of $T_P$ with the quotient by the gradient
row. Use dominance between equal dimensions and
characteristic zero. In particular the quadratic
rank and smoothness in [the affine tangent theorem](affine-tangent.md#theorem)
are available.

## Choosing rational centers with no bad poles

Let $Z\subset D$ be the locus where the second fundamental
form of $D$ has rank less than three. It has dimension at
most two. On the smooth part of each geometric component
the restricted Gauss map is finite and generically separable,
so its rank there is the dimension of that component.
This is bounded by the ambient differential rank, given by
the second form. Use the same minors in reduction.

Take a finite list $S$ including the prescribed finite
places, the lattice and model exceptions, bad reduction
of $D$, two and three and all sufficiently small primes.
At $S$ take the required smooth local points in the
specified boxes. We can find a rational affine point
$P$ in any chosen geometric open of $X$, in these boxes,
such that **at every pole prime outside $S$, its reduction
misses $Z$**. Here are details that allow even a singular
$X$.

Take a general rational hyperplane $J$ in $\mathbb P^n$.
It can be chosen with $Y=X\cap J$ smooth, not contained
in the omitted locus, having local points in the boxes
at $S$. Indeed locally choose a hyperplane through a
smooth local point transverse to $X$, then move slightly
by the implicit function theorem. Generic smoothness
of the section follows from Bertini and the finite singular
set. At every prime outside $S$, **uniformly in $J$**, its
primitive reduction cuts out a geometrically integral
cubic. If it is infinity the result is $D$. Otherwise
the section at infinity is a hyperplane section of the
smooth reduction of $D$. Its singular locus is finite
by the Gauss map, so it is geometrically integral by
dimension. The whole reduced section is therefore
geometrically integral too. For sufficiently large
primes we have smooth points in reduction outside $Z$
by [Ghorpade–Lachaud, Theorem 11.1](https://arxiv.org/abs/0808.2169),
since both the singular set and $Z$ have smaller
dimension with bounded degrees. The characteristic-zero
bound on $Z$ spreads, increasing $S$ before choosing $J$.
Lift at each of these primes.

The smooth cubic $Y$ uses $n\ge8$ homogeneous variables.
It has a real point by odd degree. Thus it has a rational
point and finite-place weak approximation by
[the smooth Hasse theorem](smooth-eight.md#theorem).
Apply [projective avoidance](projective-avoidance.md#lemma)
on $Y$ with the closed set $Z\cap J$, of codimension
at least two, and the just constructed local data.
This supplies $P$. We may in particular insist on the
conditions above on $T_P$, and on any additional general
condition on that hyperplane by (1).

## Returning to the lattice

Now $D_P$ has a rational point by the hyperplane hypothesis.
Apply [the affine tangent theorem](affine-tangent.md#theorem).
At every prime where $P$ already lies in the box, including
all of $S$, the local condition holds by
[part 1 of the local lemma](center-poles.md#local-lemma).
At any remaining prime $P$ has a pole with reduction off
$Z$, so [part 2](center-poles.md#two-equations-after-division)
applies. This is where the two divided equations remove
the cost of the newly chosen center. Both cases work with
the very same rational point on $D_P$ as initial point
for weak approximation. There are consequently integral
points in the requested boxes dense on the affine tangent
section at $P$.

Finally one may avoid any prescribed proper closed subset
of the original affine cubic by choosing $P$ outside it.
Then the tangent section is not contained in it since it
contains $P$. This proves density on the original equation.
For the decision apply [the singular prime lemma](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L36-L88)
after transporting the lattice. Alternatively compute the
finite singular set and test its rational points in the
coset, then run the search for a smooth integral point
against the local search for a prime with no smooth point.
The theorem ensures termination on this class. It is not
necessary to recognize the tower condition to run the
decision on the promise stated here.

The finite checks are `python3 -B moving_center.py` and
`python3 -B affine_tangent.py`. The algebraic parts
about moving the center and simple prime cancellation are
proved above and in the linked lemmas.
