# The fourth cubic and all 27 lines

## Theorem

The [seven-variable reduction](hesse-seven.md#reduction-theorem)
always permits a section with the following further properties
over the number field of the section.

* The group on the 27 lines is **$S_3^3$ of order 216**,
  acting as specified below. This holds even over the field
  with cube roots of unity adjoined. The three triples for
  the lines differ from the three in the prime conditions.
  In fact all **four** triples have independent cyclic parts.
* Over **every** finite extension of degree prime to three
  the three orbits of the subgroup of order 27 each have nine
  lines. The rational Picard rank stays one. In particular no
  such extension provides even an invariant nonempty collection
  of pairwise skew lines, or a conic bundle on this model.
* [The Brauer group calculation](hesse-brauer.md#theorem)
  gives only constant classes over the field of the section.
  It also gives the precise quadratic character controlling
  when an extra class appears.

This holds for the chosen sections of **each** smooth
seven-variable cubic over a number field with points in
all completions. We use a new consequence of the
[quadric matching lemma](quadric-matches.md#lemma)
to show that the new cubic stays irreducible.
In particular it is enough for this dimension to prove
the Hasse principle for the indicated Hesse surfaces with
this **full** line action.

## The calculation on one surface

Start with the smooth twisted Hesse surface
$$
       aX^3+bY^3+3mXY+G=0,\qquad D=abG,\quad \Delta=D+m^3
$$
with $m$ linear and $G$ cubic on a plane of vectors.
Assume $m\ne0$, $D,\Delta$ separable with no common root.
Take $w=m$, translate the other coordinate $u$ and put
$$
        \Delta=c(u^3+p u w^2+q w^3),\qquad
        h(t)=t^3+p t+q,\qquad d=-4p^3-27q^2 .
$$
Here $c\ne0$ by the condition at $w=0$.
Over the splitting field use
$$
       x_i=w+\rho_i X+\sigma_i Y,\quad
       \rho_i^3=-a^2 b,\quad \rho_i\sigma_i=ab
$$
for the three distinct choices. The linear functions
$x_i$ are permuted precisely as the roots of
$f=aX^3+bY^3$. Indeed they are normalized by their $w$
coefficient and on $u=w=0$ cut out those roots. The equations
in the five new coordinates are
$$
            \sum x_i=3w,\qquad \prod x_i=\Delta .             \tag{1}
$$
This follows by expanding the product and the coordinate
change has full rank by the three Fourier characters.

Write $r_j$ for the three roots of $h$. The new polynomial is
$$
                J(t)=h(t)+c\,d/27,\qquad
       \operatorname{disc}J
         =-\frac{c^2}{27}d\,\operatorname{disc}(h-1/c).         \tag{2}
$$
For any of its three distinct roots $s$ put
$$
                 l_j(s)=3(s-r_j)/h'(r_j).
$$
Then $\sum l_j(s)=0$, $-\sum r_j l_j(s)=3$,
$\prod l_j(s)=-27h(s)/d=c$. This proves the formulas
for the lines, with $\pi$ any permutation.
$$
\begin{aligned}
 A_{ij}&:\quad x_i=0,\quad u=r_j w,\\
 B_{s,\pi}&:\quad x_i=l_{\pi(i)}(s)(u-r_{\pi(i)}w)
                      \qquad(i=0,1,2).
\end{aligned}                                                    \tag{3}
$$
Conversely a line where $u,w$ are independent must have
the second form by unique factorization. The two linear
constraints on the three multipliers give precisely the
displayed affine line of multipliers, and then their product
imposes $J(s)=0$. If $u,w$ are dependent, the line lies in
a plane with this direction fixed. For nonzero value of
$\Delta$ in that direction such a line would give three
linear functions with product a nonzero cube of a fixed
linear function, forcing a point. Thus one of the first
nine lines results. The base $u=w=0$ meets the surface
only in three points. This proves completeness without a
line-count hypothesis.

Index all three triples by $\mathbb F_3$. A triple of
permutations $(\alpha,\beta,\tau)$ of the roots of
$f,h,J$ acts by
$$
 A_{ij}\mapsto A_{\alpha i,\beta j},\qquad
 B_{s,\pi}\mapsto B_{\tau s,\beta\pi\alpha^{-1}}.               \tag{4}
$$
In particular the action is faithful. The translation
subgroup acts transitively on the $A$ array and on each
set of nine $B$ lines of a given parity.

## Two incidences

The following checks will also be used for the Picard group.
Two different $A$ lines meet exactly in a common row or column.
An $A_{ij}$ meets $B_{s,\pi}$ exactly if $\pi(i)=j$.
Two different $B$ lines of opposite parities meet exactly
if their $s$ agree. Two different $B$ lines of equal parity
meet exactly if **both** their $s$ and their permutations differ.

Indeed take the first permutation to be the identity by
relabeling the $x_i$. Subtract the linear expressions for
$x_i$ for the two lines with parameters $s,t$. The first
two differences suffice since the sum is zero. Their
determinant times $\prod_{i<j}(r_j-r_i)/9$ is respectively
$$
        (s-t)^2,\qquad s^2+st+t^2+p,\qquad
                     (s-t)(s+t+r_i)
$$
for identity, three-cycle and transposition fixing $i$,
by direct expansion. If $s\ne t$ the last factor cannot
vanish since the third root of $J$ would be $r_i$ and
$cd\ne0$. At $s=t$ the middle expression is $J'(s)$.

## The extra irreducibility

We work first over an algebraically closed constant field of
characteristic zero. In [the matching argument](quadric-matches.md#a-pencil-of-lines)
we can strengthen the nonsquare conclusion to **group $S_3$**
on the roots of $R|_L$ on every component dominating the
reflection parameter $[b]$.

Indeed first work over the flag $([u],L)$ of a point on
a line of the smooth three-dimensional quadric $Q$.
Marking a root of $R|_L$ gives an irreducible cover.
One chooses a point of the smooth irreducible intersection
$S$ with $R=0$, then a line on $Q$ through that point
(a smooth conic of choices), then a point on that line.
The discriminant has order one over the ordinary tangencies,
where the inertia of the splitting field is a transposition.

The second line is chosen by matching $j=g^2/p^3$,
using the notation of the cited argument. Over the general
$[u]$ the degree-twelve map has an **entire unramified fiber**
at $-4/(27 R(u))$. This is exactly the tangency value.
Consequently even the normal closure of the choice of a
second matched line is unramified at a generic such
tangency of the first line. To see this, base change the
degree-twelve map by itself. All twelve choices extend
étale over the corresponding discrete valuation ring, so
their splitting field is unramified there. The relative
shift and scale are rational in the choices.
An intersection with the $S_3$ splitting field of $R|_L$
would be a normal subextension in which a transposition
is trivial, hence is the ground field. Here the flag has
general $[u]$ on every relevant component, and the first
line is general in the pencil, by
[the dimension bounds](quadric-matches.md#conclusion).
This proves the strengthening.

Use now the [second degeneration](independent-hesse.md#going-to-infinity-in-the-normalizations)
with $d_{\rm vec}=t b$ and parameter $1/t$. There
$\Delta=16a^2 R(z)$ has leading order $t^8$,
while $m=2p_{\rm lin}$ has leading order $t^3$ with
leading form proportional to $B(b,z)$, nonzero on the
line as a linear functional. Also $R$ at the zero of
that functional is nonzero since the marked $[u]$ is
general. The leading triple of $\Delta$ thus has group
$S_3$ over the residue field just considered.

If $J$ had a root over the generic section field, over
this Laurent field we would have equivariant multiples
$L_i$ of the three linear factors of $\Delta$ satisfying
$$
                        \sum L_i=3m,\qquad \prod L_i=\Delta .
$$
These equations are intrinsic under a coordinate change
on the binary plane. The three factor directions split
over an unramified extension with transitive residue action
by the preceding paragraph and simple lifting. In a lifted
basis of the line all three linear forms $L_i$ must therefore
have the **same integral valuation**, defined as the minimum
of their two coefficient valuations. Gauss's lemma makes
the valuation of their product divisible by three, whereas
$-8$ is not. Equivalently one may rescale $\Delta$ by any
cube without changing this obstruction. The specialization
of function fields used here is dominant by the same
[marked-line calculation](independent-hesse.md#going-to-infinity-in-the-normalizations).
This proves irreducibility. The argument also works when
the new axes require adjoining a square root since an
extension of degree two cannot split the irreducible cubic.

## Specialization

By [independence of the original three triples](independent-hesse.md#theorem)
and (2), the four sign characters over the geometric
function field are distinct, all nonzero. Each projection
has group $S_3$. Over the joint signs the subgroup of
$\mathbb F_3^4$ projects nontrivially to each factor by
taking commutators. It contains each coordinate since
the four conjugation characters are different. Explicitly
average against any one character on the sign group
in characteristic three. In particular the three factors
$f,h,J$ have full product group since their signs are
independent.

Include all four orderings in the
[Hilbert specialization](hesse-seven.md#choosing-the-section),
including the constants with cube roots of unity as before.
The geometric group already supplies the asserted cyclic
parts and the order 216 on the lines, so they persist.
The degree-sixteen section, the local points and the
tower for descending a first point are unchanged.
Over any further extension of degree prime to three
the subgroup acting on the lines has index prime to
three and still contains the unique Sylow three-subgroup.

Run `python3 -B hesse_lines.py` for (2), the
identities of the factors, the six determinants,
the 216 actions and the Picard intersection computation.
