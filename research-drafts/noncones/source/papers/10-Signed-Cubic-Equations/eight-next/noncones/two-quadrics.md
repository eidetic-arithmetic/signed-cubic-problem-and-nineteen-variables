# Two quadrics carry a rational point of the moving hyperplane section

## Integral criterion

Let $F$ be a cubic in eight variables over $\mathbf Q$, $G$ its
homogenization with last coordinate $s$, $C=G|_{s=0}$, and put
$$
    X=\{G=0\}\subset\mathbf P^8,\qquad
    D=\{C=0\}\subset\mathbf P^7 .
$$
Assume $D$ smooth, with second fundamental form of rank at least
three **at every geometric point**. This last condition holds for
a general cubic. The conditions on ranks below are ordinary matrix
tests. We give a finite local criterion for integral points that
can work even when

* some rational hyperplane section of $D$ has no local point, so
  a line on $D$ over any tower of degrees two, four or five is
  impossible, and
* an entire integral open at one prime misses all tangent sections
  at infinity and stays inaccessible under arbitrary chains of
  their reflections.

The idea is to keep one point $S$ on the hyperplane section at
infinity as the affine center moves. This imposes a quadric on
the centers. At each step use a line **on this quadric**, tangent
to the cubic at the current center, and take the remaining
intersection. Two steps allow us to enter the otherwise inaccessible
integral open.

Write $L_A(B)=dG_A(B)$ and $[A,B,H]=d^2G_A(B,H)$, a symmetric
trilinear form. For $S\in D$ use the quadratic form and subspace
$$
       q_S(Z)=L_Z(S),\qquad
       K_A=\{Z:L_A(Z)=[A,S,Z]=0\}.
$$
Thus the polarization $q_S(U+Z)-q_S(U)-q_S(Z)$ is $[U,S,Z]$.
Use $s=1$ for affine representatives, $s=0$ for points at infinity.

Fix a full rational lattice coset and any requested additional
finite local opens. Choose a finite set $\mathcal P$ of primes
including $2,3$, all model, denominator, lattice and approximation
exceptions and all exceptions to the smoothness and rank conditions
on $D$ in reduction. Such a set is computable by polynomial
elimination. Off $\mathcal P$ the local request is ordinary integrality.

First let $V\in D(\mathbf Q)$ be given. At each prime in
$\mathcal P$ and at the real place ask for a tuple
$$
               S\in D,\qquad E,P\in X,\qquad s(E)=s(P)=1
$$
over the corresponding local field. At finite places require $P$
in the prescribed open, including the lattice conditions.
Impose the following equations and open conditions at these places
and at the real place.

1. $L_V(S)=0$ and $L_S(V)\ne0$.
2. For each of $(A,B)=(V,E),(E,P)$ require
   $$
        B\in K_A,\qquad q_S(B)=0,\qquad L_B(A)\ne0.
   $$
   The defining rows of $K_A$ are independent, $q_S|_{K_A}$ has
   rank at least five and $B$ is a smooth point of its zero quadric.
3. In the seven-space $T_P=\{s=L_P=0\}$ require $C|_{T_P}$
   smooth projectively and $L_Z(P)$ of rank at least five as
   a quadratic form in $Z\in T_P$.

**If these finite tests pass there are integral points in the
required opens.** In fact they are dense on an affine tangent
section at a rational center. They are Zariski dense on the whole
affine equation if, at just one of these places, the nine equations
$$
 \begin{gathered}
  G(S)=L_V(S)=0,\qquad G(E)=L_V(E)=L_E(S)=[V,S,E]=0,\\
                    L_E(P)=L_P(S)=[E,S,P]=0
 \end{gathered}                                                   \tag{1}
$$
have independent differentials with respect to $S,E$, holding
$V,P$ fixed. Take $S$ in its hyperplane at infinity and $E$ in
its affine chart. For $S$ one may take a projective chart or
keep the radial variable. The extra hypothesis is also a finite
test. As usual local boxes are specified by rational congruences.
These are sufficient tests, with no negative conclusion from failure.

The given $V$ can instead vary locally in this test. In that
version ask for tuples at all the listed finite primes and a real
tuple with $V$ in **each** connected component of $D(\mathbf R)$.
For the rank condition for density, one finite place suffices,
or impose it for the real tuples in each component.

## Proof

First fix rational $V$. Every step will approximate the prescribed
local data. To choose rational $S$, take a rational point $Y$ in
the linear space $\{s=L_V=0\}$ near each desired $S$ and replace
it by
$$
                       Y-\frac{G(Y)}{L_Y(V)}V .                 \tag{2}
$$
This is on $D$ by the cubic expansion, and retains the tangent
condition. At each desired $S$ this operation is regular and fixes
$S$. Thus the approximation follows by ordinary weak approximation
on a vector space. The same construction works with a nearby
$V$ varying on $D$, since its tangent row at infinity stays nonzero.

Suppose $A\in X(\mathbf Q)$ and $q_S(A)=0$, initially $A=V$.
The equations defining $K_A$ have constant rank two around the
prescribed tuple. Their subspaces therefore vary continuously in
local coordinates. On these subspaces the quadrics have smooth
points near the desired $B$ for all sufficiently close earlier
choices, by the implicit function theorem. For the resulting
rational $A,S$, the rank is at least five. Thus at **every unlisted
finite place**, regardless of reduction or denominators of $A,S$,
the quadric has a smooth point by isotropy on a nonsingular part
of dimension five. Use [Hasse–Minkowski and the local rank bound](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
on that part or on the entire nonsingular quotient. We have
isotropy over the real field and all listed fields by the chosen
smooth points. This gives a smooth rational point. Projection
from it gives weak approximation at the desired smooth points,
also for a singular quadric, since smooth local opens are Zariski
dense and the rank is at least five.

Choose rational $Y\in K_A$ on $q_S=0$ near all the local targets
$B$. The whole line $AY$ is on $q_S=0$, since $[A,S,Y]=0$.
On $G=0$ the residual point is
$$
                       B'=Y-\frac{G(Y)}{L_Y(A)}A .             \tag{3}
$$
This follows from $G(A)=L_A(Y)=0$. Normalize to $s(B')=1$.
Equation (3) is regular and fixes $B$ at the local requests,
and $B'$ is still on $q_S=0$. Apply this construction first
to obtain $E$ and then to obtain $P$. This proves simultaneous
approximation of the tuples for fixed $V$.

For the version with varying $V$, the local conditions persist
near each chosen $V$ by (2), (3) and the smoothness just used.
The variety $D$ has local points elsewhere too, by smooth reduction
and Chevalley–Warning. Use the
[octonary Hasse theorem](../cones.md#theorem-2) and
[finite approximation](../../../../research/cubic-norm-strips/finite-seven.md#theorem)
to choose $V$ rational satisfying the finite requests. Its real
component contains an allowed open by hypothesis. Move into that
open preserving the finite requests by
[the two-chord argument](../../../../research/cubic-norm-strips/moving.md#moving-a-rational-direction-at-the-real-place).
This reduces to the fixed case.

Now $S$ is rational on the smooth $C|_{T_P}=0$ by $q_S(P)=0$.
At every prime where $P$ is already in the requested open, use
[part 1 of the local lemma](../../../../research/cubic-norm-strips/center-poles.md#local-lemma).
All remaining primes are good and $P$ has a pole. The rank hypothesis
on $D$ in reduction gives the hypotheses of
[the two divided equations](../../../../research/cubic-norm-strips/center-poles.md#two-equations-after-division)
at every pole order. Hence
[the affine tangent theorem](../../../../research/cubic-norm-strips/affine-tangent.md#theorem)
gives integral points in the opens, dense on the affine tangent section
at $P$. Its use of the rational point on the section at infinity
is exactly what the two quadrics supply.

Finally if (1) has the indicated rank, the local image of $P$ with
$V$ fixed contains an open of the smooth affine equation. This follows
by the implicit function theorem on (1) as $P$ moves on $G=0$.
The open is Zariski dense, since $G$ is geometrically integral by
its smooth leading form. Thus before approximation we can require
$P$ to avoid any fixed proper closed subset. The property persists
under the other approximations. The final affine tangent section
contains $P$, so its dense integral points also avoid the subset.
This proves the density assertion.


## An open family inaccessible from infinity

Here is a family which allows all the open conditions, including
the rank in (1). We use a preliminary rational tuple to prove the
nonemptiness of the local opens. After that **all lower coefficients
may move independently** in sufficiently small neighborhoods at
a fixed finite list of primes and at infinity. The rational tuple
need not survive.

Put $p=5$ and take the cubic norm $N(a,b,c)$ in the basis
$1,\theta,\theta^2$ for $\theta^3+\theta+1=0$. The polynomial is
irreducible modulo five and $N(w,b,0)=w^3+w b^2-b^3$.
Use eight coordinates $t,b,w,x_0,x_1,x_2,c,z$. Call the last
five the outside coordinates. For $i=2,3$ let $R_i$ be an integral
form of degree $i$ with every monomial involving an outside coordinate.
Start with
$$
\begin{split}
 C_0 &= t^2 w+p t b^2+N(x_0,x_1,x_2)
             +pN(w,b,c)+p^2z^3+p^3 R_3 ,\\
 Q &= -t^2-2p w^2+p b^2+p R_2,\qquad L=w+t-b,\\
 G &= p C_0+sQ+s^2L .
\end{split}                                                       \tag{4}
$$
Thus $C=p C_0$. For general $R_2,R_3$ the indicated tuple works
simultaneously at every place,
$$
    V=e_t,\qquad S=e_t+e_b,\qquad
    E=e_s+p^{-1}e_w,\qquad P=e_s .                              \tag{5}
$$
Indeed all the required equalities follow by restriction to the
$t,b,w,s$ coordinates. The three nonvanishings
$L_S(V),L_E(V),L_P(E)$ are $p^2,1,1/p$ respectively.
The [exact rank check](check_two_quadrics.py) exhibits coefficients
giving both quadric rank conditions, smoothness at the indicated
points, rank at least five for the quadratic term on $T_P$ and
rank nine in (1). Thus these are simultaneous nonempty open
conditions. Here is the geometric verification for the other
conditions.

Outside the plane of $t,b,w$ the varying cubics supply arbitrary
two-jets in a projective chart, using multiples of a nonvanishing
outside coordinate by all quadrics. Smoothness is generic by
Bertini. At a smooth point of a cubic in $\mathbf P^7$ the
second form is on a six-space. With one-jet fixed, rank at most
two therefore costs ten conditions, beyond the condition of being
on the cubic. The point varies in only seven dimensions.
On the plane the base locus is a curve. Normal first derivatives
can vary freely at each point there, so the general cubic is smooth
there as well. Its tangent space in the chart contains at least
four independent purely outside directions. After fixing the
first derivatives the second derivatives there are still arbitrary,
by products of two outside coordinates and a linear form nonzero
at the point. Rank at most two on four directions costs three
conditions, more than the dimension of the curve. This proves
the global rank hypothesis. These codimensions follow by specifying
the kernel of a symmetric matrix and the induced nonsingular form
on the quotient.

For $T_P$ the hyperplane is $L=0$ at infinity. On the plane it
cuts a line on which $C_0$ is not identically zero, as seen at
$(t,b,w)=(0,1,1)$ where the value is $p$. There are only finitely
many base points on the line and we can vary the five outside
first derivatives there freely. Bertini away from the line now
proves smoothness of the section. Since integral coefficient
tuples are Zariski dense, the requisite choices in (4) exist.

At five, every primitive local zero of $C$ has $t$ a unit.
Otherwise reduction modulo $p$ forces all $x_i$ divisible by $p$.
Reduction modulo $p^2$ then forces $w,b,c$ divisible by $p$.
Reduction modulo $p^3$ forces $z$ divisible by $p$. These
implications use the field norm in the residue field and contradict
primitivity. Thus the hyperplane $t=0$ has no local point.
This remains true on a five-adic open of hyperplanes by compactness,
so the hypothesis that general rational hyperplanes have rational
points fails. A line on $D$ over a tower of degrees two, four or
five would meet $t=0$ over that tower, giving a rational point by
[degree descent](../../../../research/cubic-norm-strips/degree-five.md#theorem)
and the smaller steps in
[the moving-center theorem](../../../../research/cubic-norm-strips/moving-center.md#integral-decision-theorem).
In particular no such tower line can exist.

For every primitive local direction $a$ of $C=0$, the value
$Q(a)$ is a unit. Consequently every integral input $R$ has
$dC_a(R)+Q(a)$ a unit, so lies on no tangent section at infinity.
Moreover all reflections in these directions preserve the
integral set in both directions by
[the unit obstruction](../../../../research/cubic-norm-strips/trapped.md#the-obstruction).
The intermediate point $E$ of (5) has a pole there. The second
quadric step lands at the integral point $P$, despite this obstruction.

Fix one such leading form and $\mathcal P$ for the ordinary lattice.
At each of the specified finite places and at infinity
the tuple conditions persist under small changes of the coefficients.
Indeed $P$ is a smooth affine point, and the rank nine in (1)
allows one to lift after solving for a nearby $P$. The rank and
smoothness conditions are open. At five one can keep $Q$ unchanged
modulo five, retaining the obstruction.

More explicitly, choose an arbitrarily large positive integer
$M$ congruent to one to high precision at $\mathcal P$. For
$$
             F'=p C_0+Q'+L'+c'
$$
let $Q',L',c'$ have integral coefficients congruent to $Q,L,0$
to those precisions. At infinity require $(Q'/M,L'/M^2,c'/M^3)$
in the fixed real neighborhood of $(Q,L,0)$. Then the projective
change scaling the eight affine coordinates by $M$, followed by
division by $M^3$, gives the real tuple. It fixes $V$ projectively.
There are independently growing intervals in every lower coefficient.
There are no good-prime conditions on those coefficients. The
criterion gives dense integral points throughout the family.

The construction requires local directions of $D$ and compatible
tuples. In particular a missing local point on $D$ itself prevents
this method. The [trace-zero norm theorem](trace-norm.md#integral-theorem)
treats a different case where even this first local condition can fail.
