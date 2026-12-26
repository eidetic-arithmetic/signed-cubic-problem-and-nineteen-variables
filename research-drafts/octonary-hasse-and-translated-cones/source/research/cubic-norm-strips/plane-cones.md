# Affine planes with a vanishing determinant

## Theorem

Let $F$ be a rational cubic in $n\ge4$ active
variables containing the rational affine plane
$x=0$, with $x$ a tuple of length $m=n-2$
and $y$ a pair. Use the
[projection](plane-reduction.md#reduction-theorem)
$$
 \begin{aligned}
    x&=h v,\qquad G_v=F(y,hv)/h=T(v)[y,h]+2b^t(y,h)+c,\\
    T&=\begin{pmatrix}A&B\\B^t&C\end{pmatrix},
       \qquad b=\binom{l}{J},\qquad M=\begin{pmatrix}T&b\\b^t&c\end{pmatrix},\\
    f&=\det A,\qquad d=\det T,\qquad H=\det M .
 \end{aligned}
$$
The degrees in $v$ of $A,l,c$ are one, of $B,J$
two and of $C$ three. Thus $f,d,H$ have degrees
two, five and six when nonzero.

If **either $d$ or $H$ is identically zero**,
integer solubility is decidable on every full
rational lattice coset. In particular the decision
holds for **every translated cone whose projective
base contains a rational line**, with no smoothness
condition. For this last assertion choose the plane
through the vertex in the directions of the line,
so that $b=c=0$.

Use [the four-variable result](two-losses.md#decision-theorem)
if $m=2$. For $m\ge3$ the proof will allow a
positive-dimensional singular locus. A vertex
on a moving ternary cone can depend nonlinearly
on the base, with a pole.

## Reductions and the finite test

Use [the factor and lattice decisions](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L1-L34).
Assume geometric integrality and no
[linear factor of the top](linear-five.md#decision-theorem).
If the system $A$ has a common rational null vector,
use it as an active [linear variable](status.md#one-linear-variable).
In five variables the one possible exception has a
definite coefficient of rank four, impossible since
the quadratic part of the coefficient vanishes on
the other plane direction. This test is effective
on the projective line. Thus $f$ is nonzero and
either squarefree or $A=s q$ with $q$ nonsingular
nonsplit binary and $s$ linear. Indeed all singular
binary forms in a linear system of rank at most
one are proportional. A repeated factor of $f$
is rational linear. Generic rank one there would
give a rational common null vector by differentiating
the determinant at a rational point. Moreover if
$A$ has span at least two there is no common
**geometric** zero, since two independent rational
binary forms cannot vanish at two conjugate points.

Use the [singular component check](affine-three.md#the-termination-rule-at-a-singular-line)
and [formal arc argument](moving-symbols.md#approaching-points-outside-the-open).
A general point of our plane is smooth since $A$
is nonzero. Check isolated singular points directly.
When $d\ne0$ we may require $h=1,\ v=x=w$ with
$f(w)d(w)\ne0$, with nonzero gradient in $(y,h)$
and with any further dense parameter opens below.
On a general $x$ the affine binary equation in $y$
has smooth geometric points, even at zero centered
level. Thus we have a dense smooth open, and the
solution varies with the slope by local submersion.
The same applies with $J(w)\ne0$ in the linear case
after the shear below.

Fix a general rational $v_0$ off the finitely
many required divisors, and take
$$
                         v=Xv_0+Yw .
$$
A general line through $[v_0]$ cuts each reduced
divisor transversally at general points as in
[the line argument](affine-three.md#a-line-of-directions).
For each specified root $r$ in $X/Y$ of a divisor
on this line assign a square class $\delta_r$
over its field over $\mathbb Q(w)$. Use one root
per orbit. The finite test requires one sign per
orbit with product one over the places, where at
each place the sign is
$$
                 \prod_{r\text{ factors}}(-r,\delta_r)         \tag{1}
$$
over the local field factors. At the initial
finite places require actual points in the
indicated open and lattice. At infinity use a
real point of this open. Allow extra finite
places with integral points to correct the signs,
using the identity choice elsewhere. The exact
finite computation, including these extra choices,
is [the moving symbol lemma](moving-symbols.md#the-lemma).
It also proves necessity, by the preceding checks.
In particular this requirement on a product does
not impose splitting at individual divisors
of a putative solution.

After a positive test specialize $w$ close to
the resulting finite list of choices and the real
choice, preserving each irreducibility by
[the birational substitution in Hilbert irreducibility](conic-pole.md#zero-h).
At these places use $[X:Y]=[0:1]$ as the local
slope, with arbitrarily small open variations.
At every new bad prime of the specialized line
use $[1:0]$ instead. The signs there are trivial
since $X-rY=1$. Include from the start all the
exceptions of the fixed $v_0$ for the local
solubility assertions used at such primes.

When there are at most four geometric labels use
[quartic support with real approximation](factor-ratio.md#choosing-a-pair).
Keep the good open, including an indefinite
real ternary if $d\ne0$ and $H$ vanishes.
Such a ternary is automatic at a nonvertex
real solution of the cone. The test ensures
splitting of each label at **all** new prime
divisors of the corresponding factor off the
chosen list. The omitted place in that construction
splits all the labels. Use a global primitive
integral representative for $(X,Y)$, absorbing
scaling by a change in $h$. At old places the
lattice condition is on $(y,hv)$, hence does
not depend on this scaling. At good primes the
two columns $v_0,w$ are integral independent
in reduction and $v$ is primitive.

## The linear case

If $d=0$ identically then $A^{-1}B$ is polynomial
by the rank-one adjugate at simple factors of $f$,
since $B^t A^{-1}B=C$. If $A=s q$, use anisotropy
of the dual form on $s=0$ to get the same conclusion.
Shear $y$ by the resulting linear functions of
$x$, removing $B,C$. In particular $A=s q$
would give an excluded linear top factor. If
also $J=0$, use the [linear-variable decision](status.md#one-linear-variable)
since the coefficients of the normal variables
are independent by activity. Thus take $J\ne0$.

On a general line label only roots of $J$.
At each such root $A$ is nonzero. For rank at
least three of $M$ no label is needed, since
the residual affine quadric has a smooth point
over all large residue fields. For rank two
take minus the determinant of the binary quotient
of $M$. Splitting gives a smooth affine point
on a pair of distinct planes, as in
[the rank test](plane-reduction.md#the-finite-choice-of-signs).
Both assertions apply in every order of the
root difference by smooth lifting.

There are two possibilities if $M$ has rank one
generically on a component $D$ of $J=0$.
Necessarily $D$ divides $f$.

* For a rational linear factor, the restriction
  of $F$ to $D(x)=0$ is a linear function of $x$
  times the square of one rational affine linear
  function of $y$. Indeed the linear symmetric
  matrix on $(y,1)$ there has rank at most one
  identically, hence is a multiple of a fixed
  square. Its $y$ part is nonzero. This gives
  a rational affine space of dimension $m\ge3$,
  so use [the three-space decision](affine-three.md#decision-theorem).
* Otherwise $J$ is proportional to the irreducible
  quadratic $f$. The rank condition gives
  $f\mid\operatorname{adj}(A)l$. Translate $y$ by
  the constant $A^{-1}l$, after which $l=0$ and
  $f\mid c$, hence $c=0$. Then $y=h=0$ solves
  every divided equation at good primes. No
  labels are needed, since on the chosen open
  the derivative $2J$ is nonzero.

At good primes away from $J$ solve for $h$
directly, including on the fixed $v_0$.
After the slope is chosen take $y$ by CRT
near the local points at the listed primes
and all divisors of $2J(v)$, integral elsewhere.
Solve for $h$. There are only the fixed finitely
many denominators of this division. This proves
the linear case.

## A quintic with a repeated factor

Suppose $d\ne0$ and $H=0$ identically. Centering
at $-T^{-1}b$ gives a homogeneous ternary. Suppose
first $d$ has a repeated factor. Its **reduced**
degree is at most four, so we can take one label
at each distinct root on the line. At good primes
away from $d$ the center is integral and the
unimodular ternary is isotropic with nonzero
integral null vectors. This also works at $v_0$.

At a root of $d$ the generic rank of $T$ is
at least one. Otherwise $A=s q$ there with
$s=0$ and both $B,C$ divisible by $s$, an
excluded linear top factor. At rank two use
minus the determinant of the binary quotient.
Split the unit binary block, completing the
square in it integrally. When its label splits
it represents every integral level, with a
nonzero derivative over the local field. Fix
the remaining variable at any integral value.
This works even with a pole in the full center.

At rank one there is a nonzero first derivative
of $T$ on its kernel. For a simple zero of $f$
use the kernel of $A$. If $A=s q$ at $s=0$,
rank one requires $B=0,\ C\ne0$ there, and
the derivative is a nonzero multiple of $q$.
Hence over the local ring of the root, with
$u=X/Y-r$, diagonalize to
$$
                      \langle a,u b_1,u^k e\rangle ,
                 \qquad k\ge1,                                \tag{2}
$$
where $a,b_1,e$ are units. Use elimination by
the first unit and then a unit after division
of the remaining block by $u$. All entries
are rational functions regular near the root,
and give unit-preserving changes at the good
primes under consideration.

If the affine row survives on the kernel
there is a smooth linear solution in reduction.
Otherwise complete in the first two entries of
(2) integrally. The equation becomes
$$
             a y_1^2+u b_1 y_2^2+u^k e(z-z_0)^2=0 .
$$
Indeed $H=0$. Because the constant term after
the first two completions is regular, $z_0$
has pole order at most $\lfloor k/2\rfloor$.
For even $k$ label by $-e/a$ at the root,
and for odd $k$ by $-e/b_1$. After splitting,
the unit ratio at the actual parameter is also
a square. Choose $z$ integral distinct from
$z_0$, set the unused $y_i$ to zero and the
other to
$$
          \sqrt{\text{corresponding unit ratio}}\,
                    u^{\lfloor k/2\rfloor}(z-z_0).
$$
This is integral and nonvertex for **all** positive
orders of $u$. All assertions exclude only the
finite exceptions of the specialized line.

Having selected the slope, use Hasse–Minkowski
and approximation on the centered rational cone,
retaining the specified nonvertex solutions
including at all denominators of the center.
Scale close to one at these finitely many primes
to clear any remaining denominators. This is
[the homogeneous approximation step](affine-three.md#the-final-quadric).

## Five distinct roots

Finally let $d$ be squarefree and $H=0$.
Now $T^{-1}b$ is polynomial by the rank-one
adjugate on every component of $d$, exactly as
in [the translation argument](affine-plane.md#the-two-determinants).
Its degrees are $0,0,-1$. Translate by constants
on the plane so $b=c=0$. If $A=s q$, the original
plane in the projective closure contains the
singular conic $q[y]=0$ in coordinates $(y,t)$,
where $t$ homogenizes. Apply
[the singular conic decision](conic-pole.md#theorem).

Otherwise $A$ has no geometric common zero.
Choose $v_0$ with nonsingular $A$ and take the
general line as above. Then $A(v_0),A(w)$ have
no common geometric zero by avoiding the finitely
many zeros of the first. The section in the
coordinates $y,x\in\langle v_0,w\rangle$ (that is,
$y$ free and $x$ in this span) is a smooth cubic
surface with a line. Along the line this follows
from the binary system. Off the line a singularity
would give a kernel of $T$ with vanishing derivative
there, impossible by simplicity of the five roots.

Use (1) with all five labels given by minus the
determinant of the binary quotient of $T$.
Specialize as above. At new bad places use the
fixed $v_0$ and its nonvertex ternary solutions.
The five individual products are one, so in
particular all relations in
[the five-conic test](quintic-chord.md#the-test)
hold. Use that theorem **instead of quartic
support** to obtain rational points of the
surface in the chosen neighborhoods. To apply
the formula for the test in the coordinates
$X,Y$, lift each direction to its conic with the
desired scale, absorbing any scalar in $h$.
Finally choose rational scales close to the
required affine scales and clear all further
denominators as on [a translated cone](quintic-chord.md#the-lattice-decision).
This finishes the proof.

[The verification](plane_cones.py) checks the
moving vertex in $s y_1^2+t y_2^2+u(t+1)^2$,
both parities in (2) for 1,056 choices, and
a section with five distinct roots.
