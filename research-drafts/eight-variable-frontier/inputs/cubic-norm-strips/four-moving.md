# Integral levels of a smooth quaternary cubic form

## Theorem

Let $C$ be an integral quaternary cubic form defining a smooth
surface $D\subset\mathbb P^3$ and let $k\in\mathbb Z\setminus\{0\}$.
Suppose $v\in D(\mathbb Q)$ and put $H_v=\ker dC_v$. Assume

* the real component of $v$ contains a point with indefinite
  second fundamental form, for example it contains a real line,
* $C=k$ on $H_v$ has integral local solutions at all finite primes.

Then $C=k$ has **Zariski dense integer solutions**. They can
approximate any finite list of the indicated local solutions.
One may also take a full lattice coset throughout, including
in the hypothesis. Both hypotheses are effectively testable.
No rational line on $D$ is required.

The [moving-tangent theorem](moving.md#theorem) for five or more
variables used a positive-dimensional variety of lines through a
boundary point. In four variables the directions of those lines
give a finite set. Here we use the [binary theorem](binary-decision.md#theorem)
and produce a nonsquare tangent discriminant by moving the
direction. The restriction to levels of forms matters. Arbitrary
quadratic and linear terms can shift the critical value of the
binary coefficient.

## Finite local control

At a primitive direction $a$ put the tangent lattice in a basis
ending with $a$. On it

$$
                       C=h q_a(x,y)+P_a(x,y).
$$

Here $q_a$ represents the second fundamental form up to a scalar.
Euler's identity on the hyperplane shows that every local point
of level $k\ne0$ is smooth over the local field. Hence the required
local conditions persist on moving $a$ near $v$ at finitely many
places. If $q_v\ne0$, unrestricted local solubility at $v$ need
only be checked at primes of its content. Elsewhere $q_v$ takes
a unit value, by testing the two basis vectors and their sum.
Include the coset primes when applicable.

For the movement we need a uniform assertion in $a$. Outside
the primes of $6k$, bad reduction of $D$ and the lattice, reduce
any primitive local direction. If $q_a$ remains nonzero the
same unit argument works. If $q_a=0$ in the reduction the tangent
section is a cone on the binary cubic $P_a$. This cubic is
squarefree since otherwise the projective tangent section would
be singular along a line, whereas the Gauss morphism is finite.
Thus $P_a(x,y)=kT^3$ is a smooth plane cubic in the residue field.
For $p+1-2\sqrt p>3$ it has a point off $T=0$ and hence a smooth
lift. This handles all sufficiently large primes **uniformly**,
including when $q_v$ vanishes identically over $\mathbb Q$.
Use local quantifier elimination at the remaining primes.

## A nonsquare in every required neighborhood

Write $\Delta$ for the discriminant square class of the binary
second fundamental form on $D$. A change of basis and scaling
alter the determinant by a square. We first exhibit a simple
geometric branch of this square class.

The parabolic divisor is the restriction of the determinant of
the ambient Hessian matrix. Indeed in a frame consisting of the
radius, two tangent vectors modulo the radius, and a transverse
vector, the determinant is minus the tangent block determinant
times the square of a nonzero entry. The radial identity is
$\operatorname{Hess}_C(a)a=2\nabla C(a)$. The determinant is
not identically zero because the finite Gauss map in
characteristic zero is generically separable onto its image.
Its zero divisor is nonempty, being a section of $\mathcal O_D(4)$.

There are finitely many geometric lines on the smooth cubic
surface, also by the Grassmannian differential computation in
[the line argument](moving.md#the-lines-through-a-general-point-of-the-boundary)
with $N=3$. No line is contained in the parabolic divisor. Along
a line its tangent direction is isotropic, hence at degeneracy
it is in the radical of the binary form. If the entire line were
parabolic the Gauss map on the line would have zero differential
everywhere, impossible by finiteness. The locus of rank zero of
the form is likewise finite.

Take a parabolic point off all lines and of rank one. For a lift
$w$ of the radical direction there, $C(w)\ne0$, since otherwise
the line through this point in direction $w$ would lie on $D$.
In a local tangent frame differentiate the Hessian entry on
$w,w$ along $w$. The frame derivatives contribute zero.
Indeed the derivative $w'$ of the lift is tangent since
$dC(w')=-\operatorname{Hess}_C(w,w)=0$ and $w$ is radical
on the tangent space. The remaining derivative is $6C(w)$.
The other diagonal entry in a diagonalizing frame is nonzero,
so the determinant has a simple zero.

By the [real movement lemma](moving.md#moving-a-rational-direction-at-the-real-place)
choose a rational $x$ in the required finite neighborhoods and
in the indefinite real open. We now retain both the real open
and those finite neighborhoods. Let $\phi$ be a dominant rational
parametrization of $D$, smooth over a nonempty geometric open
of its source with image containing an open $U$. For a general
rational parameter $s_0$ put $a=\phi(s_0)$ and
$y=\tau_a(x)$, where $\tau$ denotes the third point of a chord.
Then $\psi(s)=\tau_y(\phi(s))$ passes through $x$ at $s_0$.

We can choose $s_0$ so that $\Delta\circ\psi$ has a simple zero
in a local frame. Fix a geometric simple parabolic point $b$
as above. For general $y$, $\tau_y(b)$ belongs to $U$ and the
chord is transverse since $y\mapsto\tau_b(y)$ is birational.
Such $y$ occur for general $s_0$ since $a\mapsto\tau_x(a)$ is
also birational. At a smooth preimage of $\tau_y(b)$ the map
$\psi$ is submersive and takes value $b$. This proves the claim.

For completeness, choose these geometric witnesses over a number
field. Take one more sufficiently large prime splitting completely
there, outside the fixed list. At the simple zero the local
determinant and a nonzero derivative have good reduction. By
moving a parameter by a suitable multiple of the prime arrange
valuation exactly one. Now use weak approximation on the rational
parameters, keeping $s$ close to $s_0$ at the previously specified
places and in the new open box at the extra prime. This produces
infinitely many rational directions with indefinite **nonsquare**
discriminant, satisfying every local condition. We may avoid
any fixed proper closed subset by the same argument.

## Density

Use these directions off the geometric lines on $D$. On the
tangent plane $q_a\nmid P_a$, since divisibility would give
lines through $a$ contained in $D$. Apply the binary theorem
to each tangent lattice. All these levels are locally soluble
by construction. For a lattice coset the intersection with the
linear hyperplane is an integral coset by the linear
local-to-global test. Thus there are dense integral points
on each of infinitely many distinct irreducible tangent sections.
Distinctness follows from finiteness of the Gauss map and the
fact that the sections span their hyperplanes. Their union is
dense in $C=k$, proving the theorem.


## A family representing every integer

Let $a,c$ be positive integers satisfying

$$
 \begin{gathered}
       a\equiv5\bmod6,\qquad c\equiv1,2\bmod4,\qquad 3\nmid c,
       \qquad d=8a+1-27c>0,\\
       \gcd\left(a(1+8a),36ac,3c(27c-1)/2\right)=1 .
 \end{gathered}
$$

Then

$$
                         a X^3+Y^3+c Z^3+d W^3
$$

represents **every integer** and has Zariski dense integer points
at every nonzero level. For instance take $c=2$, $a\ge11$,
$a\equiv5\bmod6$, $53\nmid a$. This includes
$11X^3+Y^3+2Z^3+35W^3$. The example has no rational line on
its leading surface. Indeed a line gives a linear relation
between the cubes of four binary linear forms restricted to the
line. Up to four distinct projective cubes are linearly independent
by the Vandermonde determinant. Since at least two independent
restrictions are needed, the terms must cancel in proportional
pairs, which requires cube ratios between weights.

Use $v=(2,1,-3,-1)$ and

$$
       (X,Y,Z,W)=(2h+s,h-4as-9ct,-3h+t,-h).
$$

This parametrizes the whole integral tangent hyperplane, by
eliminating $Y$. The restriction is $6hR+P$ where

$$
 \begin{aligned}
 R&=a(1+8a)s^2+36acst+\frac{3c(27c-1)}2t^2,\\
 P&=a s^3+(-4as-9ct)^3+c t^3 .
 \end{aligned}
$$

The symmetric determinant of $R$ is $-3acd/2$, negative with odd
valuation at three. In fact $3\nmid d$. At primes other than
two and three the form $R$ takes a unit value. Modulo two,
$P=s$ as a function and $R=s^2+t^2$, so choose $s$ to fit the
level and $t$ to make $R$ a unit. Modulo three, $P=ct$ and
$R=s^2$, so use $s=1$ and choose $t$. In both cases division
by $6R$ gives an integral local $h$. This proves the claim for
nonzero levels, and multiples of $v$ give level zero.
[four_moving.py](four_moving.py) verifies the identities and local
conditions for 1,587 parameter pairs with $a<500$.

The same argument also strengthens the [earlier weighted example](four-cubes.md#theorem).
For the weights $(1,2,13,14)$ the displayed tangent has
$R=x^2-546s^2$ and $P\equiv s\bmod2$, $P\equiv-x-s\bmod3$.
Use $x=1$ at both primes and choose $s$. At all others $6R$
takes a unit value. This gives density on each nonzero level of
the full quaternary cubic. The special argument at 59 is unnecessary
for this density conclusion. Its extra primitivity conclusion
concerns the original fixed section.
