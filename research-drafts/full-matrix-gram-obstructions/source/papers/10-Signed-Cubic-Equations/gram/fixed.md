# One false instance for every honest cubic

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

25 December 2026

## Statement

There is a single list of **44 quadratic equations**, every proper
sublist soluble in integers, with the following properties.

* The list has smooth integral local solutions at every finite prime
  and smooth real solutions. It has no signed integral solution.
* For **every** rational polynomial $F$ of degree at most three in
  any number of variables and **every** integer-valued polynomial map
  $\phi$ of degree at most two, if
  $F(\phi(v))=q(v)^t Wq(v)$, where $q$ is the list of residuals and
  $W$ is any constant positive definite rational matrix, then $F$
  has a signed integral zero.

In particular every honest correction of [the Gram construction](active.md#the-question)
accepts this same false instance. The correction can use every product,
the height, all inputs, and any extra coordinates with prescribed
quadratic honest values. No uniformity, computability or missing
directions are required. We give the list first, then the general
integral theorem that forces acceptance. The proof is independent
of the eight-variable decision.

## A chain of quadratic characters

Take $m=44$ and let $p_1,\ldots,p_{m-1}$ be the first $m-1$ primes
congruent to $1$ modulo $8$. Set
$$
 d_1=p_1,\qquad d_i=p_{i-1}p_i\quad(1<i<m),\qquad
 d_m=2p_{m-1}.
$$
The variables are $a$, the $y_i$ and the $z_i$. Write $x=8a+3$.
The list is
$$
                  q_i=x y_i-z_i^2-d_i=0 \quad (1\le i\le m).       \tag{1}
$$

Every odd prime $l$ dividing $x$ outside the list of $p_j$ must see
every $-d_i$ as a nonzero square. Their product is twice a square,
so $l\equiv\pm1\bmod8$. The $p_j$ themselves are $1\bmod8$.
This forces even a signed $x$ to be $\pm1\bmod8$, impossible.

Omit any one row and seek a prime $x\equiv3\bmod8$. Write
$\epsilon_j=(p_j/x)=(x/p_j)$ by reciprocity. The required characters
$(-d_i/x)$ in order are
$$
 -\epsilon_1,\quad -\epsilon_1\epsilon_2,\ \ldots,\
 -\epsilon_{m-2}\epsilon_{m-1},\quad \epsilon_{m-1}.
$$
The product is $-1$. Prescribe it by putting a single minus in the
omitted row. Successively solving for the $\epsilon_j$ gives that
pattern, including the forced last sign. CRT and Dirichlet supply
a prime $x$ with these signs. Lift the remaining roots $z_i$ and
divide to get integral $y_i$.

At every prime we can take $x$ a unit, for instance $x=3$ at two
and $x=1$ at odd primes. Then all the $y_i$ can be solved for,
with arbitrary residuals in $\mathbb Z_p$. In particular the
weighted score $R=q^tWq$ has a **smooth** integral zero over
$\mathbb Z_p$. Prescribe a nonzero isotropic vector for $W$,
scaled into $\mathbb Z_p^m$, using isotropy of quadratic forms in
at least five variables over $\mathbb Q_p$. The $y$-gradient is
$2xWq\ne0$. This step is necessary since the zero residual itself
is a critical point of the score.

On the real zero set of (1) **every bounded polynomial is constant**.
Indeed substitute $a=(x-3)/8,\ y_i=(z_i^2+d_i)/x$. This gives a
Laurent polynomial on $\mathbb R^\times\times\mathbb R^m$,
necessarily independent of $z$, then constant by both ends in $x$.
Any such identity extends by the Laurent formula to the unit choices
over all the $\mathbb Q_p$.

Finally, with $b$ denoting affine critical codimension over the
algebraic closure as in [the rank calculation](active.md#pulling-rank-back),
we have
$$
                             b(R_4)\ge44.                          \tag{2}
$$
Restrict to $a=y_i=0$. The quartic on that space is the weighted
square of the vector of $z_i^2$, smooth projectively since every
principal minor of $W$ is nonzero.

### Exact examples

[check_fixed.py](check_fixed.py) constructs and verifies all 44
deletion classes. It gives a second example with an explicit small
$x$ for **each** deletion, avoiding Dirichlet. Read the character
bits of $2,p_1,\ldots,p_{43}$ at the successive primes $x=3\bmod8$,
retaining a row when it increases the binary rank. At $1019$ the
matrix $E$ is invertible. Use $E^{-1}(\mathbf1+e_i)$ over
$\mathbb F_2$ as exponents of these generators in the new $d_i$.
Their sum is $E^{-1}\mathbf1$, the first unit vector. Thus their
product is twice a square, and all its odd primes remain $1\bmod8$.
The impossibility, local and rank arguments are unchanged.
The retained prime in position $i$ gives a nonsquare for $-d_i$
alone. The program substitutes all $44\cdot43$ surviving equations
in integers. These checks concern the lists, with the universal
claim proved below.

## A local to global theorem for cubic pullbacks

**Theorem.** Let $F$ be a rational polynomial of **degree three**,
and $\phi$ a rational polynomial map of degree at most two with
$\phi(0)=0$ whose image spans the ambient space. Suppose
$$
       \deg(F\circ\phi)=4,\qquad b((F\circ\phi)_4)\ge 43.            \tag{3}
$$
If $F=0$ has a smooth integral point over $\mathbb Z_p$ at every
prime, then it has an integral point.

We use $R=F\circ\phi$ throughout the proof. Clear fixed denominators
in $F$. The quartic $R_4$ is absolutely irreducible since the
intersection of two homogeneous factors is critical of codimension
at most two. Thus $R$ is absolutely irreducible. Any proper
factorization of $F$ would have a linear factor, pulling back to a
nonconstant polynomial of degree at most two by the spanning
assumption. This would give a proper factor of $R$. Consequently
$F$ is absolutely irreducible. In particular any smooth integral
$p$-adic neighborhood on it is Zariski dense. We can demand a
nonzero derivative in any fixed direction in which $F$ varies.
Smoothness here is over the local field and the coordinates are
integral.

### Two classical inputs

1. For a cubic with nondegenerate leading form in at least twenty
   variables and rational $h$-invariant at least five, solubility
   modulo every prime power suffices. Here nondegeneracy means
   absence of translation directions of the top, and $h$ is the
   least number of linear times quadratic summands. This is a
   subrange of [Watson and Pleasants, as stated by Browning and
   Heath-Brown, p. 2](https://arxiv.org/pdf/math/0611086#page=2).
2. For a single quadratic polynomial of rank at least five with
   indefinite quadratic part, or two quadratic polynomials whose
   leading pencil has rank at least fourteen at **every geometric
   parameter**, use [Birch's theorem in the polynomial version,
   Browning and Heath-Brown, Theorem 1.2 and the two paragraphs
   following it](https://arxiv.org/pdf/1403.5937#page=5). Smooth
   integral local points and a smooth real point of the leading
   system suffice. For a pair, the locus of deficient Jacobian
   lies in the union of the kernels over a projective line, hence
   has codimension at least thirteen. The thresholds are strictly
   greater than four and twelve respectively. A small box at a
   regular leading real point gives positive real density. At good
   primes the same rank bounds hold by properness of the projective
   parameter space. At a primitive frequency modulo $p^j$ the
   normalized complete sum is bounded by $p^{-rj/2}$ from a unit
   block of rank $r$, by squaring and differencing. Summing at most
   $p^{sj}$ frequencies for $s$ equations gives summable local
   errors in both cases. At the remaining primes smooth local
   points give positive densities.

We use the [five-variable value lemma](../lines/values.tex#L1-L13)
for a fixed definite quadratic as well.

### Choosing the base

Let $C=F_3$. If its essential dimension is at least twenty and
$h(C)\ge5$, split off its translation radical by an integral
unimodular change. Freeze the radical variables, preserving local
solubility in the others. Here are the details. The active top
is absolutely irreducible. A rational linear factor would give
$h=1$, and three conjugate linear factors would depend on at most
three independent rational coordinates. The same top stays
geometrically integral modulo every sufficiently large prime.
Every specialization there is therefore absolutely irreducible,
and uniform Lang–Weil off the singular locus gives smooth residue
points. At the finitely many other primes use the nonzero active
derivative, implicit inversion and CRT. The first classical input
now applies.

Otherwise take either all the essential coordinates when there
are at most nineteen, or at most four independent linear forms
in a decomposition of length at most four. Choose an integral
unimodular basis adapted to their rational span. Write the base
as $y$ of dimension $k$ and the other coordinates as $z$. Then
$$
 F(y,z)=Q_0(z)+H(y)[z]+L(y)z+c(y),                              \tag{4}
$$
where $H$ is a linear pencil of quadratic forms,
$\deg L\le2,\ \deg c\le3$. If $k>4$ we have $H=0$, $L_2=0$.
In these coordinates write $\phi=(y_1+y_2,z_1+z_2)$, with
subscripts indicating homogeneous parts, and put $P=Q_0(z_2)$.

The difference $R_4-P$ is in the homogeneous ideal generated by
the $2k$ entries of $y_1,y_2$, by putting all base variables equal
to zero in (4). When $C$ depends only on $y$ the $k$ entries
of $y_2$ suffice, since a cubic in $y$ needs a quadratic entry
to reach degree four. Writing $Q_0$ as a sum of $r$ squares
over the algebraic closure gives
$$
      r=\operatorname{rank}Q_0\ \ge\
        \begin{cases}
        43-2k\ge5 &\text{if }C=C(y),\\
        43-4k\ge27 &\text{otherwise}.
        \end{cases}                                             \tag{5}
$$
Indeed the critical locus contains the common zeros of those $r$
readings on $z_2$ and each generator and its quartic cofactor.
We will use the second bound for **any** presentation (4)
with $k\le4$.

### The rank cannot collapse along a divisor

For $k\le4$ the locus where $Q_y=Q_0+H(y)$ has rank at most two
has codimension at least two, including the possibility of being
empty. Suppose an irreducible geometric divisor with equation $f$
lies in it. An $r$-minor nonzero at zero has degree at most $r$ and
vanishes to order at least $r-2$ along $f$, by diagonalizing over
the discrete valuation ring at its generic point. Hence $f$ is
linear, with nonzero constant term. Normalize $f=1+\lambda(y)$.
Then
$$
           H(y)=\lambda(y)Q_0+M(y),
        \qquad M(y)=\sum_i y_i M_i.
$$
Each $M_i$ has rank at most two. Indeed $M$ has rank at most two
on $1+\lambda=0$, hence on the whole space by homogeneity.

Take at most $2k$ linear readings of $z$ through which the separate
$M_i$ factor, and denote their evaluations on $z_2$ collectively
by $B$. Write $a_j=\lambda(y_j)$. If $a_2\ne0$, the vanishing of
the degree-six part of $R$ gives
$$
  0=a_2P+\sum_i y_{i,2} M_i(z_2)+L_2(y_2)z_2+c_3(y_2).
$$
Differentiate twice along a fixed vector $D$ with $D^2a_2\ne0$.
Modulo the ideal $(y_2,Dy_2,B)$ only $(D^2a_2)P$ remains. Indeed
if both derivatives hit a single base entry, a second base entry
or a quadratic in $B$ survives. If one hits each of two base
entries their first derivatives survive. The other terms retain
a base entry. Hence $R_4$ belongs to $(y_1,y_2,Dy_2,B)$.
This gives $b(R_4)\le 2(5k)\le40$, a contradiction.

If $a_2=0$, then $a_1\ne0$ by spanning. The degree-five identity
is $0=a_1P$ modulo $(y_1,y_2,B)^2$. For example the polarized
$M_i(z_1,z_2)$ still contains an entry of $B$ and is multiplied
by a base entry. One derivative with $Da_1\ne0$ puts $P$ and
hence $R_4$ in $(y_1,y_2,B)$, again impossible. This proves the
codimension assertion. These arguments use ideals over the
algebraic closure, with positive homogeneous degrees on both sides
of each product in the quartic.

### Indefinite fibres

Suppose there is a nonempty open cone of base directions $d$
such that $Q_{y_0+td}$ is indefinite for all sufficiently large
positive $t$ at any fixed starting base $y_0$. This holds when
some $H(d)$ is indefinite, and also for constant indefinite $Q_0$.
We will use it in two further cases below.

Here are details of the simultaneous choice of a base, following
[the line avoidance argument](../../../research/cubic-norm-strips/definite.md#one-rational-direction).
Write $D$ for the rank-at-most-two locus. It has codimension at
least two by the preceding calculation, or is empty for constant
$Q_0$. First choose a generic integral $y_0$ with a fibre point
smooth in $z$ over $\mathbb Z_2$, by density and the implicit
function theorem. At the odd primes where $Q_{y_0}$ has rank
at most two in reduction, choose integral local bases with fibre
points smooth in $z$. Take an integral $y_1$ close to them such
that $d=y_1-y_0$ is in the cone and the line $y_0+td$ misses $D$
geometrically. The directions meeting $D$ have nondense projective
closure by dimension, and a full lattice coset meets the open
cone away from this exclusion.

On the line the $3$-minors have a nonzero integral Bézout constant
after clearing denominators. Include two and the primes requiring
$y_1$ among its prime divisors by taking a multiple. At these
finitely many primes prescribe $t$ close to one where $y_1$
was needed and close to zero elsewhere. At any other prime
the rank is at least three. Over an odd finite field a nonsingular
ternary block represents every target regularly after completing
the square, by its hyperbolic plane. Hensel lifting gives the
remaining smooth integral local points. For arbitrarily large
positive $t$ in this progression the rank in characteristic zero
is at least five by (5) at $y_0$ and the choice of a generic base.
The indefinite quadratic input gives an integral point.

### Constant fibre form

We also record the argument if $H=0$ and $Q_0$ is semidefinite.
It works for any cubic of the shape (4) with constant fibre form
of rank at least five and smooth local points in the fibre
variables. Take the positive sign and split off five positive
directions in an integral basis. Write the equation as
$$
       q(v)+\ell(u)^t v+c'(u)=0,\qquad q(v)=v^t A v>0
                    \quad(v\ne0),
$$
where $u$ includes all remaining variables. At the finitely many
bad primes of $q$, including two and the index primes for a fixed
diagonalizing sublattice, choose local points with nonzero
$v$-gradient. This can be done even with the original base fixed
at its local value, since each such fibre quadric of rank at least
five is geometrically integral and smooth local opens are dense
in the Zariski topology.

Fix integral $u_0$ sufficiently close to these arguments, keeping
local zeros with nonzero $v$-gradient. Put
$\Delta=c'-\ell^t A^{-1}\ell/4$. For $u$ sufficiently congruent
to $u_0$, the shift $A^{-1}(\ell(u)-\ell(u_0))/2$ is integral.
Thus one needs the **fixed** polynomial at $u_0$ to represent
$\Delta(u_0)-\Delta(u)$, an integer as close to zero at the
specified primes as needed. If $\ell_2\ne0$ the target has
nonzero nonnegative quartic part, positive in an open cone.
Otherwise its leading part is a nonzero odd cubic because the
original polynomial has degree three. In either case the target
tends to positive infinity along a suitable progression. Apply
[the value lemma](../lines/values.tex#L1-L13). The small-prime
conditions there depend only on the fixed form and the chosen
local arguments.

### One semidefinite slope

It remains that $k\le4$ and $H$ is nonzero with no indefinite
member. Two independent semidefinite forms have an indefinite
linear combination, by comparing their ratios where a denominator
is positive. Thus in primitive base coordinates $y=(t,\tau)$
we have $H(y)=tS$ with $S\ge0$ nonzero. If $Q_0$ takes a nonzero
value on $\ker S$, take $t$ large of the opposite sign. If it
vanishes there but pairs some kernel vector nontrivially with the
rest, a binary restriction is indefinite for every $t$. Both cases
are covered by the open cone argument. So we may assume
$$
                \ker S\subseteq\ker Q_0,\qquad
                \operatorname{rank}S\ge27.                       \tag{6}
$$

We give the [base exchange](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/what-forces-eid/eisenstein-divisors/Semidefinite-Slopes-and-Linear-Factors.tex#L26)
explicitly to keep track of the new rank test. If $L_2$ is nonzero
on $t=0$, take a rational direction $e$ there with $b=L_2(e)\ne0$,
and write $s$ for its coordinate. Retain the other base coordinates,
including $t$, but replace $s$ by $\rho=bz+c_3(e)s$. On setting
all retained coordinates to zero, $C=s^2\rho$, so this gives
another presentation (4). Indeed solve
$z=z'+u(\rho-c_3(e)s)$ with $bu=1,\ bz'=0$. The new $\rho$ slope
is $s^2$ and the $t$ slope on $s=0$ restricts to $S|_{\ker b}\ne0$.
There is now an indefinite slope. The rational computation specifies
a base subspace of the dual, which can be saturated to take
unimodular coordinates. Invertible changes of fibre coordinates
and shears by the base preserve the span of the slopes up to
congruence. Apply (5), the rank-divisor exclusion and the indefinite
argument in this new presentation.

Thus $L_2=tL'$ with $L'$ linear. If $c_3(0,\tau)\ne0$ as a
polynomial, fix an integral $t$ as follows. The $3$-minors of
$Q_0+tS$ have no common geometric zero in $t$, since such a zero
would give a divisor. Outside the primes of a fixed Bézout
constant and two we therefore have smooth integral local points
in $z$ for any base. At those primes choose a local base box
by density and implicit inversion as before. Take $t$ sufficiently
large and positive in the resulting progression. The form
$Q_0+tS$ is then semidefinite of rank at least 27 by (6), and the
remaining polynomial in $(\tau,z)$ is still cubic with constant
fibre form. The constant case applies.

Otherwise $C$ has the factor $t$. Take $t$ alone as base, returning
all the other coordinates to the fibre. Apply (5) and the preceding
indefinite and kernel tests again in this new presentation. Thus
the only remaining case has (6) for the **new** fibre and
$$
          F=tA(t,z)+B(z),\qquad A_2(0,z)=S(z),\quad B_2=Q_0,
          \qquad \deg A=\deg B=2.                               \tag{7}
$$
Here $A,B$ are integral by division in the primitive coordinate $t$.

### The graph of the quotient

Write $t\circ\phi=t_1+t_2$, of degree $d=1$ or $2$ by spanning.
Since $B\circ\phi$ has degree at most four, (7) implies
$\deg(A\circ\phi)\le4-d$. In particular
$$
        A_2(t_2,z_2)=0,\qquad
        R_4=Q_0(z_2)+t_d (A\circ\phi)_{4-d}.                     \tag{8}
$$
The first identity says $S(z_2)$ is a multiple of $t_2$.
If $t_2=0$, real semidefiniteness forces $z_2$ into $\ker S$,
so $Q_0(z_2)=0$ by (6), contradicting (3) by the second identity.
Thus $d=2$.

For every geometric $\lambda$, if $Q_0-\lambda S$ has rank $j$,
(8) writes $R_4$ as a sum of $j$ squares and one product with
factor $t_2$. This gives $43\le j+2$. Together with (6), **every**
member of the geometric pencil spanned by $S,Q_0$ has rank at
least 27. There is also a real value of the input with
$t_2\ne0$ and $\partial_z A_2(t_2,z_2)\ne0$. Otherwise
$2S z_2$ would be a fixed vector times $t_2$ identically, using
$S$ also for its matrix. Modulo its kernel $z_2$ would be a fixed
vector times $t_2$. By (6) this puts $Q_0(z_2)$ in $(t_2)$,
again contradicting (3).

Now use the [two quadratic equations](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/what-forces-eid/eisenstein-divisors/Nineteen-Variables-for-the-Signed-Cubic-Problem.tex#L26)
in $(t,z,v)$
$$
                  A(t,z)-v=0,\qquad B(z)+tv=0 .
$$
The leading pencil has the verified rank on restriction to $z$.
The graph preserves smooth integral local points, since eliminating
$v$ has unit pivot. For a smooth leading real point use the value
$(t,z)=(t_2,z_2)$ just found and set $v=-Q_0(z)/t$. The first
gradient is nonzero with zero $v$ coordinate, the second has
$v$ coordinate $t\ne0$. The second classical input gives an
integral point. This finishes the theorem.

## Returning to the fixed list

Restrict the output to the rational affine span of $\phi$, using
$\phi(0)$ as origin and a basis of the saturated integral lattice
in its direction space. This preserves integer-valuedness of the
new polynomial coordinates, hence their $\mathbb Z_p$-valuedness
by continuity. A smooth integral $p$-adic zero of the score gives
one of the restricted polynomial by the chain rule. If its degree
is three the theorem applies. Degree below two is impossible.

In degree two, the quadratic part has rank at least 44 since $R_4$
is just that form on $\phi_2$. With indefinite part use the single
quadratic input. If there is a nonzero linear term along the
radical, use an integral basis splitting off the radical. Solve
modulo the gcd of the radical coefficients by local solubility and
CRT after clearing denominators, then solve the linear equation
on the radical.

Finally suppose the part is semidefinite with no such linear term.
The projection of the real zero set modulo its radical is bounded,
by completing the square on a definite complement. Each coordinate
of that projection on honest solutions of (1) is a bounded
polynomial, hence constant by the Laurent calculation. The constants
are rational by evaluating at $x=1,\ z_i=0$. Thus an entire rational
affine subspace parallel to the radical lies in $F=0$, and the
Laurent identities give points of this very subspace in the
integral lattice at every prime. Smith normal form gives an
integral point. Lifting out of the original affine span finishes
the fixed-instance proof.

The last step explains the use of a noncompact real solution set.
For a compact real set the boundedness test would carry no such
information. The proof does not imply false acceptance when the
input is first replaced by a different system or when honest
reports need not carry the stated quadratic score.
