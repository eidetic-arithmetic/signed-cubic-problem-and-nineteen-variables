# Seven cubic coordinates and one square with a singular leading form

## Decision theorem

Let $F$ be a cubic in eight active variables over $\mathbf Q$.
If its cubic homogeneous part misses any direction, integral solubility
of $F=0$ is decidable on **every full rational lattice coset**.

The new case is the following integral Hasse principle. Write $k(C)$
for the largest vector dimension of a rational linear space on which
a form $C$ vanishes. Let
$$
       F(x,y)=G(x)+a y^2,\qquad x\in\mathbf A^7,\qquad
       0\ne a\in\mathbf Q,\qquad C=G_3 .
$$
Assume
$$
       \{\xi:\partial_\xi C=0\text{ identically}\}=0,\qquad k(C)\le1 .
                                                                    \tag{1}
$$
Then integral points exist on the given coset if and only if there is
a local point on it over $\mathbf Z_p$ for every prime $p$. They
approximate any finite list of such points and are Zariski dense
when they exist. **No smoothness or local solubility hypothesis on
$C$ is needed.**

Here is the algorithm. With two missing directions use the
[existing decision](../../../../research/cubic-norm-strips/binary-affine.md#decision-theorem).
With one, either its square has coefficient zero, covered by the
[linear case](../../../../research/cubic-norm-strips/status.md#one-linear-variable),
or a rational affine coordinate change completes the square as above.
If $k(C)\ge2$ adjoining the missing coordinate gives a
[zero three-space](../../../../research/cubic-norm-strips/infinite-plane.md#theorem).
Run that search and decision in parallel with searches for an integral
point and a failing modulus. Compactness and the integral Hasse principle
under (1) guarantee termination without ever testing (1) in the negative.

For example take $K=\mathbf Q[T]/(T^3+T+1)$ and
$$
     C=N_K(u)+5N_K(v)+25 z^3,\qquad
     N_K=N_{K/\mathbf Q},\qquad u,v\in K,\quad z\in\mathbf Q.
$$
Over $\mathbf Q_5$ each nonzero norm has valuation divisible by
three, since the displayed polynomial is irreducible modulo five.
Thus $C$ has no nonzero $5$-adic zero. Geometrically each norm is
a product of three independent coordinates. The radical is zero
and the singular cone has dimension two, so no six-space cuts out
a smooth projective cubic. The theorem covers every
$C+G_{\le2}(u,v,z)+a y^2$, for instance $C+y^2=7$ with the seed
$u=v=y=1$, $z=0$.

The [six-coordinate theorem](../../../../research/cubic-norm-strips/square-six.md#theorem)
allows a smooth section. Here the singular cone of $C$ can have dimension
three. A seventh cubic coordinate supplies $1/6$ of a power of the
modulus in the absolute bound. We spend $1/8$, keeping the fourth contact
level even for frequencies that vanish on reduction. At fifth powers the
period we use **depends on the first Hessian rank**. This avoids both a
short box loss and any need for a mean saving over the prime moduli.

## Geometric bounds

Assume (1) throughout the proof. The form $C$ is geometrically
irreducible. Otherwise a rational linear factor or three conjugate
linear factors give a rational zero space of dimension at least four.
Thus $G$ is also geometrically irreducible. So is $F$, since $-G/a$
has odd degree and cannot be a square in the geometric function field.

Put $M=\nabla^2 C$, $H=\nabla^2 G$, and
$\Phi(u,v,w)=v^tM(u)w$. We use the following bounds over the algebraic
closure, also valid at all sufficiently large primes.
$$
\begin{split}
   &\det M\not\equiv0,\qquad
     \dim\{\nabla C=0\}\le3,\qquad
     \operatorname{rank} M\ge6\text{ generically on } C=0 ,\\
   &\dim\{\operatorname{rank} H\le u\}\le u+1 .                  \tag{2}
\end{split}
$$
For the first row see [the Hessian inputs](../../eight/ranks.tex#L1-L40),
[the dimension lemma](../../eight/ranks.tex#L123-L136)
and [the rank on the leading hypersurface][simple].
For the second row the proof of
[the geometric excess bound](../../eight/ranks.tex#L231-L250)
works in dimension seven with $k\le1$. Indeed the descended weight
total for minimum at least $-2$ is at least $-1$, since at most one
negative weight survives and the corresponding coordinate occurs.
Thus $7-3-3(s-u)\ge-1$ on smooth strata of dimension $s$ and rank $u$
on $C=0$. On singular strata $s\le\min(3,2u-1)$ for $s>0$ gives the
same $s-u\le1$. Apply [the gradient-pair argument](../../nonary/geometry.tex#L113-L124) and cut
at infinity to allow the constant part of $H$.

We also use a bound for any constant symmetric matrix plus $M(z)$
restricted to a fixed subspace. If the resulting form on that subspace
has kernel dimension $d$, the locus of $z$ has codimension at least
$d-2$, uniformly in the choices. Indeed at a general smooth point of
a rank stratum, with kernel $W$, its tangent lies in
$J=\{u:\Phi(u,W,W)=0\}$ by differentiating minors.
The [weights on the lower block](../../eight/ranks.tex#L282-L298)
are $-2,1,4$ on $W\cap J$, the rest of $W+J$, and a complement.
They give $7-3(\dim W-\operatorname{codim}J)\ge-1$,
so $\operatorname{codim} J\ge d-2$. The inequality on subspaces
spreads by Grassmannian incidences. Fixed rank tests and dimension
bounds in (2) spread out in the usual way. The degrees in these point
counts are uniformly bounded.

## Two lists for primes and their squares

Clear denominators and put
$$
 a_q(v,h)=q^{-9/2}\sum_{s\bmod q}^{*}
  \sum_{x,y\bmod q} e_q(sF(x,y)+v\cdot x+h y),\qquad
 A_q(v,h)=\max_{\lambda\bmod q}^{*}|a_q(\lambda v,\lambda h)| .
$$
Here $e_q(b)=\exp(2\pi i b/q)$, stars mean units, and $A_q$ is
multiplicative by CRT. For $h=0$ use nested closed conical levels in
the seven $v$ coordinates. For $h\ne0$ use conical levels in $(v,h)$
restricted to that open. Each list starts at level zero, the whole
space, and ends at level four. The origin in the first list has level
four. For good primes use the list appropriate **after reduction**,
with $i$ the highest level containing the reduction. We claim
$$
                 A_{p^e}(v,h)\ll p^{ei/2},\qquad e=1,2,        \tag{3}
$$
with the following bounds. In the second list take closures from $h\ne0$
when measuring geometric codimension. The second list has no level four.
$$
\begin{array}{c|rrrrr}
 i&0&1&2&3&4\\ \hline
 c_i\text{, geometric codimension at least}&0&1&2&3&5\\
 \rho_i\text{, rational saving at least}&0&3/2&3&5&6
\end{array}                                                     \tag{4}
$$
Rational saving means that for fixed integer $h$ the number of
$v=v_0+m z$ at rational level at least $i$ in a box of radius $Y\ge1$
in the seven integer variables $z$ is $O_\epsilon(L^\epsilon Y^{7-\rho_i})$.
Here $m$ is a positive integer and $L\ge2$ bounds all the data, including
the magnitudes of $v,h,z$ and the scale $Y$. Polynomial increases in $L$
are harmless.

### Contact dimensions

For $h\ne0$ take the incidence at infinity of
[the common prime and square estimate](../../affine-nine/transfer.tex#L20-L97)
applied in eight variables. The proof there gives the bound (3) with
$i$ the cone dimension of the contact, zero for empty projective
contact. Indeed the affine variety has dimension seven, so the cohomology
cutoff is $7+i$ before the outer factor $p$ at a prime. The factor from
stationarity at the square is $p^9$. Contact vectors $(u,b)$ satisfy
$$
  v\cdot u+h b=0,\qquad
  (\nabla C(u),0)\wedge(v,h)=0,\qquad
  u\cdot dv+b\,dh=0 .
$$
The differential identity holds generically on every subvariety.
Consequently $u$ is singular for $C$, $b$ is determined, and $i\le3$.

For $h=0$, $v\ne0$, use the **finite projection** from $F=0$ to $x$.
The incidence for the prime is now in the product of the projective
six-space at infinity of this target and its dual. We detail a refinement
of [the finite-map levels][finite]. We can require
$$
      C(u)=0,\qquad v\cdot u=0,\qquad
      \nabla C(u)\wedge v=0,\qquad u\cdot dv=0 .                 \tag{5}
$$
Indeed over the singular locus of $C$ retain the conormal incidence
from that proof, restricted to this locus. Over its complement it
suffices to use the conormal of the smooth part of $C=0$, with closure.
To see this consider the weighted compactification, finite over the
projective $x$ target via $[x:y:t]\mapsto[x:t^2]$, with weights $2,3,1$.
On the finite chart $x_i=1$ use
$$
      C(x)+t^2G_2(x)+t^4G_1(x)+t^6G_0+a y^2=0,\qquad
                         (v\cdot x)/t^2 .
$$
At infinity with $C(x)\ne0$ solve for $y$. At $C(x)=0$ smooth solve
for a remaining $x$ coordinate. Off the indicated conormal the
numerator is a unit or a free parameter on the boundary. The
[local changes adding a constant](../../../../research/cubic-norm-strips/square-fourier.md#weighted-boundary)
give vanishing of the open direct image there, also on the quotient
chart by finite pushforward and invariants. Proper base change gives
the required vanishing on the target. This proves the support assertion
for the refined incidence. The perverse bound on the target in
[the finite-map proof][finite] gives cutoff $7+i$ as required.
The differential identity persists on subvarieties by resolution and
lifting, as in [the common incidence proof](../../affine-nine/transfer.tex#L35-L47).

At the square, the stationary equations for reduction $h=0$ require
$y=0$, $G(x)=0$, $s\nabla G(x)=-v$. Adjoin the boundary of the
projective normal graph of the smooth locus of $G=0$ in seven
coordinates. It satisfies (5) by
[the residue argument](../../affine-nine/transfer.tex#L74-L97).
For each positive dimensional component of the stationary fibre
the scalar is unique, and its projection in $x$ meets infinity in
its closure in codimension one. Thus the dimension is at most $i$,
giving (3) with no condition on the second digit.
Here $i\le4$. A contact component not contained in $\nabla C=0$ has
a fixed projective gradient. The vanishing of one nonzero gradient
coordinate on that component cuts out its singular part in codimension
one on the cone. Use (2).

At zero reduction one may take $i=4$. The
[individual cubic estimate, §3.5 (22)–(24)](https://arxiv.org/pdf/2005.04197#page=12)
gives $O(p^{(7+3)/2})$ in $x$ for each scalar. The quadratic Gauss
sum and at most $p$ scalars give (3). At the square the stationary
set has dimension at most four including the scalar since $y=0$
and $\nabla G=0$ has dimension at most three by intersection at infinity.

### Two codimension calculations

On any irreducible frequency subcone of codimension $c$ in one of
the lists, at a general point its tangent annihilator $U$ of dimension
$c$ contains the contact. This follows from the differential identity
and generic smoothness on the dominating incidence components. Thus
$c\ge i$. In the full list projection of $U$ onto the $u$ coordinates
is injective because $U\subset\ker(v,h)$ and $h\ne0$. In both lists
the contact projects to the singular cone of $C$ restricted to this
$c$-space, by (5) or its full counterpart.

For the geometric bound at level four, equality $c=i=4$ would fill
the entire annihilator with contact. This must be in the horizontal
list and generically smooth on $C=0$ by (2). The smooth incidence
then has dimension $2+3=5$ projectively and dominates the projective
$C=0$, since each smooth point determines its unique frequency.
Differentiating $\nabla C(U)\subset\langle v\rangle$ along $U$ gives
generic Hessian rank at most $7-4+1=4$, contradicting (2).

For the rational bounds apply the tangent argument to the Zariski
closure of the rational points at each level, component by component.
Each component has dense rational points after discarding intersections
of distinct components. At a general rational point $U$ is rational.
For $i\ge2$, $c=i$ would give a rational zero $i$-space. For $i\ge3$,
$c=i+1$ would force the restricted cubic to vanish identically or
have a repeated linear factor, since its singular set has codimension
at most one. Such a factor is unique and rational, again impossible.

It remains to improve level one. A rational linear component of
codimension one has fixed annihilator, and the contact fills this
line. The corresponding $u$ is singular, since in the horizontal
case its gradient lies on every general frequency line. In the full
case apply [the common drop in level][vertical] to the one-dimensional
annihilator. In the horizontal case apply it to the plane spanned by
$(u,0)$ and the $y$ axis. The rank on this plane is at least one.
If it is two, the constant after completing both squares is a nonzero
polynomial by irreducibility. If it is one, write
$G=tB(z)+D(z)$ along $u$. Here $B\ne0$ by (1), and $B,D$ are coprime
geometrically by irreducibility of $G$. Thus the simultaneous zero
set has codimension at least two. In either case the index $j_*$
in [that theorem][vertical] is zero. No direction of $F$ is inactive.
Retain only the proper exceptional cone of the theorem and the old
level two on each such component. The new lists are nested and still
satisfy (3). All these constructions spread out after deleting finitely
many primes.

All codimension bounds on rational closures give the corresponding
uniform box savings by finite projection. For the full list this uses
the slice at fixed $h\ne0$, which has the same codimension by scaling.
The remaining codimension-one components with dense rational points
are nonlinear and geometrically irreducible. They stay so after
putting $h$ equal to a nonzero constant in the full list, by
dehomogenization. Their degree stays at least two since the defining
form is not divisible by $h$. Apply
[the uniform progression version of Pila's bound][pila]
after translation and dilation for saving $3/2$. This proves (4).


## Cube-free moduli in a progression

Let $\ell\asymp D$ run over cube-free good moduli coprime to $m$,
with $D\ge1$. Use a box and height bound $L$ as in (4), including
$D\le L$. Then
$$
 \frac1{DY^7}\sum_{\ell}\sum_z A_\ell(v_0+m z,h)
    \ll_\epsilon L^\epsilon D^{1/8}
                         \max\{1,(D/Y^3)^2\}.                  \tag{6}
$$
All dyadic ranges in the proof allow bounded changes at endpoints.

For each $v$ let $J$ be the rational level. At primes of $\ell$
outside the divisors of nonzero $h$, group together the powers
with reduced level at most $J$ into one unrestricted modulus.
Call the products of the remaining prime powers at levels $i$
respectively $d_i$, including here also **all** powers supported
on primes dividing $h$ if $h\ne0$, classified by the horizontal list.
There are $O_\epsilon(L^\epsilon)$ choices of all $d_i$ for fixed
$v,h$. Outside the divisors of nonzero $h$, the primes retained
divide a nonzero defining value of the next level $J+1$ at $(v,h)$
or at $v$. If that level is empty use the constant one on the open.
Each nonzero value has polynomial height. Use the divisor bound also
for $h\ne0$.

Summing the unrestricted modulus trivially, the cost per frequency
after division by $D$, up to $L^\epsilon$, is bounded by
$$
       (D/\textstyle\prod_i d_i)^{J/2}
                                    \prod_i d_i^{i/2-1}.        \tag{7}
$$
Here and below fix dyadic sizes for $d_i$ and $R_i=\operatorname{rad}d_i$.
In particular $R_i\ge d_i^{1/2}$. For $J=2,3,4$ (7) is at most
$O(D^{J/2})$. Apply (4), since $\rho_J\ge3J/2$ at these levels.

For the two smaller rational levels we record the extra proportions
available with the indicated $R_3,R_4$. Without a rational restriction,
the proportion of $z$ satisfying the two sets of divisibility tests
is at most
$$
  O_\epsilon\!\left(
       L^\epsilon \min(Y,R_3R_4)^{-2}\min(Y,R_4)^{-2}\right).     \tag{8}
$$
Indeed we can apply the [sieve with unknown squarefree divisors][flag]
with codimensions $3,5$, losing one in each. Here are details on the
uniformity and the projection for this application. In eight coordinates
adjoin to the closures of the full levels the horizontal levels at $h=0$.
For $h=0$ one can also use the horizontal list alone. In the combined
list the central section of level $i$ has dimension at most $7-c_i$,
as taking the closure from $h\ne0$ adds no component contained in
$h=0$. Choose simultaneous linear coordinates in the seven $v$
variables to project finitely onto $h$ and the first $7-c_i$
coordinates. The center at $h=0$ misses the projectivized level by
dimension. For each subsequent coordinate there is therefore a monic
equation over the projection, vanishing on the level. Clear fixed
denominators and exclude the corresponding primes. The substitution
$v_0+m z$ in the adapted coordinates has leading coefficient a unit
at the tested primes. We may enlarge the box in the new coordinates.

Reveal coordinates in order. For each of $i=3,4$ the first of its
equations giving a nonzero integer value reveals $R_i$ up to
$O_\epsilon(L^\epsilon)$ choices by divisibility. Before then each
of its tested coordinates has boundedly many choices by exact
vanishing. After then subsequent coordinates have boundedly many
residues per prime, combined by CRT. This also covers the case when
all equations vanish exactly. As in [the run argument][flag], one
can charge the congruences starting just after the first tested
coordinate for each group. Explicitly on a maximal run of exact zeros
every step saves the full factor $Y$. At the next step all groups
starting before the run are known, so its saving is at least the one
charged at the first step of the run. All other charged factors on
these steps are at most $Y$, and a run reaching the end needs no next
step. Hence the last two coordinates save $\min(Y,R_3R_4)$ each,
the preceding two $\min(Y,R_4)$ each, proving (8).

For $J=0$ the cost (7) is at most $d_3^{1/2} d_4$.
For $Y\ge D^{1/3}$ this is absorbed by (8).
If $R_4\ge Y$ use $Y^4\ge D$.
If $R_4<Y\le R_3R_4$ use $Y^2 R_4^2\ge D^{2/3}d_4$.
Otherwise use $R_3^2R_4^4\ge d_3d_4^2$.
For $J=1$ the cost is at most $D^{1/2} d_4^{1/2}$.
Use the better of (4) and (8), discarding $R_3$, to obtain at most
$$
 \begin{split}
 D^{1/2}d_4^{1/2}\min(Y^{-3/2},Y^{-4}+d_4^{-2})
       &\ll D^{1/2}Y^{-9/8}+D Y^{-4}\\
       &\ll D^{1/8}
                        \qquad (Y\ge D^{1/3}).
 \end{split}
$$
This balances the two savings even on a nonlinear rational component
of level one. In all four estimates decreasing $Y$ below $D^{1/3}$
costs at most $(D^{1/3}/Y)^6$ in the normalized proportions. This
proves (6).

## A shorter period at fifth powers

We will make a scalar substitution $F'(x,y)=F(x_0+W x,y_0+W y)$
at a fixed finite set $S$ of exceptional primes. It includes all
primes excluded above, $2,3$, divisors of $a$ and the primes needed
for the input coset. We can enlarge $S$ by a fixed initial segment.
At each $p\in S$ require that the Hessian determinant of $G$ have
fixed finite valuation on the chosen subprogression in $x$. Use
$a_q,A_q$ henceforth for $F'$. At good primes the preceding estimates
are unchanged by the substitution, since $W$ is supported on $S$
and unit frequency scalings preserve the cones. At primes in $S$ we
have $A_{p^e}\ll_p p^{e/2}$ by the
[fixed Hessian estimate](../../../../research/cubic-norm-strips/quinary-means.md#the-fixed-primes-and-good-squares)
in eight variables. Indeed the full determinant also has fixed finite
valuation.

At a good prime write $e=3b+j\ge3$, $j=-1,0,1$. There is a
nonnegative majorant, or sum of two such at $e=5$,
$$
      A_{p^e}(v,h)\le p^{e/2}\sum D_{p^e}(v),\qquad
      \mathbb E_{v\bmod p^\nu}D_{p^e}(v)\le K^e p^\mu ,
                                                                    \tag{9}
$$
with each summand periodic modulo $p^\nu$, $K$ fixed. The table is
$$
\begin{array}{c|cc}
       &\nu&\mu\\ \hline
 e=5,\ \operatorname{corank}H\bmod p\le2 &1&2\\
 e=5,\ \operatorname{corank}H\bmod p\ge3 &2&-1/2\\
 j=-1,\ e\ge8 &b& b-3/2\\
 j=0 &b& b-1/2\\
 e=4 &1&1\\
 j=1,\ e\ge7 &b& b+1/2
\end{array}                                                       \tag{10}
$$
Coranks in the two fifth-power rows refer to summation points in
the majorant. They need not be inferred from the frequency.

To prove (9), first sum in $y$ for each unit scalar at cost $p^{e/2}$
by the Gauss sum. Use the absolute scalar bound and the
[Taylor calculation](../../nonary/powers.tex#L23-L121)
in $x$ alone. Here are the normalizations. Set $t=b+j$ and split $x$
modulo $p^{b+t}$ and its lifts. Summing the lifts gives $p^{7b}$
and enforces
$$
                \alpha\nabla G(x_*)=-v\bmod p^b
$$
for $x_*\bmod p^b$, after absorbing the frequency unit into the
unit scalar $\alpha$. Write $d_i$ for the number of Smith divisors
of $H(x_*)$ divisible by $p^{i+1}$, $0\le i<b$. On writing the
remaining variable as $x_*+p^b z$, the phase modulo $p^t$ in $z$
has a linear term, a unit times the quadratic form with matrix
$H(x_*)$, and the corresponding multiple of $p^b C(z)$.
Its sum costs
$$
             p^{7t/2}\ p^{(\sum_{i<b}d_i+j d_{b-1})/2}.
$$
For $j\le0$ this is quadratic differencing. For $j=1$ split off
$z\bmod p$ first and apply the Smith-coordinate calculation in
[the same proof](../../nonary/powers.tex#L76-L90), which allows the
extra cubic digit. Thus one may take
$$
 D_{p^e}(v)=p^{-b}\sum_{\alpha\bmod p^b}^*
       \sum_{\substack{x_*\bmod p^b\\ \alpha\nabla G(x_*)=-v\bmod p^b}}
                   p^{(\sum_{i<b}d_i+j d_{b-1})/2}.              \tag{11}
$$
Indeed $7b+7t/2=7e/2$, the Gauss sum costs $e/2$ in the exponent,
and after normalization the scalar sum leaves $p^{e/2}$ times
this average. The estimates hold for every unit scaling of $v,h$.

Averaging (11) over all classes leaves the average of the weight
over $x_*$ as an upper bound. The first digit saves $(d_0-1)_+$
in the exponent by (2). Each later digit saves $(d_i-2)_+$ by
the lower block bound following (2). More explicitly, after
diagonalizing the previous lift, eliminate the entries of valuation
less than $i$. Their correction on the remaining block has valuation
at least $2i-(i-1)>i$. Dividing that block by $p^i$ gives a constant
plus $M$ of the new digit restricted to the remaining subspace.
Its kernel has dimension $d_i$. This gives the asserted count
uniformly at each lift, with constants and profiles absorbed in $K^e$.
The uncorrected first and later weight exponents after the savings
are bounded by $1/2,1$ respectively. A doubled final digit costs at
most $1$ if first, $2$ otherwise. An omitted final digit costs at
most zero. These give the last four rows of (10).

For $e=5$ the weight is $p^{d_0/2}$. When $d_0\ge3$ the first digit
alone gives $d_0/2-(d_0-1)\le-1/2$. When $d_0\le2$, **shorten the
period to $p$**. For each lift of $\alpha$, at most $p^{d_0}$ lifts
of the first $x_*$ digit solve the second gradient congruence, by
linearity with matrix $\alpha H$. Use this upper bound without
testing solvability. The resulting period-$p$ majorant is (11)
with $b$ replaced by one and weight $p^{3d_0/2}$ on these ranks.
Its mean exponent is at most
$3d_0/2-(d_0-1)_+\le2$. This proves the first two rows.


## The complete modulus average

For $X\ge1$, $B=X^{1/3}$, a box $\mathcal B$ of radius $B$ and
center $v_c$ in seven coordinates, and fixed $h\in\mathbf Z$, we have
$$
 \frac{1}{XB^7}\sum_{q\asymp X}\sum_{v\in\mathcal B\cap\mathbf Z^7}
 A_q(v,h)\ll_\epsilon
              X^{1/8}(2+X+|v_c|+|h|)^\epsilon .                 \tag{12}
$$
Write $q=r\ell$ with $r$ consisting of the full powers at $S$ and
the powers of exponent at least three elsewhere. Multiply the local
bounds (9), distributing the two choices at fifth powers. For each
choice the product majorant after $r^{1/2}$ has period
$M=\prod p^\nu$ and mean at most a fixed constant times
$H_r=\prod K^e p^\mu$, with products only over good powers in $r$.
At $S$ there is no period cost. Put $D=\max(1,X/r)$.

On each residue class modulo $M$ apply (6) to the sum over $\ell,v$
with $Y=B/M$ if this is at least one. The height parameter there
may be taken polynomial in $2+X+|v_c|+|h|$. Summing the classes,
the contribution for this $r$ and choice is at most, up to that
arbitrary epsilon power,
$$
         r^{-1/2} H_r D^{1/8}
                      \max(1,(M^3/r)^{7/3}).                   \tag{13}
$$
In fact when $Y\ge1$ the exponent two suffices in place of $7/3$.
When $Y<1$ use $A_\ell\ll_\epsilon D^{2+\epsilon}$, valid even
at the zero reduction. The cost relative to $r^{-1/2}H_r$ is
at most $(M/B)^7 D^2\ll (M^3/r)^{7/3}D^{-1/3}$ up to epsilon powers.

Since $D\asymp X/r$, factor out $X^{1/8}$ and sum (13) by the
Euler product. At a good power the exponent before $K^e$ is
$$
              -5e/8+\mu+\tfrac73(3\nu-e)_+ .
$$
It is at most $-1-e/50$ in every row of (10). For example at
$e=5$ the two values are $-9/8$ and $-31/24$.
Enlarge $S$ so $K\le p^{1/100}$ at all remaining primes.
The product converges absolutely, including at $S$, proving (12).

## Integral points

Every local zero can be approximated by smooth ones. Translate a
singular zero to the origin and write the equation as $Q_2+C=0$,
where $Q_2$ contains the nonzero square in $y$ and has no mixed
$y$ terms. If the nonsingular quotient of $Q_2$ is isotropic, solve
$Q_2(w)+t C(w)=0$ near a smooth null vector for small nonzero $t$
and use $tw$. Otherwise the rank is at most four over $\mathbf Q_p$.
Its kernel lies in the $x$ coordinates and has dimension at least four.
By (2) choose there a vector where $C$ or a first derivative is nonzero.
Perturb it along a general line to $w$ and take $-Q_2(w)w/C(w)$.
The numerator vanishes to order two and the denominator to order at
most one. The points are smooth by simplicity along their own lines.
This is the [local argument with a square](../../../../research/cubic-norm-strips/square-six.md#local-points)
using the active singular dimension.

After a rational scalar change we can suppose the lattice coset is
integral, containing a scalar subprogression, and clear denominators.
Assume local solubility. Include lattice index, scaling and approximation
primes in $S$. At each prime of $S$ take a smooth local point in the
desired open with $\det H\ne0$. Such points exist because projection
to $x$ is dominant, $F$ is geometrically irreducible, (2) holds,
and smooth local opens are Zariski dense. Use CRT to choose the
subprogression in (9) through sufficiently small boxes about these
points so all required valuations are fixed and all imposed conditions
hold. At other primes the substitution preserves integral solubility.
Thus $F'=0$ has smooth integral points locally everywhere.

Use $Q=P^{3/2}$, $f_P(z)=P^{-3}F'(P z_x,Q z_y)$ and
$f_\infty=W^3 C(z_x)+a W^2 z_y^2$. Choose a smooth nonnegative
compactly supported weight $w$, positive at a real zero of $f_\infty$
with $z_y\ne0$ and invertible Hessian. Such a point exists by (2)
and oddness. Take the support small enough that $\nabla f_P$ stays
away from zero and is uniformly bi-Lipschitz on an enlarged box
for large $P$.

Use [the smooth delta identity](../../nonary/circle.tex#L64-L121)
and Poisson summation as in
[the two-scale calculation](../../../../research/cubic-norm-strips/square-six.md#the-delta-formula).
The count of zeros of $F'$ weighted by $w(x/P,y/Q)$, divided by
$\gamma_Q P^{11/2}$ with $\gamma_Q\to1$, equals
$$
 \sum_{q\ll Q}q^{-7/2}\int_{\mathbf R} p(q/Q,t)
   \sum_{v,h}a_q(v,h) J_P(t,Pv/q,Qh/q)\,dt,                     \tag{14}
$$
where $J_P(t,\xi)=\int w(z)e(t f_P(z)-\xi\cdot z)\,dz$,
$e(s)=\exp(2\pi i s)$, and $p(x,t)\ll_N(1+x|t|)^{-N}$ tends
to one for $x\to0$ with $t$ fixed. Indeed the spatial factor is
$P^7 Q/q^8$, the delta normalization uses $Q^{-2}$ and the
complete sum is $q^{9/2}a_q$. On $1+|t|\asymp T$,
$$
             |J_P(t,\xi)|\ll_N T^{-4}(1+|\xi|/T)^{-N}
$$
by [integration on cubes of side $T^{-1/2}$](../../nonary/circle.tex#L144-L162)
in eight coordinates.

For the dyads $q\asymp X$, $1+|t|\asymp T$ put $V=XT/P$ and $U=XT/Q$.
Covering the $v$ boxes by translates of radius $B$, summing the rapidly
decreasing weights in $v,h$ and using (12) bounds the absolute
contribution in (14) by
$$
        O_{\epsilon,N}\big(
          X^{-1/24+\epsilon}(1+U)^{-N}T^{-3+\epsilon}(1+V/B)^7
                       \big).                                  \tag{15}
$$

Here $XB^7 X^{-7/2}=X^{-1/6}$. The cost $1+U$ from summing $h$
is absorbed by taking additional powers of decay. The height factor
in (12) costs at most $(XT)^\epsilon$ up to the same rapidly
decreasing tails, since $V,U\le XT$. The sum over dyadic $T$ is
bounded after removing $X^{-1/24+\epsilon}$, using
$$
        T^{-3+\epsilon}(V/B)^7=(X/Q)^{2/3-\epsilon} U^{4+\epsilon}.
$$
Thus the large $X$ tail is arbitrarily small uniformly in $P$.
For fixed $X$ the large $T$ tail is also uniformly small. In the
last display use $X/Q=U/T$ to keep a negative power of $T$
against the rapidly decreasing weight. For fixed $X,T$ each
nonzero frequency contribution tends to zero, with summable
majorants from rapid decay. This proves that the total nonzero
term in (14) tends to zero.

The series $\mathfrak S=\sum_q q^{-7/2}a_q(0,0)$ converges absolutely
by (12) including zero, and has positive Euler factors
$$
          \lim_{e\to\infty}
             p^{-7e}\#\{z\bmod p^e:F'(z)=0\bmod p^e\}
$$
by grouping characters by conductor and using smooth local points.
At zero frequency $J_P$ has rapid uniform decay by the nonzero
gradient. Fourier inversion and dominated convergence give the
asymptotic
$$
 \sum_{\substack{x\in\mathbf Z^7,y\in\mathbf Z\\F'(x,y)=0}}
 w(x/P,y/Q)
       =\left(\mathfrak S\int_{f_\infty=0}
           \frac{w}{|\nabla f_\infty|}\,dS+o(1)\right)P^{11/2}
$$
with a strictly positive constant. The local boxes were arbitrary.
Avoiding any proper closed subset in a smooth open at one prime
also gives Zariski density. This proves the theorem.

[Checks of the digit bounds and exponents](check_one_square.py)
include the two balancing inequalities in (6) and the closest
Euler-product margin at exponent eight. The argument here uses
the square coordinate at its natural length $P^{3/2}$.
When all eight coordinates occur in the leading form this saving
in the absolute bound is unavailable.

[simple]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/simplefactor.tex#L52-L66
[finite]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/passiveprojection.tex#L11-L70
[vertical]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/verticallevels.tex#L1-L137
[pila]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/strictcontact.tex#L65-L81
[flag]: ../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/flagsieve.tex#L45-L146
