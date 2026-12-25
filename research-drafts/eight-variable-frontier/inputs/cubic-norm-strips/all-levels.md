# Weak approximation for every surface of three cubes

## Theorem

Let $n$ be **any** nonzero rational number and
$$
       X:\quad x^3+y^3+z^3=nw^3,\qquad E=X\cap\{w=0\}.
$$
Scale $w$ rationally to make $n$ a cubefree integer.
Let $B$ be the primes other than three dividing that
integer. Consider any finite set of places containing
$B$ and three. A tuple of local points is in the
closure of $X(\mathbb Q)$ if and only if
$$
                     \delta_3(P_3)+\sum_{p\in B}\delta_p(P_p)=0
                             \quad\text{in }\mathbf F_3 .       \tag{1}
$$
At $p\in B$ use the reduction of $(x:y:z)$ on $E$
in primitive coordinates, and its [character evaluated
on $n$](cone-classes.md#theorem). At three use
$$
             \delta_3(P)=c_3(x,y)(n),\qquad
             c(x,y)=\zeta^2\frac{x+\zeta y}{x+\zeta^2 y},        \tag{2}
$$
where $\zeta$ is a primitive cube root of unity. Use
the [common Kummer and reciprocity convention](three-primes.md#the-character-of-an-actual-two-cube-representation)
at all places. Put $\delta_3=0$ when $n$ is a local
cube. Otherwise $(x,y)$ cannot vanish together at
three, and (2) is defined and locally constant.
The test works also for points at infinity and allows
arbitrary denominators at three. For an omitted place
allow its character to vary over its local image.

The conclusion describes the full closure in the
projective adelic points, since basic approximation
requests involve only finitely many places. It gives
density in the Brauer–Manin set, as follows also from
[the symbol below](#characters-on-a-chord). It does
not decide whether $w$ can be set equal to 1 in
**primitive integer coordinates**. That is the
remaining issue for the sum of three integral cubes.

### Inputs

The arithmetic input is the [four-prime construction](three-primes.md#which-dimension-to-use),
including its stated variation in local data. It uses
the [incidence theorem](etale-primes.md#incidence-theorem)
with the [Dedekind-zeta inputs](frobenius.md#inputs-and-ranges)
of OpenAI and Alpöge–Anonymous–Claude, and
[OpenAI, The Selmer converse for elliptic curves at
every prime, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026/main.pdf)
at 3 via [the two pairings](three-primes.md#the-second-descent).
The other inputs from this directory are
[good-place separation](good-secants.md#theorem),
[the cone operations](cone-classes.md#the-boundary-product),
[their lifting step](cone-lifts.md#lifting-the-classes)
and [the tangent disks at three](wild-disks.md).

## Characters on a chord

The [necessity proof at the level primes](cone-classes.md#necessity)
uses only $v_p(n)=1,2$ for $p\in B$. At a prime
$p\ne3$ outside $B$ the value of (2) on $n$ vanishes
by [the first and second local spaces](three-local.md#the-obstruction).
Global reciprocity therefore gives (1) for rational
points on the open where all ratios are defined
and $x^3+y^3\ne0$. If $n$ is a rational cube the
test is empty and [good-place separation](good-secants.md#theorem)
applies everywhere. Otherwise the rational points
outside that open are among the flexes at infinity.
They also satisfy (1), directly by reciprocity, or by
taking rational points on smooth pencil members
approaching the flexes as in [the multiple construction](good-secants.md#when-the-level-is-a-local-cube).
All characters in (1) are locally constant.

At each place the three character values on a
proper chord add to zero. At $B$ the formula
from the ratio agrees with the stated character on
a dense open by the same necessity proof. Over the
local field with $\zeta$ adjoined, restrict the two
linear forms $x+\zeta^{\pm1}y$ to a general line.
Their products over the three intersections, in a
common affine parameter, are up to the same factor
and cubes the two values of $F=x^3+y^3+z^3-nw^3$
at the respective linear roots. These values are
$z^3-nw^3$, norms from the cube-root extension.
Thus the product of (2) is orthogonal to $n$ under
the cubic Hilbert symbol. Restriction of degree
one or two detects the pairing. Use continuity for
the other ordinary chords. In particular each swap
of two of $x,y,z$ negates the character and adds
a constant, since it is reflection in a fixed flex.
Cyclic permutation adds a constant.

For a Brauer class inducing (1), take over
$\mathbb Q(\zeta)$ the symbol of (2) and $n$, then
corestrict to $\mathbb Q$. At any divisor where
one of the two linear forms vanishes the function
field of the divisor contains a cube root of $n$,
since $z^3=nw^3$ there. More explicitly, in the nontrivial cubic extension
the divisor of (2) is the sum of the three translates
of a divisor $D$ consisting of one numerator line
minus one denominator line. The cyclic algebra
extends over the surface. Indeed on the cubic
étale cover take the invertible sheaves associated
to $0,D,D+\sigma D$, with $\sigma$ generating the
cover group. Push down their direct sum, multiplying
the degree-$i$ term by the $\sigma^i$-translate of
the next factor and using multiplication by (2)
when the degree reaches three. This is associative
since (2) is invariant and identifies the sheaf of
the full orbit sum with the trivial one. On an
étale splitting with local bases it is the matrix
algebra, with the three idempotents and invertible
cyclic transitions. Either choice of generator
gives the required symbol up to sign. With matching Kummer
conventions the local invariant of its corestriction
is twice the character value up to one common sign,
by restriction and corestriction of the cup product.
This suffices for the Brauer–Manin statement, without
a calculation of the entire group.

## Starting the disks

By [independent replacement](good-secants.md#theorem)
it suffices to keep $B$ and three. If $n$ is a
cube at three we can omit three throughout. Change
sign to have $n\equiv 1,2,3,4\bmod9$ or $9\mid n$.
The case $3\bmod9$ was completed in
[valuation one](wild-disks.md#the-case-of-valuation-one).

For now require all the entries at $B$ to lie on
$E$. First aim at the requested entries **up to**
multiplication of $z$ by a cube root of unity
at each split prime. This ambiguity will be removed
before lifting off $E$.

### The prescription

At every $p\in B$ normalize a general target by
$z=-1$ and prescribe its first two coordinates,
so that $m_p=x_p^3+y_p^3=1$. At three choose the
pair in the cases below. In every case we exhibit
a local point with the given first pair, so $n$
belongs to the direct local space for $n m_p$.
The condition $H(n)=0$ of the four-prime construction
is exactly (1), since the other small primes use
[the data off the level](three-primes.md#the-other-primes-of-l).
At three divide a pair by a common power of 3
so its sum has valuation 0, 1 or 2. This preserves
the character, and the [fractional ideal construction](three-primes.md#local-factors)
permits the resulting denominators. Use case $e=0$
or 1 as prescribed there, according as the sum
functional on the product of local direct spaces
is nonzero or zero.

This produces rational points approaching each
specified first ratio $x:y$. Indeed the constructed
plane cubic $Z^3+mT^3=nW^3$ has rational points,
and $T\ne0$ since $n$ is a rational noncube.
Here $m$ is the constructed sum of two cubes,
locally the requested class. At three we use only
that the actual point has first ratio as close
as desired, with the specified cube class. The
remaining coordinates can be arbitrary on the
corresponding local fiber.

At $p\in B$ the [pencil multiplier](cone-classes.md#the-local-group-on-the-moving-sections)
on the section of fixed $x:y$ sends the local point
in the limit to a flex with $w=0$ while keeping
the ratio. This gives the stated ambiguity on $E$.
Take the multiplier $1+3k$ tending to zero on all
these pro-$p$ kernels and $k\to0$ at three. We
check next that the 3-adic point is preserved.
Apply this to each rational point before passing
to the compact limit for the ratio approximation.

### The group at three

The Jacobian of the moving section is $E_N$ for
$N=nm$ modulo cubes. When $v_3(N)=1$ or 2 in this
normalization the local group is pro-3. The same
holds for $N\equiv4\bmod9$ up to sign. In the
model $U^3+V^3=N t^3$, $U,V$ are units in primitive
coordinates. With $U=1$ the parameter $t$ runs over
$3\mathbb Z_3$ at valuation one or unit class 4,
and over $\mathbb Z_3$ at valuation two. This
follows from the unit cube criterion and the
residues of two cubes. The invariant differential
has constant absolute density as in
[the index argument](three-local.md#density-on-the-second-fiber-at-three),
so the groups are pro-3. On the torsor the
multiplier adds $k(3P-D)$, which tends to zero.
No condition is needed when three was omitted.

### When the valuation is two

Write $n=9u$. Start in [chart (1)](wild-disks.md#opposite-unit-coordinates)
with arbitrary $a$ and $b$ a unit. Prescribe the
pair $1,y$ there. Its sum
$$
                         m_3=9u b^3-27a^3
$$
has valuation two, so $N$ has valuation one
modulo three. Any local output with this first
ratio in the limit, normalized by $x=1$, has
integral $w$ by unequal valuations, $w$ a unit,
and $z$ divisible by three. The residue of $w$
is determined by $m_3/9\bmod3$ and that of $z/3$
by $m_3/9\bmod9$, since $w^3\bmod9$ is already
fixed. The normalization is available in the
limit since $(x,y)$ cannot vanish together.
Thus we get a point of the requested disk.
[The two tangent directions](wild-disks.md#opposite-unit-coordinates)
fill it without changing the boundary tuple at $B$.

### Noncube units

First take the opposite-sign chart with $h=3$.
For the first two vectors of (4) in
[the disk argument](wild-disks.md#chords-between-charts)
take any lifts $a,b$ with those residues. In
$$
                   m_3=27D,\qquad D=n b^3-a^3
$$
the valuation of $D$ is exactly one, since $n$
is a noncube unit. The normalized $N$ thus has
valuation one. For the third vector take $D=n$
at level $2\bmod9$, and $D=1$ at level $4\bmod9$.
These are realized by $(a,b)=(0,1),(-1,0)$
respectively. In both cases $N$ is of unit class 4.

Every local output with the limiting first ratio
has $z=3a',w=3b'$ with $a',b'$ integral. Indeed
a difference $n b'^3-a'^3$ with a negative minimum
valuation of the two variables has negative order,
since cancellation of the unit terms gains at most
one power of three. Reduction of $D$ modulo 9
now fixes the requested residues in all three cases.
For the first two, cancellation forces nonzero
residues with $a'=nb'\bmod3$, and their simultaneous
negation changes the nonzero value of $D\bmod9$.
For $n\equiv2,D=n$ the only possibility is
$(0,1)$ modulo three, and for $n\equiv4,D=1$ it
is $(-1,0)$. Thus [the tangent argument](wild-disks.md#opposite-unit-coordinates)
fills the three disks.

For the integral chart at level $2\bmod9$ use
$x=y=1$, so $m_3=2$ and $N$ has unit class 4.
After $x=1$ the equation $nw^3-z^3=2$ forces
integral coordinates by the same valuation argument,
and $w\equiv1,z\equiv0\bmod3$. This one point
[generates the chart](wild-disks.md#the-integral-chart-at-level-two-modulo-nine).
All these starting charts have $\delta_3=0$.

### A cube at three

Here we omitted the 3-adic component. Use the pair
$1,1$ at three. The local class of $n$ is zero,
so there is no restriction there in the prescription.

## Removing the boundary ambiguities

At a split prime of $B$ write $\sigma(x:y:z)=(x:y:\zeta z)$
on $E$, and at every $p\in B$ write
$H_p=\ker\delta_p$ on $E(\mathbb Q_p)$.
The ambiguity at a split place changes an entry
by an element of $H_p$ since (2) is unchanged by
$\sigma$. The change may be nonzero even on an
input with zero total character. In particular
with just one tame prime and a cube at three,
one cannot assume the availability of an auxiliary
point with nonzero character there.

We claim that translations by **every** element
of $H_p$ are available on attainable boundary
tuples, supported at $p$ alone. Fix one zero-character
starting disk at three, or omit three when appropriate.
For valuation two take $\bar a=0,\bar b=1$.
For a noncube unit take the first disk of (4).
It has been proved that for any tuple in
$\prod H_p$ some version up to the split rotations
occurs with **every** point of this disk. In the
proof the disk was filled after choosing the
version, so we can keep that version fixed.
Tuples with $z=0$ at a boundary place follow
by compactness, approximating within $H_p$.

First, at a split $p$ all translations by $3H_p$
are available. Use the [two tangent choices and
the conjugate tangent chord](cone-classes.md#translating-at-just-one-prime)
at an attainable representative of $A\in H_p$,
with the other entries general in their kernels
and in the disk at three. These give $3A'$ and
$3\sigma A'$ for the attained $A'=\sigma^i A$,
and hence $3A$ by $1+\sigma+\sigma^2=0$.
The construction there requires no nonzero
character among the auxiliary data. Generic
nonzero coordinates and ordinary chords suffice.

Next take the other tame boundary entries all
equal to $O=(1:-1:0:0)$ and the chosen entry
arbitrary in $H_p$. A representative $A'$ is
attainable. So is the all-$O$ tuple with the
same component at three. The two-center operation
therefore gives translation by $A'$ alone. At
an inert prime this already gives the claim.
At a split prime let $G$ be the subgroup generated
by all those available translations and $3H_p$.
Then
$$
                   H_p=G\cup\sigma G\cup\sigma^2G .
$$
Modulo $3H_p$ this is a finite vector space over
$\mathbf F_3$, since multiplication by three is
invertible on the formal pro-$p$ kernel. Three
proper subspaces cannot cover it. Each has at most
a third of the elements and they share zero.
Thus $G=H_p$.

In using these translations one can first work
with general input tuples. At the common centers
$O$ the only excluded boundary input for inversion
is $O$ itself, since it is a flex. At the chosen
prime any fixed finite composition of boundary
translations excludes only finitely many inputs
by the elliptic chord rule. At three choose the
common entry in the open disk away from the
point and polar quadric to be avoided. The
conjugate construction uses the same open choices
as in [the boundary proof](cone-classes.md#translating-at-just-one-prime).
Equivalently, to correct a varying error in $H_p$,
use a fixed finite list of representatives modulo
$3H_p$ and two translations by $3H_p$ with variable
summands. Splitting the latter permits avoiding
coincidences. The inputs before correction are
dense up to a finite set of rotations of the
requested tuples, so finite exceptional equations
for the fixed list can be avoided for **every**
version by first varying the requests. Then take
limits. This also justifies translations of
tuples with zero coordinates.

We now have exact boundary tuples for all the
starting disks with (1), since the remaining
errors belong to $H_p$. Rotate the three coordinates
cyclically everywhere to obtain the rotated disks.
This preserves (1), because rotation adds the
characters of a rational flex and their sum vanishes.
Apply [the mixed-chart chords](wild-disks.md#chords-between-charts)
to fill all the remaining disks. When $B$ is
nonempty every needed character sum is available
by surjectivity at a tame prime. When $B$ is empty,
the only case still in this step is $n=\pm9$,
covered by the zero-character calculation there.
This completes the result on the boundary at $B$
with all allowed 3-adic inputs.

## Off the boundary

We spell out the changes to [the cone lifting proof](cone-lifts.md#lifting-the-classes)
because a 2-primary component at three and a
restricted choice of auxiliary centers can both
matter.

### Available reductions

To obtain any permissible boundary reduction at
one prime as an auxiliary center, balance its
character at another tame prime or at three.
At three all three characters occur already on
$E(\mathbb Q_3)$ if $n$ is a local noncube.
For a unit use the three rotated charts, and for
valuation two set $b=0$ and vary $a$ in (1) of
[the disk calculation](wild-disks.md#character-on-these-disks).
Valuation one has already been treated separately.

The only restriction therefore occurs when $B=\{p\}$
and $n$ is a cube at three. Here $p\equiv\pm1\bmod9$,
and only the kernel on $E(\mathbf F_p)$ is available.
Use that kernel in place of the whole group in
[the transverse choice](cone-lifts.md#residue-fields-with-a-nonflex).
The argument there works whenever the subgroup
has more than 33 elements, hence for $p\ge127$
by Hasse's inequality and index three. Below this
bound [the check](wild_cubes.py) gives the following
minimum numbers of admissible $T$ over targets in
the kernel.

| $p$ | 17 | 19 | 37 | 53 | 71 | 73 | 89 | 107 | 109 |
|---|---|---|---|---|---|---|---|---|---|
| kernel size | 6 | 9 | 9 | 18 | 24 | 27 | 30 | 36 | 36 |
| minimum | 2 | 0 | 0 | 6 | 8 | 15 | 12 | 14 | 8 |

At 19 and 37 the kernel consists exactly of the
nine flexes. The kernel used in the check is
$(1-\sigma)E$ at split primes by [the image
calculation](cone-classes.md#removing-the-last-ambiguity).
At inert primes it is $3E$ since the residue
3-torsion consists of the three rational flexes
and the kernel has index three.

At every prime with a transverse choice use
[the tangent parameter and Hensel lift](cone-lifts.md#residue-fields-with-a-nonflex)
unchanged. Its two centers have identical entries
at three and the other tame primes. It uses no
multiplier on the target tuple.

### Flex reductions

Consider now 2, 7 and 13, and the two exceptional
singleton cases 19 and 37. We will first lift a
boundary tuple with its 3-adic entry on $E$ if
that place is retained. A general such entry is
a flex **on each coordinate pencil** fixing a
ratio among $x,y,z$ because $w=0$. All the
multipliers therefore fix it. This avoids having
to annihilate the pro-2 kernel at two while
preserving a possible 2-primary component of
a moving group at three.

For the auxiliary unit fourth coordinate in
[the small-prime proof](cone-lifts.md#a-unit-value-in-the-fourth-coordinate)
take $m_p=n$ and permute as there so the chosen
flex has $z=0$. At three choose zero-character
data. If omitted take the equal pair. For
$v_3(n)=2$ use the disk with $\bar a=0,\bar b=1$.
For a noncube unit use the first disk of (4),
with $\bar a=n\bar b\ne0$. The prescribed first
ratio forces those disk residues, as above. In
the second case all three pairs in the resulting
3-adic chart have a cube sum of unit class 1 or
valuation one modulo three. More precisely, the
opposite units give valuation one modulo three
and each other pair has unit cube sum after
normalization. In the valuation-two case the
opposite units give valuation two and the other
pairs give unit cube sums. Thus in the latter
case the Jacobians have valuation one or two.
For a noncube unit the only extra issue is
a pencil with unit cube sum and twist of unit
class 2. There the actual point has $w$ divisible
by 3 in the primitive normalization of
$U^3+V^3=N t^3$ with $t=w$ up to a unit.

In that last situation the disk $t\in3\mathbb Z_3$
at $U=1$ is a pro-3 subgroup. Indeed
$V=-(1-Nt^3)^{1/3}$, and the slope of a chord
between two points in the disk in the $(t,V)$
chart is divisible by three, by the binomial
series in $t/3$. The residual $t$ is also
divisible by three by the sum of roots in
$1+(\alpha+\beta t)^3-Nt^3=0$ with $3\mid\beta$.
The inverse exchanges $U,V$, preserving the disk.
The same invariant differential index calculation
as above gives the pro-3 assertion. This proves
that the auxiliary multiplier producing the
boundary center $V$ from $U$ in the small-prime
argument can preserve the 3-adic entry in every
case, including at two.

All flexes used in those constructions are
available. In the singleton cases 19, 37 every
one belongs to the kernel. The small changes
of center use two boundary points of identical
reduction, and can always be balanced elsewhere
or are already in this kernel. Apply the
[rotation and pencil argument](cone-lifts.md#a-small-change-of-center),
including [both dyadic parities](cone-lifts.md#at-2-with-v_2n1).
It now gives arbitrary lifts over every permissible
flex with the chosen common entry on $E$ at three.
At other tame places we can keep general boundary
entries fixed. The common centers in the unit
step can avoid chord exceptions on $E$ at three
by varying the 3-adic boundary input in its open
character class on that curve. For fixed center
the excluded point or tangent plane cuts out only
finitely many points of $E$. All limits are taken
after the two-center operations have cancelled
at the other places.

### Transferring those lifts

For an arbitrary target tuple start with its
3-adic component and boundary lifts of the
requested tame reductions, already available.
At a flex prime let the current entry be $J$,
the desired entry $D$, with the same projected
reduction $R$. Choose a different available
flex $R'$ and $V$ on the boundary over $R'$.
Put
$$
                 S=\tau_V(J),\qquad U=\tau_D(S).
$$
The three projected intersections are distinct,
since the reductions are flexes and $R'\ne R$.
Hence $U$ is a lift over $R'$. The preceding step
supplies both $U,V$ with the same other entries,
using a common boundary point at three if needed.
Their composite $\tau_U\tau_V$ changes $J$ to
$D$ and fixes everything else. Generic common
boundary choices avoid the finite chord exceptions,
and one takes limits for exceptional targets.
This step uses no multiplier on the arbitrary
3-adic point. It applies successively at every
flex prime. Together with the transverse lifts
this finishes (1).
