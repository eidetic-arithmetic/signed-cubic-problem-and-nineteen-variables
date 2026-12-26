# Two binary cubics over a number field by quadratic base change

## Theorem

Let $k$ be any number field **without** a primitive cube root
of unity. Let $f_1,f_2$ be separable binary cubic forms over
$k$, and let $\chi_i$ be the quadratic character of the splitting
algebra of the two factors of the Hessian of $f_i$. Use $s$ for
the character of $k(\zeta_3)$. If
$$
                        \chi_1\chi_2\notin\{1,s\},                 \tag{1}
$$
then
$$
                      f_1(X,Y)=f_2(Z,W)                          \tag{2}
$$
has a projective point over $k$ if and only if it has points
over every completion. This includes the case where one of the
two cubics is irreducible cyclic. There is **no parity test**
at the primes above three or at the real places.

If both forms are irreducible, choose any finite set of places to be preserved,
with local common values specified modulo cubes at locally
soluble fibers. Over a **single quadratic extension** splitting
these places we can realize the specified classes and infinitely
many common-value classes. The last chord gives existence
over $k$. This last step need not preserve the prescriptions.

The new input is [OpenAI, Finiteness of Tate–Shafarevich groups
of abelian varieties over number fields, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf).
It applies to both auxiliary elliptic curves **over the new
number field**. A linear factor already gives a point over $k$. We can
therefore assume irreducibility from now on.

## The field change

Over the Hessian algebra write
$$
 f_i=a_i L_i^3+\bar a_i\bar L_i^3,\qquad
 A_i=a_i\bar a_i,\quad u_i=\bar a_i/a_i,
$$
by [the binary coefficient calculation](binary-cubics.md#two-different-hessian-fields).
A common value $m$ gives two marked fibers with parameters
$M_i=A_i m$. Fix a set $S$ of places containing all requested
places, the infinite ones, those above two and three, quadratic
ramification, and all coefficient, mark and model exceptions.
At these places choose $m_v$ giving local points on both
fibers. This is possible since a local point on (2) can be
moved off the zero-value divisor by smoothness. Outside $S$
unit parameters work by good reduction of the plane cubics.

Take a quadratic extension $K/k$ split at all of $S$ and
disjoint from the compositum of the three quadratic algebras,
for example by prescribing ramification at a fresh odd prime.
All the character relations persist, and an irreducible
binary cubic stays irreducible. Use the same notation over $K$
and the copied data at the two places over each old place.
No conditions at primes of new ramification are needed,
since a good reduction model stays good. All global
calculations below, until the last chord, are over $K$.

## The orientation and the parity

For each side set $\gamma_i=\chi_i$ unless $\chi_i=s$,
in which case put $\gamma_i=1$ and call the side dual.
Let $b_i$ be one on a dual side, zero otherwise, and let
$h_i=[\gamma_i=1]$. The characters $\gamma_1,\gamma_2$
are distinct, neither equals $s$, and $s$ together with
the nontrivial $\gamma_i$ are independent.

Use the isogeny
$$
 E_{M}^{\gamma}\xrightarrow{\lambda} B_{M}^{\gamma},\qquad
 E_M:X^3+Y^3+MZ^3=0,\qquad B_M:y^2=x^3+16M^2
$$
with kernels for the two directions
$U=\mu_3\otimes\gamma$, $U^*=\mathbf F_3\otimes\gamma$.
Use $S_i,S_i^*$ for the two isogeny Selmer groups.
The quotient and [fiber computation](binary-cubics.md#the-twisted-spaces-and-a-finite-balance-test)
work over any number field. A direct mark lies in $S_i$
if its local fibers are soluble. For a dual side the same
test puts it in $S_i^*$ by
[the switch](dual-cubics.md#why-the-switch-is-allowed).
Indeed $E_M$ has equation $y^2=x^3-432M^2$, with
$-432=16(-3)^3$, and the kernel characters are distinct.
In this case write $z$ for the mark, an order-three
character of $K$. All marks are nonzero by irreducibility.
There is at most one dual side.

Use the prescribed local conditions at $S$ and unramified
conditions elsewhere for now. With $J_{i,v}$ the unit
conditions and $W_{i,v}$ the given Kummer spaces, the
initial difference of dimensions is
$$
 d_i^0=\sum_{v\mid\infty}[\gamma_i|_{K_v}=1]-h_i
       +\sum_{\substack{v\in S\\v\text{ finite}}}
                          (\dim W_{i,v}-\dim J_{i,v}).             \tag{3}
$$
For the everywhere-unit conditions use the
[ideal and duality argument](binary-cubics.md#dimension-identity)
over the quadratic algebra. On the $\gamma_i$ part the
3-torsion of the ideal class group cancels the dimension
of its unramified dual. The units give the first two
terms by Dirichlet's unit theorem. In the split case use
the units of $K$. Otherwise take anti-invariants. There
is no extra unit torsion because $\gamma_i\ne s$.
Replacing the local spaces changes the difference by
the differences of dimensions, by the annihilator argument
there, using [Morgan–Smith, Proposition 3.5 and Proposition 6.1](https://arxiv.org/abs/2103.08530).
This proves (3). In particular
$$
                              d_i^0-h_i\equiv0\pmod2.             \tag{4}
$$
All local terms were doubled. This is the point of the
quadratic extension.

## The parameter ideal

Add distinct new primes $\ell$ with
$$
     s(\ell)=-1,\qquad\gamma_1(\ell)=\gamma_2(\ell)=1,
        \qquad z(\ell)=0\quad\text{if present}.
$$
Prescribe valuation one modulo three for $m$ there.
Each direct local space becomes the entire one-dimensional
valuation space instead of zero. The dual space becomes
zero instead of the entire unramified character space.
This is the [valuation calculation](joint-descent.md#local-spaces)
over a local field of residue size $2\bmod3$.
All direct marks are units and all marks survive.

Take enough such primes to reduce each dual group to
dimension $b_i$. Indeed any class we want to remove
restricts to a nonzero homomorphism over the multiquadratic
compositum by restriction and corestriction. If $z$ is
present we can take a class independent of $z$, either
by its different character or by choosing a complement.
The independent homomorphisms give simultaneous control
on the prescribed Frobenius coset, since the coefficients
of both have trivial action there. Thus Chebotarev can kill
that class while preserving $z$. The dual spaces only shrink.

Here one must also arrange a **principal cube class**,
since the primes need not be principal. Take $x\in K^\times$
in the required classes at $S$, and let $I$ be its principal
ideal with the factors in $S$ removed. Take a ray modulus
supported at the finite part of $S$ deep enough that
congruence to one implies being a local cube there.
Require the product of the new primes to equal $I$ in
the ray class group modulo cubes. The corresponding field
has elementary abelian 3-group and is disjoint from the
quadratic data. If $z$ is present include its conductor.
It evaluates to zero on $I$. In fact $M_i$ is always a direct
local Kummer class for the untwisted orientation $\gamma_i=1$
of the dual side. Hence $z_v(A_i m_v)=0$ at $S$ by local
duality. Also $\sum_{v\in S}z_v(A_i)=0$ by reciprocity,
since $z$ is unramified and $A_i$ a unit elsewhere.
Therefore $z(I)=-\sum_{v\in S}z_v(x)=0$.

Add spare primes and one final correcting prime by
Chebotarev so that the total number $r$ is large and
odd. The product condition gives
$\prod\ell=I(y)\mathfrak a^3$ outside $S$ with $y$
a local cube at $S$. Set $m=xy$. All unwanted valuations
are multiples of three and can be removed **locally**
by cube changes. We now have
$$
               \dim S_i=d_i^0+r+b_i,\qquad \dim S_i^*=b_i.       \tag{5}
$$

## The last variation

Take $V_i=S_i$ if $\gamma_i\ne1$. If $\gamma_i=1$ take
the kernel in $S_i$ of valuation modulo three at a spare
prime. This removes the line of $M_i$, keeping any direct
mark. Thus
$$
             \dim V_i=d_i^0+r+b_i-h_i\equiv1+b_i\pmod2.
$$

We detail why one more prime can make the Cassels–Tate
forms on both $V_i$ arbitrary. Use the torsion basis
and primitive in [the cochain formula](joint-descent.md#normalization-and-the-correction-cochain)
with both basis vectors twisted by $\gamma_i$. The
correction $d\theta_{ab}=a\cup b$ exists for every pair
in the same space. Indeed the cup has trivial coefficients.
At places without $\zeta_3$ it vanishes in cohomology by
local duality. At places containing $\zeta_3$ the isogeny
over the local field identifies with $1-\zeta_3$ up to
an isomorphism of the target, since that endomorphism has
the same kernel. Its dual corresponds to $1-\zeta_3^2$,
an associate. Hence the local images are self-annihilating
under the degree-three pairing by Morgan–Smith, Proposition
6.1. This applies unchanged to the quadratic twist, and in
particular at places **above three** where a one-dimensional
argument would be invalid. Restriction to $K(\zeta_3)$,
the Brauer injection and corestriction give global vanishing.

Enlarge the list of old places to contain the supports
and ramification of all cochains used for bases of the
$V_i$, all auxiliary primes and model exceptions.
Choose a new prime $q$ with $s(q)=1$ and $\gamma_i(q)=-1$
for nontrivial $\gamma_i$. Ask that $q$ be trivial in the
ray class group modulo cubes for the enlarged list. We can
then multiply $m$ by an element $w$ which is a cube at all
old places, has valuation one modulo three at $q$ and zero
modulo three elsewhere. This preserves $z$ at $q$.
When $\gamma_i=1$ prescribe in addition the Kummer
functional on $S_i$ equal to the spare valuation.
It is compatible with the ray condition, since on
the multiquadratic compositum this Kummer group has
nontrivial character $s$ and so contributes no abelian
quotient over $K$ of order three.

For $\gamma_i\ne1$ local cohomology at $q$ is zero.
For $\gamma_i=1$ subtract a multiple of $M_i w$ to
remove the valuation at $q$. The resulting class lies
in the old $S_i$ and is a cube at $q$, exactly the
space $V_i$. Thus the new direct space is
$V_i\oplus\langle M_i w\rangle$ in this case.
Dual dimensions are unchanged by (3), since the old
and new local spaces at $q$ have equal dimension.

As in [the joint variation](binary-cubics.md#a-common-variation-prime),
on the multiquadratic compositum the two basis lists have
distinct characters $s\gamma_i$ and are jointly independent.
For a pair $a,b$ the change in its primitive on multiplying
a lift by a commutator $[g,h]$ is
$$
                            -a(g)b(h)+a(h)b(g).
$$
One can change each pair alone by choosing dual basis
vectors, preserving the ray and Kummer conditions. At $q$
the pairing change is minus the primitive evaluated at
Frobenius in the untwisted case, and at squared Frobenius
divided by two in the inert case with the same sign.
In that case conjugation negates both coordinates so
the commutator change doubles before the division.
This is exactly [the local comparison](joint-descent.md#comparing-twists),
after unramified quadratic restriction when needed.
The extra valuations divisible by three give zero
by unramified comparison. All the data factor through
one finite extension, so Chebotarev realizes the result.

## Rational points and descent

Prescribe radical the line of $u_i$ on a direct $V_i$
and a nondegenerate form on a dual $V_i$, possible by
the displayed parity. The twist line, when present,
always belongs to the radical. By
[Morgan–Smith, Theorem 1.3 and §6.1](https://arxiv.org/abs/2103.08530)
as in [the switched exact sequence](dual-cubics.md#why-the-switch-is-allowed),
the full 3-Selmer dimension of the final $B^{\gamma_i}$ is
$$
                   b_i+(1-b_i)+h_i=1+h_i.
$$
Its rational 3-torsion has dimension $h_i$, since the
quotient character $s\gamma_i$ is nontrivial.
Theorem 1.1 of the OpenAI paper cited above gives finite
$\Sha$ over $K$. The perfect alternating pairing forces
the dimension of its 3-torsion to be even and therefore
zero. On the direct side the marked radical class is
the projection of a rational Kummer class. A dual mark
in the dual space is also rationally soluble by this
vanishing. Thus both plane cubics have points and their
last coordinates are nonzero by irreducibility.
The final primes give infinitely many distinct classes.

Finally a point on (2) over $K$ is rational or joins
its conjugate by a $k$-line. If that line is contained
in the surface take any $k$-point on it. Otherwise its
residual intersection has degree one. This proves the
claim over $k$.

Run `python3 -B number_field_pair.py` and
`python3 -B cubic_pairings.py`. The checks cover 224
character pairs, 6,048 parity and dimension cases, the
central change on all 729 pairs in one Heisenberg group,
and the cochain and torsion identities.
