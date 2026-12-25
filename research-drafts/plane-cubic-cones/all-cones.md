# The plane-cubic obstruction has a terminating test in every rank

## Theorem

Let $k$ be any number field. For a smooth plane cubic $C/k$
one can decide whether $C(k)$ is nonempty and compute the
**joint** image of $C(k)$ under any finite set of reductions
of projective coordinates modulo arbitrary prime powers.
Bad reduction is allowed. The same holds for any specified
finite clopen partitions given by local field formulas at
finite places.

Consequently the integral zero problem on **every translated
ternary cubic cone** over $\mathbb Q$, on any full lattice
coset, is decidable. The result also applies in higher dimensions
after taking the image by a surjective affine map to three
coordinates. The entire smooth-base cone class in
[A40 §§1,3](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Cone-Sha-Obstruction.md)
is decided. This removes the high-corank qualification in A40.3.

The new input is [OpenAI, *Finiteness of Tate–Shafarevich groups
of abelian varieties over number fields*, December 19, 2026,
Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf).
It states that $\Sha(A/k)$ is finite for **every** abelian
variety over **every** number field. Its Corollary 1.10
gives one algebraic Brauer class with invariant sum $1/3$
for a locally soluble plane cubic without a point, since
the period then equals three. Corollary 30.6 identifies
the modified adelic closure. Here is how to turn finiteness
itself into a stopping rule for the specified input, without
an order bound or an analytic rank computation.

## The two finite images

Use $E=\operatorname{Pic}^0(C)$. A line section $H$ gives a map
$$
                   C\longrightarrow E,\qquad P\longmapsto 3P-H .
$$
Its fiber at zero is the $E[3]$-torsor of flexes.
The class $c$ of this torsor maps to $[C]$ in $H^1(k,E)$
using the action by translation. Indeed an origin at a flex
identifies the map with multiplication by three and the
change-of-origin cocycle is the flex cocycle.
These data are effective. One can take any geometric flex,
use the Weierstrass model with that origin over a splitting
field, and descend the elliptic curve by the induced origin
preserving isomorphisms. Equivalently compute the Jacobian
by solving for a Weierstrass model and an isomorphism over
the flex field with the translation descent identities.
The search terminates by the Jacobian construction. The
flexes are cut out by the cubic and its Hessian in
characteristic zero.

First check local solubility at the archimedean and bad
places, using the smooth special fiber and the Hasse bound
at the rest. In the locally soluble case $c\in\mathrm{Sel}_3(E/k)$.
For positive $m,d$ the two Kummer sequences fit into
$$
\begin{array}{ccccc}
 E(k)/mdE(k)&\longrightarrow&\mathrm{Sel}_{md}(E/k)
               &\longrightarrow&\Sha(E/k)[md]\\
 \downarrow&&\downarrow [d]&&\downarrow [d]\\
 E(k)/mE(k)&\longrightarrow&\mathrm{Sel}_{m}(E/k)
               &\longrightarrow&\Sha(E/k)[m] .
\end{array}
$$
Both rows are short exact with zeros suppressed. The first
vertical arrow is projection. The other two come from
multiplication by $d$ on the torsion and on $E$, respectively.
Thus the middle image contains all rational Kummer classes.
Once $d$ kills $\Sha(E/k)[md]$ this image is **exactly**
the rational Kummer image. For each $m$ the choices $d=j!$
eventually work by Theorem 1.1.

1. With $m=3$ it suffices to take $d=3^j$. Run a search
   for $C(k)$ alongside these finite computations. Stop
   negatively if $c$ is absent from the image. If $C(k)$
   is empty, $[C]\ne0$, so this will happen. If a point is
   found, use it to identify $C$ with $E$.
2. Find $m$ such that adding $m E(k_v)$ preserves every
   requested cell at each specified $v$. Test successive
   factorials by local quantifier elimination, using the
   algebraic addition law. The stabilizer of a clopen
   partition under translation contains an open subgroup
   by compactness and continuity, hence has finite index.
   This proves termination even at bad places. For this $m$
   compute the middle images with $d=j!$ while enumerating
   $E(k)$ and their classes in $\mathrm{Sel}_m$. Stop when
   **all** classes of one middle image have appeared. Those
   representatives give exactly the required joint list.

The second step avoids a separate computation of generators
of the Mordell–Weil group. It also works with archimedean
component conditions. Neither step stops on the mere
stabilization of two successive images.

### Effectivity of the finite calculations

For clarity, arbitrary Selmer levels here can use brute-force
finite descent. For level $n$ take $S$ containing the
archimedean places, those above $n$, and bad reduction.
At every other place the local Kummer image is the unramified
subgroup. Properness and the finite étale multiplication
cover give inclusion. The reverse follows on the special
fiber because Frobenius minus identity on an elliptic
curve over a finite field is a separable isogeny and hence
surjective on geometric points, and reduction of local
points is surjective. The same good reduction argument
shows the module is unramified.

Enumerate the Galois splitting fields of the torsion and
a torsor together. Their degrees are bounded by
$|E[n]|\,|\operatorname{Aut}(E[n])|$ over $k$, by the
affine action. They are unramified outside $S$.
This is an effective finite Hermite enumeration. For instance
the different exponent of a local extension of ramification
index $e$ is at most $e-1+e v(e)$ with the base valuation
normalized. This follows after the unramified part by
differentiating an Eisenstein polynomial of a uniformizer,
since the nonzero derivative terms have distinct valuations
modulo $e$. Thus the absolute discriminants are bounded.
A bounded discriminant and degree bound an integral basis
in the Minkowski embedding by successive minima, since every
nonzero algebraic integer has a conjugate of modulus at
least one. Enumerating bounded multiplication tables or
bounded primitive-element polynomials suffices.

Compute cocycles and coboundaries on these finite groups,
comparing on composita. A local membership test for a
cocycle $z_\sigma$ is existence of a point $R$ over the
corresponding local splitting field with
$\sigma R-R=z_\sigma$ on the decomposition group. This is
a finite local field formula by restriction of scalars.
If there is a geometric solution it is already fixed by the
kernel since the cocycle vanishes there. Rational Kummer
classes are found by adjoining division points. This gives
all the finite computations used above.

## The integral test

After taking the image lattice and clearing denominators,
write the condition as $C(X)=0$, $X\in a+\Lambda\subseteq
\mathbb Z^3$ with $m\mathbb Z^3\subseteq\Lambda$.
If zero belongs to the coset, it works. Otherwise a solution
is an integer multiple of the primitive vector on a rational
direction. At $p^j\parallel m$ take projective coordinates
primitive at $p$ and ask whether a scalar multiple belongs
to $a+\Lambda$ modulo $p^j$. This test is invariant under
a unit change of coordinates representing the same point.
It is clopen, including at bad primes. The joint list above
decides whether one direction passes all the tests. Its
primitive integer representative then admits a single
integer multiplier by CRT. The multiplier can be taken
nonzero. This also proves the assertion for an affine
map, since any vector in its image coset has an integral
preimage in the original coset by integer linear algebra.

For a singular base one can factor over the algebraic closure.
Rational points on nonrational components lie in intersections
with conjugates, a finite computation for distinct plane
components. Rational lines and conics have the usual linear
and quadratic tests and weak approximation when soluble.
An integral geometrically irreducible singular plane cubic
has a unique singular point, hence a rational one. Test it
separately and use lines through it to parametrize the smooth
locus, applying weak approximation on the parameter line.
Here integral for a curve means reduced and irreducible.
A vertex at infinity for a ternary affine equation instead
gives an inactive coordinate and the two-variable decision,
as in A40 §3.

## Checks and scope

Run `python3 -B all_cones.py`. This checks 6,828 transitions
on finite abelian groups, including survival at two levels,
and 16,939 primitive residue vectors. The multiples of
$(3,5)$ on $y^2=x^3-2$ have 1,596 simultaneous reductions
at $5,7,11,13$, strictly fewer than the product of the
four individual orbit sizes. These are finite checks of
the algorithm's logic, not a general implementation of
Selmer groups.

An arbitrary affine cubic surface can have infinitely many
different plane cubic sections. This proof supplies no bound
on the first soluble section. Even knowing every rational
point of a projective closure up to any prescribed finite
congruence test still leaves the unrestricted denominators
of a general affine point.
