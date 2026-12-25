# Avoiding exceptional reductions on a smooth projective cubic

## Lemma

Let $Y$ be a smooth projective cubic over $\mathbb Q$ of
dimension at least three, with a rational point. Assume
weak approximation at the finite places. Let $Z\subset Y$
be closed of codimension at least two, with a fixed integral
model off a finite set $S$ containing infinity. One can
approximate specified open local data in $Y$ at the finite
places of $S$ while avoiding $Z$ **in reduction at every
other prime**, provided such local points exist at each of
them. One may impose any nonempty Zariski open condition
over $\mathbb Q$.

In dimension at least five the approximation hypothesis
follows from [the finite-place theorem](finite-seven.md#theorem).
In this formulation the lemma proves arithmetic purity of
strong approximation off infinity. The proper ambient
variety is important. We give the details extending
[the finite-exception construction](smooth-secants.md#avoiding-exceptional-reductions-while-retaining-neighborhoods)
to arbitrary closed sets of this codimension.

### A general extra chord

Write $L_x=dG_x$ for the polar of the equation $G$ of
$Y$. At two points $a,z$ use
$$
        \sigma_a(z)=[L_a(z)z-L_z(a)a].
$$
This is symmetric as a projective map, gives the third
point on the chord and is a birational involution in
either variable when the other is fixed. Indeed the
two tangency conditions are proper by smoothness and
the degrees. Off both, the chord has three distinct
points and the operation is its own regular inverse.

Fix a dominant rational map $\Phi:\mathbb P^N\dashrightarrow
Y$ over $\mathbb Q$, for example the
[conjugate tangent map](smooth-secants.md#conjugate-tangent-sections).
Represent it by a primitive integral tuple with common
polynomial factors canceled. For a **general** $a\in Y$
the raw tuple for
$$
                         \psi_a=\sigma_a\circ\Phi
$$
meets the cone over $Z$, including the zero vector,
only in codimension at least two in parameter space.

To prove this, the base locus of $\Phi$ already has
that bound. For fixed $z=\Phi(s)$ consider centers $a$.
On transverse chords, a forbidden output costs at least
two conditions by the involution. When $L_a(z)=0$
alone the output is $a$, so again it costs at least two.
When $L_z(a)=0$ alone the output is $z$. Here $z\in Z$
costs at least one condition on $s$ by dominance, and
the tangent hyperplane costs one on $a$.

If both vanish, the tangent section $Y\cap\{L_z=0\}$
is geometrically integral. Its singular locus is finite
by the finite Gauss map and a reducible or nonreduced
section here would have a positive-dimensional singular
set. Thus the quadratic $L_a(z)$ imposes another
condition unless identically zero on that hyperplane,
by degree. The exceptional $z$ where it vanishes
there form a proper subset. Indeed this is vanishing
of the second fundamental form, impossible at a general
point by separability of the finite Gauss map. Thus the
lost condition is recovered on $s$. All the incidences
have codimension at least two on the product.
Projection to a general $a$ proves the claim.

### Local requests and all remaining primes

At all sufficiently large primes the fixed tuple for
$\Phi$ gives a dominant reduction. Dominance follows
for example by reduction of a nonzero differential
minor. For **any** rational $a$ in primitive integral
coordinates the raw composite tuple also gives a
dominant reduction there. Indeed the reduced cubic
is smooth and the chord map with any of its points
is birational by the same two tangent tests. The
reduced $Z$ is proper. There is a residue parameter
with nonzero tuple avoiding $Z$, uniformly in $a$,
by the degree bound on the composed equations and
the elementary polynomial bound over the finite field.
One may include a projective coordinate of the tuple
to force nonvanishing. Work in a fixed affine parameter
chart. This gives a common finite list of exceptions
**before** the choice of $a$.

Enlarge $S$ to include these exceptions, imposing the
required good reduction on the points at any added
primes by open conditions. At each finite prime in
this list choose local targets $y$ and parameter values
$s$ with $z=\Phi(s)$ transverse to $y$. Such choices
are possible by dominance and density of ordinary local
opens in the Zariski topology. Then $a=\sigma_z(y)$
gives the target. The local requests persist under a
small change of $a$. Choose a rational $a$ meeting
these neighborhoods by weak approximation, keeping
the geometric generality above by shrinking one open
away from a proper algebraic subset. The finite list
can include one further prime for this purpose.

In the affine parameter space the forbidden homogeneous
tuple equations now define a locus of codimension at least
two. Use the [line and CRT argument](eight-section.md#specializing-the-two-space),
as follows. Take a general rational starting parameter
$s_0$ integral outside $S$ meeting the specified neighborhoods.
At the finitely many primes off $S$ where it fails the
reduction test choose a second parameter $s_1$ with the
good reductions above, integral off $S$. Choose the line
through the two parameters to miss the forbidden geometric
locus, possible since its projection from $s_0$ lies in
a proper closed subset of directions after closure.
One may require $s_0$ in the extra Zariski open pulled
back by the dominant map. By clearing the unit ideal on
the line, all its integral parameters pass the reduction
test outside a further finite list. At each prime on
that list outside $S$ at least one endpoint works.
Use an integer parameter in the required progression,
close to zero at the finite primes of $S$, with zero
denoting $s_0$. Avoid the finitely many further values
excluded by the extra open. This proves the lemma.

The chord identities are checked by
`python3 -B moving_center.py`.
