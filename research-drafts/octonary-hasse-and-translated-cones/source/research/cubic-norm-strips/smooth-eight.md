# The Hasse principle for smooth cubic forms in eight variables

## Theorem

Let $k$ be a number field **not containing a primitive
cube root of unity**. For **every smooth cubic form in
eight or more variables** over $k$, the equation
$$
                   C(x)=0,\qquad x\ne0
$$
has a point over $k$ if and only if it has a point
over every completion. If soluble, the rational points
satisfy weak approximation at the finite places. All
finite components may be varied independently of any
archimedean components already in the closure.

In particular this is a first-point theorem over
$\mathbb Q$. It gives all of the following.

* The nontrivial homogeneous integer decision in this
  range, equivalently the primitive integer decision.
* A decision on every translated cone on every full
  rational lattice coset.
* The rational affine decision for an equation in at
  least seven variables with smooth cubic homogenization.
* An integral sufficiency criterion with arbitrary lower
  terms on a smooth eight-variable top using only
  **local** tangent tests, with no rational seed.

The last statement still has extra local conditions.
No passage from an arbitrary rational affine point to
an integral one is asserted.

## Proof in eight variables

The arithmetic part of [the eight-variable section theorem](eight-section.md#sufficient-geometric-tests)
required three geometric tests. We can now discharge
them for every smooth form.

1. Choose a geometric line on the cubic. The
   [triple contact lemma](triple-planes.md#lemma)
   shows that for a general such line its common polar
   kernel modulo the line is three-dimensional with a
   regular pencil of conics. Its four common points
   give four different planes, each cutting out three
   times the line.
2. Move off that line with the [scaled pencil](scaled-pencil.md#the-scaling).
   The incidence of the sixteen complementary two-spaces
   reduces to [two linear equations in three unknowns](scaled-pencil.md#a-rational-parametrization-of-the-incidence)
   after three parameters are chosen. This gives the
   geometric irreducibility and all the generic smoothness
   conditions in test 1.
3. The two leading binary forms in the scaling coincide.
   A [simple graph at a repeated root](scaled-pencil.md#separating-the-two-discriminants)
   sees their first difference, the cubic value at a
   triple contact direction. This value is nonzero
   by step 1. The discriminant product has an odd order,
   giving test 2.
4. For test 3 use the two [uniform avoidance bounds](polar-avoidance.md#theorem).
   Only the closure of the locus with **separable**
   first form and zero second form is needed, together
   with the pure-cube locus. Both have codimension at
   least two. The [spreading argument](polar-avoidance.md#reduction-at-primes)
   makes the replacement valid in reduction. Indeed a
   double and simple root in the first form provide
   a local point independently of the second form.

Apply [the line and Hilbert specialization](eight-section.md#specializing-the-two-space)
with those closures in place of the larger set.
At the finitely many old places local projective
solubility gives a nearby two-space with a local
simple root. At every new place we have either
a simple root or a separable binary form against
a nonzero form in reduction. Thus [the local argument](eight-section.md#a-first-point)
applies unchanged over the degree-sixteen field of
a complementary line. This field omits the cube roots
of unity and the two Hessian characters are distinct
modulo the cyclotomic character by the specialization.

The [two-binary theorem](number-field-pair.md#theorem)
uses [OpenAI, Finiteness of Tate–Shafarevich groups
of abelian varieties over number fields, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/paper.pdf)
over a further quadratic extension, with descent to
the field of the line. Choose the line by
[the eigenvalue and sign construction](pencil-lines.md#degrees-of-the-field-steps).
It places its field inside a tower with successive
degrees two, four or five. Descend the point to $k$
using [degree-five descent](degree-five.md#theorem)
and [Alexeev–Schreieder, Theorem 1.2](https://arxiv.org/abs/2609.15930).
This proves existence. [Finite-place approximation](finite-seven.md#theorem)
now applies with the point just obtained.

## A more general section statement

In any dimension the same first-point result holds
for a cubic form with **geometric critical locus of
affine codimension at least eight**, if the local
hypothesis requests smooth projective points.
If a smooth rational point is given by this conclusion,
finite-place approximation at smooth points also holds.

In fact a general vector eight-space gives a smooth
restriction. It misses the projectivized singular locus
by dimension and cuts the smooth part transversely.
Here is the global choice with local data when
$n=\dim M>8$. On $\operatorname{Gr}(8,M)$ of dimension
$g=8(n-8)$, remove the set where the restriction is
zero or geometrically reducible, including repeated
factors. This is closed and has codimension at least
two. To see this, the incidence with a specified
singular point of the restriction has dimension at
most $g-1$. For a point already singular on $C=0$
the bound follows from
$$
                    n-9+7(n-8)=g-1.
$$
For a smooth point take the eight-space inside the
tangent hyperplane to get
$$
                    n-2+7(n-9)=g-1 .
$$
A reducible hypersurface in $\mathbb P^7$ has singular
locus of dimension at least five by intersecting two
factors, or by a repeated factor. The zero form gives
the whole projective space. Thus even codimension six
suffices for the excluded set.

At sufficiently large places avoid this reduction
locus, using [the affine-line construction](eight-section.md#specializing-the-two-space)
in a Grassmannian chart, omitting the Hilbert condition.
The resulting geometrically integral residue cubic has
a smooth residue point uniformly for large residue
size by [Ghorpade–Lachaud, Theorem 11.1](https://arxiv.org/abs/0808.2169)
and the smaller-dimensional singular-locus bound by
degree. At the other finite places and any specified
approximation places take an eight-space through
the local smooth point with nonzero restricted
differential and move it slightly into the chart.
This gives open conditions by the implicit function
theorem. Require generic smoothness of the final
restriction by avoiding the remaining proper closed
subset in characteristic zero. The eight-variable
theorem gives the point on the section and the desired
finite approximations there. This proves the stronger
section assertion. For a smooth ambient hypersurface
the claim about preserving real components then follows
by applying the finite-place theorem on the original
hypersurface as well.

With no inactive directions a nontrivial singular
local zero already gives some smooth local zero.
At a singular vector take a line along which the
quadratic and cubic coefficients are nonzero. The
quadratic coefficient is not identically zero by
activity of that vector. The third root is simple.
This also works over the ground field.

## Consequences for the integer problem

For a smooth projective input local existence is a
finite test. Away from the discriminant and small
places the preceding good reduction argument
applies. At the remaining places use local field
decision, or smooth lifting balls and compactness.
For the smooth translated cone $C(x-b)=0$ on a full
lattice coset over $\mathbb Q$, test the vertex
first. Otherwise require projective local solubility
everywhere and nonvertex local points in the coset
at the finitely many lattice and denominator primes.
The theorem supplies the rational direction and
[scaling and clearing](finite-seven.md#integer-equations)
give an integral solution. Arbitrary finite nonvertex
local approximations can be retained.

If a cubic in at least seven affine variables has
smooth homogenization, a projective rational point
gives affine rational points by finite-place
approximation off the hyperplane at infinity. One can
ask at any additional good prime for a point off that
hyperplane, by smoothness and local density. Thus the
rational affine problem here also has the stated
decision.

Finally suppose $F=C+Q+\ell+c$ has smooth top in at
least eight variables over $\mathbb Q$. On a full
lattice coset suppose at every finite prime there are
$a_p\ne0$ and a local integral $Z_p$ in the coset with
$$
              C(a_p)=F(Z_p)=dC_{a_p}(Z_p)+Q(a_p)=0
$$
and $dF_{Z_p},dC_{a_p}$ independent. Then there are
Zariski dense integral solutions, approximating any
finite list of these $Z_p$. Indeed the direction
hypothesis gives the local points on $C=0$. Take
a first rational point by the theorem, move it to
an indefinite real component as in [the real
argument](tower-lines.md#an-integral-criterion), and
use [finite-place approximation](finite-seven.md#theorem)
to fit the finitely many exceptional directions while
preserving the real component. All other directions
work at the good primes by [the uniform tangent
argument](moving.md#the-local-conditions-persist).
The [integral criterion](tower-lines.md#an-integral-criterion)
now gives the conclusion. Its local conditions are
effective by these same uniform bounds and local
field decision. The [reflection obstruction](trapped.md#the-obstruction)
illustrates the need to distinguish these hypotheses
from ordinary local integral solubility.

## Verification

Run `python3 -B smooth_eight.py`,
`python3 -B single_place.py`,
`python3 -B eight_section.py`,
`python3 -B pencil_lines.py`,
`python3 -B degree_five.py`,
`python3 -B number_field_pair.py` and
`python3 -B cubic_pairings.py` for the algebraic,
finite-field and descent calculations in the proof.
The calculations test particular steps. The universal
statements use the arguments and external results
cited here.
