# Two close eigenvalues remove the last denominator

## Integral theorem

Let $F$ be a rational cubic in eight variables. The following is a
decidable geometric test. Over $\overline{\mathbf Q}$ ask whether
$$
 F(x)=b\big(\det(A+Lx)-m\big),\qquad
 L:\mathbf A^8\xrightarrow{\sim}\mathfrak{sl}_3
 \quad\text{linear},\quad b\ne0.                                     \tag{1}
$$
Here $A$ is an arbitrary three by three matrix. The test uses coefficient
comparison and elimination. **On the entire class (1) integral existence
is decidable on every full rational lattice coset.**

In the case where the leading form has no nonzero point at some finite
completion, there is a stronger conclusion for $m\ne0$. Integral local
points at all finite primes suffice for Zariski dense integral solutions,
retaining arbitrary simultaneous finite approximation. In particular
there is no assumption of a rational direction, even locally. Both the
ordinary and the unitary twists of (1) are included, even when the real
group of conjugations is compact.

This treats affine levels in the determinant case of the
[four-dimensional singular cone](../../radial/endpoint.tex#L142).
The [octonary Hasse theorem](../cones.md#theorem-2) decides whether the
leading form has a nonzero point. On the anisotropic branch it rules out
the first step of every construction using a point at infinity. Instead
we choose the middle coefficient of a characteristic polynomial. At one
split prime two of its roots can be made close enough that **a bounded
set of elementary matrices suffices to restore integrality**, regardless
of the denominator initially produced there.

### Descent and the decision test

In the [descent of the determinant hyperplane](../../radial/endpoint.tex#L156-L198)
the projective symmetries of the trace-zero determinant are conjugations
and conjugations followed by transpose. They lift to linear maps on the
whole matrix space preserving trace, determinant and identity. In (1)
the Galois comparisons of $L$ therefore have these forms up to a scalar.
The scalar cocycle is removed by rescaling $L$ by Hilbert 90, rescaling
$A,m,b$ accordingly. The leading form now makes $b$ rational. The
quadratic term determines $A$ uniquely, since
$$
    A\longmapsto\big(Y\longmapsto
            \operatorname{tr}(\operatorname{adj}(Y)A)\big),
               \qquad \operatorname{tr}(Y)=0
$$
is injective. The adjugates of permutations of
$\operatorname{diag}(1,-1,0)$ span the diagonal matrices, and adding
$tE_{ij}$ to a traceless diagonal matrix changes its adjugate by
$-tY_{kk}E_{ij}$ for $\{i,j,k\}=\{1,2,3\}$. Thus $A$ descends with
the same comparison maps and $m$ is rational too.

It follows that in rational affine coordinates the equation is
$$
           X\in J,\qquad \operatorname{Trd}(X)=a,\qquad
                       \operatorname{Nrd}(X)=m,                    \tag{2}
$$
with $a=\operatorname{Trd}(A)$. The nine-dimensional space $J$ and a
group $G$ acting by conjugation are of one of two types.

* $J=D$ for a central simple algebra of degree three over $\mathbf Q$,
  and $G=\mathrm{SL}_1(D)$.
* $D$ is a central simple algebra of degree three over a quadratic
  field $E$, with unitary involution $*$. Then $J=\{X:X^*=X\}$ and
  $G=\mathrm{SU}(D,*)$ consists of the norm-one elements with
  $g^*g=1$. At a split place of $E$ use projection on one factor.

The maps and algebra can be obtained by descent over finite normal
extensions. Equivalently one may enumerate rational structure constants,
involution and affine coordinates, testing the algebra identities,
central simplicity and (2). The descent proves termination. All changes
carry the lattice along.

If $D$ splits, the leading form has a rational zero space of dimension
at least four by the [same descent](../../radial/endpoint.tex#L185-L193).
Use the [plane decision](../../../../research/cubic-norm-strips/infinite-plane.md#theorem).
Activity follows already from the injectivity above. In the remaining
case $D$ is a division algebra. Its finite division place, over a split
prime in the unitary case, precludes a nonzero local zero of the top.
Thus the two branches can be separated by the homogeneous decision.
For $m=0$ only $X=0$ can work in the division case. Test it directly.
For $m\ne0$ none of the equations is a translated cone. Comparing
quadratics forces a translating matrix equal to $A$ and then comparing
constants forces $m=0$.

For the rest of the proof $D$ is division and $m\ne0$. The following
two lemmas address different parts of the integral problem.

## A uniform return at one split prime

Let $l$ be a good prime at which $G$ and $J$ are the ordinary
$\mathrm{SL}_3$ and matrix space. Put $K_l=\mathrm{SL}_3(\mathbf Z_l)$.
At all other finite places choose compact open subgroups of $G$,
the ordinary integral subgroups almost everywhere. Let
$\Gamma\subset G(\mathbf Q)$ consist of elements in these subgroups
away from $l$. There exists $d\ge0$ such that
$$
 \forall g\in\mathrm{SL}_3(\mathbf Q_l)\quad
 \exists\gamma\in\Gamma,\quad t\in l^{-d}\mathbf Z_l,\qquad
                  \gamma g(I+tE_{12})\in K_l.                    \tag{3}
$$
In particular $d$ is independent of the matrix to be conjugated.

First, every proper algebraic $\mathbf Q$-subgroup of $G$ has torus
identity component, allowing the trivial torus. To see this, take
a nonzero rational element $z$ of its Lie algebra if the dimension
is positive. It is a trace-zero element of $D$ and cannot be central.
Over the center of $D$ its minimal polynomial has degree three.
Indeed it generates a subfield of degree dividing nine by the vector
space dimension of $D$, and Cayley–Hamilton bounds the degree by three.
Thus its three eigenvalues are distinct, all nonzero and sum to zero.
Their six ordered differences are distinct, since an equality between
two different differences would force a repeated value or a zero
middle value in an arithmetic progression.

After diagonalizing $z$, the Lie algebra of the subgroup is stable
under $\operatorname{ad} z$. Any nondiagonal part therefore gives a
whole root space. Over the center the Galois action is inner on the
matrix algebra and permutes the eigenlines with a three-cycle. It
would give the whole cycle of three root spaces. Their brackets
generate $\mathfrak{sl}_3$, contradicting properness. The Lie algebra
is diagonal. Consequently the identity component centralizes $z$
by equality of the dimensions of its Lie algebra and the Lie algebra
of its centralizer in that component. It lies in a torus as claimed.
In particular **no proper rational subgroup has a nonidentity
unipotent element even after scalar extension**, since any such
element lies in a connected unipotent one-parameter subgroup.

The group $G$ is simply connected, absolutely almost simple and
$\mathbf Q$-anisotropic. Indeed a nontrivial split torus would give
a nontrivial rational unipotent radical of a proper parabolic, whereas
a division algebra has no nonzero nilpotents. With
$G_S=G(\mathbf R)\times G(\mathbf Q_l)$ the space $G_S/\Gamma$
is compact by [reduction theory, Theorem 3.5(2)](https://uva.theopenscholar.com/files/andrei-rapinchuk/files/lyon.pdf#page=12).
The compact open conditions defining $\Gamma$ give an
$S$-arithmetic group since they are commensurable with the ones from
a fixed faithful integral matrix realization.

Let $U$ be the root group $I+tE_{12}$ in the $l$-factor, acting
trivially in the real factor. Every orbit closure supports a
$U$-ergodic invariant probability. Average over the increasing compact
subgroups $t\in l^{-j}\mathbf Z_l$, pass to a limit, then take an
extreme invariant probability on the compact closure. We use the
$S$-arithmetic measure classification of Ratner, Margulis–Tomanov
and Tomanov in [Guilloux, Theorem 4.1 and Definition 4.1](https://www.numdam.org/item/10.1142/S1793744210000120.pdf#page=14).
The measure is homogeneous on a translate from a rational subgroup
of class $\mathcal F$, with invariance by the corresponding conjugate
of a finite-index subgroup of its $S$-points. A proper subgroup is
impossible. It has no unipotents, so the only possible such group of
class $\mathcal F$ would be trivial. A fixed point is excluded since
$U$ is nondiscrete and $\Gamma$ discrete.

Consequently the support is invariant under the whole $l$-factor.
In fact every finite-index subgroup of $G_S$ contains that factor,
by taking its normal core and using divisibility of the additive
root groups generating $\mathrm{SL}_3(\mathbf Q_l)$. This already
makes every orbit closure meet the image of
$G(\mathbf R)\times K_l$. That image is open. Its translates by $U$
cover the compact quotient and finitely many suffice. Invert the
relation for the point represented by $(1,g^{-1})$ to get (3),
bounding the denominators of the finitely many parameters.

If $X_l=g\operatorname{diag}(r_1,r_2,r_3)g^{-1}$ with integral
$r_i$ and $v_l(r_1-r_2)\ge d$, formula (3) makes
$\gamma X_l\gamma^{-1}$ integral. Indeed conjugating the diagonal
matrix by $(I+tE_{12})^{-1}$ adds just $t(r_1-r_2)E_{12}$.
This explains why compactness is used **before** the choice of the
characteristic polynomial.

## The characteristic polynomial away from that prime

For rational $u$ set
$$
       f_u(Z)=Z^3-aZ^2+uZ-m.
$$
Suppose its splitting group is $S_3$ and its splitting field is
disjoint from $E$ in the unitary case. Let $Y_u\subset J$ be the
locus of elements with reduced characteristic polynomial $f_u$.
Given an adelic point on $Y_u$, one may approximate it away from
$\{\infty,l\}$ by a rational point in the adelic topology. In
particular one keeps integrality at every unprescribed finite place
other than $l$.

Here are the cohomological details. Geometrically $Y_u$ is a single
smooth homogeneous space of $\mathrm{SL}_3$ with connected torus
stabilizer. The three eigenlines identify it with the open set of
ordered independent triples of points of $\mathbf P^2$. The complement
is the integral determinant divisor, of multidegree $(1,1,1)$.
Thus all geometric units are constant and
$$
           \operatorname{Pic}(\overline{Y_u})
                  =M=\mathbf Z^3/\mathbf Z(1,1,1).
$$
The Galois action permutes the coordinates as the roots. In the
unitary case multiply this action by the quadratic character of $E$.
Indeed an inner change has no other effect on the hyperplane classes.
Transpose sends an eigenline to the dual line annihilating the other
two, so pulls the corresponding class back to the sum of the other
two by the cross product. This is its negative in $M$.

We have $H^1(\mathbf Q,M)=0$. Compute on the finite Galois image,
as a continuous homomorphism from the kernel to the free lattice is
trivial. In the ordinary case the permutation resolution and Shapiro
identify $H^1(S_3,M)$ with the kernel of restriction of
$\mathbf Q/\mathbf Z$-valued characters from $S_3$ to a point
stabilizer. That kernel is zero. In the unitary case the image is
$S_3\times C_2$. For its central sign factor $M^{C_2}=0$ and
$H^1(C_2,M)=M/2M$, whose $S_3$ invariants are zero. Indeed modulo
two one may use the unique representative with coordinate sum zero.
Inflation and restriction give the assertion.

By Hochschild–Serre the algebraic Brauer group consists of constants.
[Borovoi, Theorem 2.2](https://www.tau.ac.il/~borovoi/papers/manin.pdf#page=6)
gives a rational point. Its hypotheses hold for the simply connected
semisimple group and geometric torus stabilizer even before choosing
a rational point. We can now use
[Borovoi–Demarche, Theorem 1.7](https://webusers.imj-prg.fr/~cyril.demarche/articles/StrongAppr100714.pdf#page=7)
with $S=\{\infty,l\}$ and $v_0=l$. The abelian variety quotient is
zero and strong approximation for $G$ away from $S$ holds by
[the strong approximation theorem, Theorem 3.1](https://uva.theopenscholar.com/files/andrei-rapinchuk/files/lyon.pdf#page=11)
since the $l$-factor is noncompact. The extra finite set $S'_f$ in
that theorem is empty. Its conclusion is precisely the approximation
used here. This argument imposes no noncompactness assumption at
infinity.

## Choosing all the local data

Fix the lattice coset and the desired open conditions at finitely
many primes, shrinking to balls. At the other primes the only
condition is membership in the completed coset. Put in a finite set
$B$ the prescribed primes, all model exceptions, primes of denominators
of $a,m$, and primes up to three. Outside $B$ use ordinary integral
matrices in the split model or integral self-adjoint matrices for a
unimodular Hermitian lattice over the unramified quadratic extension.
Here these conditions are understood inside the trace hyperplane.
To justify the models, spread an order in $D$ over the ring of
integers of its center off finitely many primes. It is Azumaya there
by the isomorphism with the endomorphism algebra given by left and
right multiplication. Over each remaining local integer ring it is
a matrix algebra by splitting over the finite residue field and
lifting a minimal idempotent. The involution preserves the order
off finitely many primes. In a split matrix order its Hermitian
matrix is unimodular up to scalar, since the normalizer of the
matrix order preserves the homothety class of the standard lattice.
At unramified nonsplit primes choose a scalar in the base field
with the needed valuation. Any two full rational lattices and
rational offsets agree locally outside finitely many primes in
the same affine space.

For every $p\notin B$ **every integral $u$** admits an integral
representative of $f_u$. Use the companion action of $Z$ on the
free module with basis $1,Z,Z^2$ modulo $f_u$. In the unitary case
extend scalars to the unramified quadratic ring and take the
Hermitian pairing given by the coefficient of $Z^2$ in
$h\overline{k}\bmod f_u$. Its matrix has ones on the anti-diagonal
and zeros above it in the sense $i+j<2$ with indices starting at
zero. Its determinant is $-1$ and multiplication by $Z$ is
self-adjoint. Unimodular Hermitian lattices of this rank over
the unramified quadratic ring are isometric by orthogonalization
and surjectivity of norm on units. A vector of unit length exists
by nondegeneracy modulo $p$ and polarization. This argument even
allows multiple roots in reduction.

At $B$ start with the given integral local points. We can assume
distinct eigenvalues after moving inside the balls. Indeed the
trace-zero determinant is geometrically irreducible. Its projective
singular set is the three-dimensional point-line incidence variety,
too small for a reducible cubic in $\mathbf P^7$. The same
irreducibility follows for the affine level from its leading form.
The repeated-root locus is proper by the companion construction.
A singular point of (2) over the local field has invertible matrix
with adjugate proportional to the identity, hence is scalar. If
such a point occurs then $X=rI$, $r\ne0$, and in the traceless
directions at it the quadratic term is
$-r\operatorname{tr}(Y^2)/2$, nonsingular in eight variables by
base change. It has a smooth isotropic vector over $\mathbf Q_p$
by the local quadratic form theorem. Perturb that vector so the
cubic term is nonzero, keeping the quadratic term zero, by density
on the quadric and irreducibility of the cubic. For a small nonzero
scalar $s$ lift the vector to a zero of the quadratic plus $s$
times the cubic by the implicit function theorem. Multiplying
by $s$ gives smooth points approaching the scalar. Now every smooth
local open is Zariski dense. At distinct eigenvalues the three
characteristic coefficient differentials are independent by the
Vandermonde determinant. Thus $u$ may vary in an open neighborhood
at each of the old places.

Choose compact open subgroups preserving the local cosets and balls
at $B$, and preserving the integral models elsewhere. For a ball
one may take a sufficiently small congruence subgroup by continuity
and compactness. We have yet to exempt one prime $l$.

### Two roots close together

Choose an algebraic $r$ with
$$
         r^2(a-2r)=m,\qquad a-3r\ne0.
$$
Such a simple root exists. Zero cannot be a root and the only
possible multiple root is $a/3$, of multiplicity at most two.
Choose a good $l\notin B$ splitting in the normal closure of the
root field and in $E$ if present, avoiding the nonunit primes of
$r$ and $a-3r$. Use Chebotarev. Fix $d$ from (3) with the previous
compact opens away from $l$.

Locally vary $r_1,r_2$ near $(r,r)$ with
$r_1r_2(a-r_1-r_2)=m$. The
partial derivative with respect to $r_2$ is $r(a-3r)\ne0$ there.
The implicit function has slope $-1$. Choose unequal roots with
$v_l(r_1-r_2)\ge d$ and put $r_3=a-r_1-r_2$. We obtain a whole
open condition on $u$ for three distinct integral roots with the
desired closeness, by continuity of simple roots.

At a different fresh good prime $q$ with $m$ a unit, some residue
$u$ makes $f_u$ irreducible. Each nonzero potential root forbids
just one residue and zero forbids none. At one more good prime
$q'$ split in $E$ if present, prescribe valuation one of the
discriminant of $f_u$. Indeed the double root at $r$ above gives
a simple discriminant zero as a function of $u$, since the third
root differs and the first variation of $f_u(r)$ is $r\,du$.
Equivalently the discriminant derivative there is
$-4r(3r-a)^3$. Choose $q'$ splitting in the same
normal closure as $l$, avoiding the same exceptions, and move
one digit away from this discriminant zero. These two auxiliary
conditions give group $S_3$ and disjointness from $E$.

Choose rational $u$ integral off $B$ meeting all these open
conditions by CRT after clearing denominators at $B$. We can
take $u$ arbitrarily negative, so the discriminant with leading
term $-4u^3$ is positive. Three real eigenvalues give a real
point also in every Hermitian signature by diagonalization.
All local hypotheses of the characteristic polynomial lemma
are now satisfied.

### Removing the denominator

Take $X\in Y_u(\mathbf Q)$ in the required balls and integral
elsewhere except possibly at $l$. Its $l$-component is conjugate
to the prescribed diagonal by an element of $\mathrm{SL}_3(\mathbf Q_l)$,
since one can rescale an eigenvector to adjust the determinant.
Apply (3). The rational conjugate is integral at $l$, still meets
all the other conditions and has exactly the prescribed trace and
norm. This proves existence. To avoid any proper closed set refine
a smooth local ball at one additional prime. The same proof gives
density.

The decision needs no effective bound on $d$. In the division
case with $m\ne0$ interleave lattice search with search for a
modulus admitting no zero, after substituting the lattice and
clearing denominators. Compactness of each completed lattice and
the integral theorem give termination.

## An example with compact real group

Let $K=\mathbf Q(\theta)$ for
$\theta^3+\theta^2-2\theta-1=0$ and
$\sigma(\theta)=\theta^2-2$. Let $E=\mathbf Q(i)$,
$d_0=(2+i)/(2-i)$ and form the cyclic algebra
$$
 D=(KE/E,\sigma,d_0),\qquad w^3=d_0,\qquad
             w\alpha=\sigma(\alpha)w .
$$
Extend complex conjugation on $KE$ by $w^*=w^{-1}$ to a unitary
involution. The real form is positive definite. Indeed in the
three complex embeddings use the diagonal matrix for coefficients
and the cyclic shift with wrap entry $d_0$ for $w$. The shift is
unitary. At five the extension $E$ splits, $K$ is unramified inert
and $d_0$ has valuation one on one factor. The algebra there is
division. Directly, the three terms of $\sum_{j=0}^2 b_j w^j$
have distinct fractional valuation classes $v(b_j)+j/3$ when
nonzero. The unique least term multiplies without cancellation,
so there are no zero divisors. Thus the top has no nonzero
$\mathbf Q_5$-zero.

For $\alpha\in\mathbf Z[\theta]$ of trace zero and
$\beta\in\mathbf Z[i,\theta]$, put
$X=\alpha+\beta w+w^{-1}\bar\beta$. The two coordinates of
$\alpha$ and six of $\beta$ give eight active variables. Writing
$N,T$ for norm and trace with respect to the three embeddings
fixing $i$, the integral cubic
$$
       5\operatorname{Nrd}(X)
       =5N\alpha+2\operatorname{Re}\big((3+4i)N\beta\big)
             -5T\big(\alpha\sigma(\beta\bar\beta)\big)             \tag{4}
$$
represents **every integer $n\equiv6\pmod{140}$**, with Zariski
dense integral solutions on each level. At $2,5,7$ use
$\alpha=0$ and $\beta$ a rational local cube root of $n/6$.
It is a unit at these primes and Hensel applies at $1$. Elsewhere
the displayed lattice is the whole integral trace-zero model used
above. Indeed $\mathbf Z[\theta]$ has discriminant $49$, the
quadratic order has discriminant $-4$, and $d_0$ is a unit.
After unramified splitting the three diagonal idempotents and
the cyclic shift generate the full matrix order. The self-adjoint
condition pairs the two off-diagonal coefficients exactly as in
$X$, and the trace condition is on $\alpha$ alone. The integral
companion construction applies also at three, where the residue
characteristic is odd. This proves local solubility and the theorem
gives the conclusion.

[Exact checks](check_trace_norm.py) verify the cubic identity, the
inert prime, the discriminant calculation, the elementary conjugation
and the companion pairing. They do not test measure classification or
the global existence theorem.

## Scope

The geometric test on the lower terms matters. For instance adding a
nonzero rational linear form to (4) leaves its quadratic part zero.
Injectivity forces $A=0$ in any presentation (1), which would make
that linear term zero. The example with this change remains outside
the theorem. The general nonconical octonary decision is open.
