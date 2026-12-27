# Low rank on a whole divisor

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Projection with division](forget.md) · [Choosing an omitted row](partial.md)

## The case of a common affine factor

Use the [negative chain](partial.md#one-omitted-character) with even $m>E(2048,3)$. Suppose integer-valued quadratic or lower readings map its rational points to a spanning set in the affine space of the output variables. Here and below spanning means affine span, and the readings are rational polynomials integer-valued on integral inputs. Let $F$ vanish on this image.

**Lemma.** Suppose in invertible rational linear coordinates $(P,z)$ the polynomial has the form
$$
               F=t(P)Q(z)+B(P),
$$
where $P$ has at most 2048 coordinates, $t$ is nonzero affine, $Q$ a nonsingular homogeneous quadratic form of rank at least five, and $\deg B\le3$. Then $F$ has an integral zero in the original variables.

Clear denominators in the linear coordinates by scaling and diagonalize $Q$ over $\mathbb Q$ on the way. We may take $t,Q,B$ integral by scaling $F$. The lattice in the new integral coordinates contains $M\mathbb Z^n$ for some positive $M$. Write $P(w),z(w)$ for the honest readings on $W$. By spanning, $t(P(w))$ is not identically zero. Thus
$$
                   -B(P(w))/t(P(w))=Q(z(w))
$$
is regular on the entire chain. Use [the projection theorem](forget.md#a-projection-theorem-including-division), padding by zero readings if needed. On a proper sublist $W_J$ we obtain $\widetilde P,\widetilde A$ lifting $P(w),Q(z(w))$ with
$$
                    t(\widetilde P)\widetilde A+B(\widetilde P)=0 .
$$
This step retains the value even near the bad divisor. We will solve $Q(z)=\widetilde A$ separately.

Choose a finite set of primes containing two, all small primes needed in the five-variable value lemma, the character primes, the primes in the denominators of the lifts, those dividing $M$, and those of the diagonal coefficients of $Q$. At each use a [full local point](partial.md#one-omitted-character) with the prescribed unit character. We may require the first $z$ coordinate of the **output** to be nonzero over the local field by spanning and density. The honest output belongs to the local lattice by continuity.

If $Q$ is indefinite, use [integral specialization](partial.md#combining-finite-and-real-requirements) close enough at this finite set. The lifted values are integral, and $Q(z)=\widetilde A$ has smooth integral local solutions close to the prescribed arguments by the implicit function theorem. Outside the finite set a nonsingular ternary subform modulo the prime represents every residue smoothly via its hyperbolic plane. Thus in an appropriate coset modulo $M$ for $z$ we have smooth integral points everywhere locally. This coset with the chosen $\widetilde P$ lies in the output lattice, since we can match the original local outputs modulo $M$ at its prime divisors. Apply the [single quadratic case of Birch](fixed.md#two-classical-inputs) after parametrizing the coset.

Otherwise take $Q$ positive definite, changing signs if necessary. The degree of $Q(z(w))$ is positive, twice the largest degree of a coordinate of $z(w)$. Indeed the leading cone has dense real points by its parametrization, so the positive sum of top squares cannot cancel, and spanning guarantees nonconstancy. Degree preservation gives the same degree on $W_J$. Its top restricts to the same nonzero function on the full leading cone. Thus in addition to the approximations we can make $\widetilde A$ arbitrarily large and positive by the same specialization.

Separate the first five diagonal entries of $Q$ and [apply the five-variable value lemma](../lines/values.tex#L1-L13), using the first five coordinates of the local outputs and neighborhoods ensuring the required congruences modulo $M$. Fix all remaining entries of $z$ by CRT sufficiently close to their local values. The target after subtracting these fixed squares is arbitrarily large and in the required progression by choosing the approximation precision first. We obtain $z$ in the correct coset, proving the lemma. ∎

## When a rank drop gives this factor

Take a rational presentation
$$
       F(y,u)=Q_y(u)+L(y)u+c(y),\qquad Q_y=Q_0+\sum_{i=1}^k y_i Q_i ,
$$
where $k\le4$, $\deg L\le2$, $\deg c\le3$. Suppose $F$ has no dead direction and the generic rank of $Q_y$ is $r>400$. If the rank drops to at most thirteen along any geometric divisor, then the preceding lemma applies.

A nonzero $r$-minor has degree at most $r$ and vanishes there to order at least $r-13$, by factoring out that many local parameters after pivoting over the local ring of the divisor. Since $2(r-13)>r$, this is a unique rational hyperplane $t(y)=0$. Change the affine base over $\mathbb Q$ and write
$$
                Q_y=tS+M_0+\sum_{i=2}^k y'_i M_i .
$$
Every form in the latter span has rank at most thirteen, by closure and homogeneity. In particular $S$ has rank at least $r-13$.

Collect the linear coordinates of $u$ needed for the $M_i$ and the coefficients of $L(y)u$ as a polynomial in $y$. Their count is at most $b=13k+\binom{k+2}2\le67$. On the common kernel $K$ of these readings, $S$ has rank at least $r-13-2b$. Moreover $\ker S$ in the entire fibre meets $K$ trivially, by the absence of dead directions. Hence on a fibre of dimension $n$ the rank of $S$ is at least $n-b$. Take a rational nondegenerate complement to the radical of $S|_K$ inside $K$. This summand has dimension at least $n-3b$ and at least five. Split the full fibre into this summand and its $S$-orthogonal complement. All terms except $tS$ are constant along the summand. This is exactly the first presentation with at most $k+3b$ base coordinates, using the **original** linear coordinates for the base $y$ and allowing the constant term of $t$. ∎
