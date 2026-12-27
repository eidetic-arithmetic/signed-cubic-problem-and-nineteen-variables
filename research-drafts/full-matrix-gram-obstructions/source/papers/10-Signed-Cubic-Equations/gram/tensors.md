# Arbitrary fixed degree in the honest readings

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The cubic theorem for quadratic readings](faithful.md#the-theorem) · [The elementary matrix projection argument](forget.md)

## The result and the quantifiers

**Theorem.** For each fixed positive integer $d$, one sufficiently long even [character chain](partial.md#one-omitted-character) defeats every cubic over $\mathbb Q$ with any number of integer-valued polynomial readings of degree at most $d$. More precisely, if the cubic vanishes on their values at all rational points of the chain, it has a signed integral zero. The chain itself has none, and every proper sublist is integrally soluble.

The bound on the number of chain rows depends on $d$ alone. The cubic and its readings may be chosen **after** the chain. The [product construction](products.md#the-character-product) explains why the order of the quantifiers matters.

We prove the [projection theorem including division](forget.md#a-projection-theorem-including-division) with $d$ in place of two and a bound $E_d(r,D)$, for $r$ readings and identities of degree at most $D$. This will suffice with $r=2048,D=3$. The shape of the denominator in the division statement is unrestricted as before.

The two issues in higher degree are different. On $x=0$ we need coefficients on many **distinct** rows, because multiplication on one row can destroy information. Away from $x=0$ we have to rule out a divisor contracted by the reading map. The link is to differentiate only once on each of several distinct rows. The derivative can then be a tensor of any order.

## The two tensor inputs

For a tensor with $s\ge2$ arguments, partition rank is the minimum number of products of two arrays on complementary nonempty sets of arguments summing to the tensor. We use the following two results.

1. [Karam, *High-rank subtensors of high-rank tensors*, Theorem 1.7](https://arxiv.org/pdf/2207.08030v3#page=5), for the family of bipartitions, over $\mathbb Q$. If the rank is at most $b$ on every product of pairwise disjoint row sets, one can change the tensor on tuples with repetitions to obtain rank less than $G'_{s,\mathrm{pr}}(b+1)$. In particular the bound is independent of the number of rows. See [the disjoint restriction induction in §10.3](https://arxiv.org/pdf/2207.08030v3#page=50). Its successive bounds come from the tensor rank case, a simultaneous restriction for a family of slices, and induction after refining a largest part. Only recursively bounded functions are needed here. In [Proposition 10.11, Case 1](https://arxiv.org/pdf/2207.08030v3#page=53), use all $s^s\ell$ slices for the initial linear combinations and their coefficient vector, with $s$ denoting the tensor order. The printed $\ell$ in these two positions is the size **after** the selection. Indeed the stronger assumption before selection gives the displayed test for every subfamily of size $\ell$, and its failure is exactly the input with $s^s\ell$ used by Lemma 10.6 in the next case.
2. [Baily and Lampert, *Strength is bounded linearly by Birch rank*, Theorem 2.3](https://arxiv.org/pdf/2410.00248#page=4). For tensors over $\mathbb Q$ of order $s$ we use
$$
 \operatorname{pr}_{\mathbb Q}(A)
       \le (2^{s-1}-1)(s-1)\operatorname{pr}_{\overline{\mathbb Q}}(A).
$$
Indeed their infinite-field bound is this factor times geometric rank, since $r(\mathbb Q)=1$. Geometric rank is unchanged by scalar extension. It is at most partition rank over the closure. In each product set the factor missing the last argument equal to zero. These equations on the first $s-1$ arguments are homogeneous of positive degree and their common zeros annihilate the last slot. This gives the codimension bound. Different sizes of the slots can be padded by zero. See [the infinite-field proof](https://arxiv.org/pdf/2410.00248#page=9) and [the characteristic-zero argument](https://arxiv.org/pdf/2410.00248#page=17) bounding the codimension of the closure of the rational annihilating tuples.

The second input lets us choose rational factors after detecting low rank with geometric coefficients. The first is needed because a tensor contributing on distinct rows has unspecified entries on repeated rows. A completion by zero can have unnecessarily large rank.

## Preparing the readings

Use $W,W_J,V_J$ and the [normal monomials](forget.md#independent-coordinates-with-many-rows-left) as before. A slot on row $i$ is
$$
              u_{i,n}=y_i^{\lfloor n/2\rfloor} z_i^{\,n\bmod2},
              \qquad 1\le n\le 2d .
$$
Its ordinary weight is $\lceil n/2\rceil$. For a sorted list of slot types $\lambda=(n_1,\ldots,n_s)$ of total ordinary weight at most $d$, a symbol $T$ of this type is a sum
$$
      \sum_{i_1,\ldots,i_s\ \mathrm{distinct}}
               A(i_1,\ldots,i_s)\prod_{j=1}^s u_{i_j,n_j}.         \tag{1}
$$
Make $A$ invariant under permutations of positions of equal type. This is unique off repetitions, since the actual coefficient on specified rows is the corresponding entry times the product of the multiplicity factorials. Call $s$ its row count. Splitting each reading in normal form by the power of $x$ and the list of slot types expresses it in finitely many symbols, bounded in terms of $d,r$, with ordinary weight at most $d$.

We work in the formal polynomial ring in the current symbols over $\mathbb Q[V_J]$. They are evaluated by (1) on all rows, including $J$. In testing the coefficient arrays we use **only rows outside** $J$. Start with $J$ empty. With $N$ current symbols and $L=dD$, take
$$
                  U=(2+N+d+D)^{100(L+1)^2}.
$$
Require for each type that every nontrivial geometric linear combination of its arrays has partition rank greater than $U$ on some product of disjoint outside sets. At $s=1$ require support greater than $U$ instead.

### Eliminating a failed test

For a failure at row count one we can take rational coefficients by solving for vanishing outside the indicated support. Add the support to $J$ and eliminate the combination in favor of explicit inside coordinates.

For $s\ge2$ the failure has a coefficient vector over $\overline{\mathbb Q}$. Indeed the finitely many rank upper bounds are existential polynomial conditions, so the same test works over any algebraically closed extension. Take a nonzero rational vector in the span of its Galois conjugates. At most $N$ conjugates are needed to express it. Over the closure every disjoint restriction of this rational combination now has partition rank at most $NU+s|J|$, including the inside rows. Reinstating a fixed row in one slot costs at most one slice. The second tensor input bounds the rational ranks of these restrictions. Apply the first input to get a completion of bounded rational partition rank.

Change the symbol basis of this type to include this combination. For each bipartition product in its completion, form two sums as in (1), requiring distinct rows **within** each factor, and multiply. This gives the desired expression on all distinct tuples. Any error is supported on coincidences between the factors. Reducing these monomials with $z_i^2=xy_i-d_i$ gives fewer than $s$ rows and no increase in ordinary weight. Collect the error by powers of $x$ and types as at the start. The combination can therefore be removed in exchange for boundedly many symbols of strictly smaller row count. All operations are rational and preserve the ordinary filtration.

Repeat, testing with the current $N,J$ each time. The vector of symbol counts in descending order of row count strictly decreases lexicographically. This gives a uniform finite bound on $|J|$. More explicitly, at each step the current counts and $|J|$ bound all new counts by the two tensor bounds, two proper factors per term and at most $(d+1)\sum_{i=0}^d(2d)^i$ types with powers of $x$ for the error. Take all possible smaller count vectors under these bounds and the possible new sizes of $J$ (increase at most $U$). This recursive tree has finite branching and no infinite path. Its maximum size of $J$ gives $E_d(r,D)$. The proof needs no practical estimate for this number.

## Independence on two fibres

Use the symbol filtration in which each symbol has weight its row count. We prove injectivity through symbol weight $L$ after fixing any inside point on $x=0$, and also for the ordinary leading forms at any inside point of the leading cone on $x=1$. Inside coordinates do not count toward symbol weight.

In both settings all the slots on an outside row are independent together with the constant. For $x=0$ use both signs of $z_i$ and the free $y_i$. For the leading cone they become distinct powers of $z_i$. Test the coefficient on specified slots of $l$ distinct outside rows for an expression of top symbol weight $l\le L$. No lower weight can contribute, and at the top all factors must use disjoint outside rows. This follows by extending the slots and constant to a vector space basis of the ring on each row.

We show by induction from weight zero that a weighted homogeneous polynomial $G$ with all such coefficients zero is itself zero. Suppose $l>0$ and choose a largest row count $s$ of a symbol occurring. Fix $l-s$ row slots, then take the other $s$ on disjoint new sets of rows with a chosen ordered type of size $s$. The coefficient tensor is the sum of

* the combination of the type's arrays, with coefficients given by the fixed-slot coefficients of $\partial G/\partial T$ times the common multiplicity factorials,
* terms in which the new slots are split among two or more factors.

Indeed a single factor taking all new slots must have size exactly $s$ and take none of the fixed slots. In the second case every assignment to factors gives a product across a nontrivial partition of the new slots. Once the old slots are fixed and the new index sets are disjoint there are no further equality tests between factors. The number of terms is at most $(N+1)^{L+1}(L+1)^{2L+2}$ by listing the monomials and assigning ordered rows to the at most $L$ positions. Reinstating the fixed rows costs at most $sL$ further slices. The sum of these bounds is less than $U$. Thus every coefficient of the combination is zero. For $s=1$ the split sum is empty and one uses the support test. Induction makes the derivatives in all largest symbols zero, an impossibility in characteristic zero. This proves the two injectivity assertions.

## A mixed derivative on distinct rows

For $x\ne0$ fix any inside point over an algebraically closed field of characteristic zero. On each outside row substitute $y_i=(z_i^2+d_i)/x$. We show that every nonzero linear combination $P$ of the $N$ symbols has critical codimension greater than $N$ in these free $z_i$. Take a largest row count $s$ in the combination. For $s=1$ the univariate polynomials in the different slots have different positive degrees and nonzero leading coefficients. Thus there are more than $N$ nonconstant rows and independent derivative conditions there.

For $s\ge2$, suppose a component of the critical locus has codimension $e\le N$. At a generic smooth point take a transcendence basis from the coordinates, leaving $e$ other coordinates. We claim that the tensor
$$
       \left(\partial_{i_1}\cdots\partial_{i_s} P\right)_{i_1,\ldots,i_s}
                                                                    \tag{2}
$$
evaluated there has partition rank at most $e^2 2^s$ over an extension of the field of that point.

Indeed by separability the component is locally a formal graph over the independent coordinates. One can equivalently take the smooth point over an algebraically closed extension containing its generic coordinates and work in the completed local ring there. Write the graph equations as $f_j=0$ with independent linear parts. The restriction of $P$ to the component is constant, since its differential is zero in characteristic zero. Its full first derivatives vanish there as well. Therefore $P$ minus this constant is in the square of the graph ideal. In coordinates with the $f_j$ last, its expansion starts in degree two in those coordinates. Write it as a sum of $e^2$ products $f_i(f_j h_{ij})$ in the original completed ring. Each factor has zero constant term. The product rule in (2) splits the derivative positions between the two nonempty sides, proving the bound.

### Recovering the slot types

Restrict (2) to any disjoint sets of independent outside rows. Every derivative index must occur in the monomial before differentiation. Thus only terms of row count $s$ can contribute, with one slot per row, no inside rows. Put
$$
                 g_{i,n}(Z)=Z^{n\bmod2}((Z^2+d_i)/x)^{\lfloor n/2\rfloor}.
$$
The contribution from an ordered type $(n_1,\ldots,n_s)$ is its coefficient array times $\prod_j g'_{i_j,n_j}(z_{i_j})$, with the same factorial convention. Here include permutations of the sorted types and move the array positions accordingly.

On the $j$-th index set replace every $z_i$ by $c_j z_i$, choosing $2d$ distinct nonzero rational values of each $c_j$. These substitutions preserve the partition-rank bound. In fact the independent coordinates are algebraically independent **over the field of the frozen inside point and of the combination coefficients**. Scaling them is an automorphism of that rational function field. The tensor restricted to these sets uses only independent coordinates. A decomposition over any extension implies one over their algebraic closure by polynomial equations, and the automorphism extends there.

Interpolate in the $s$ scalars. Each coefficient tensor in those scalars has rank at most $(2d)^s e^2 2^s$. The coefficient of $\prod c_j^{b_j}$ is the corresponding monomial coefficient array in the row variables multiplied by $\prod z_{i_j}^{b_j}$. Remove these invertible diagonal factors. On each row the passage from $1,Z,\ldots,Z^{2d-1}$ to $g'_{i,n}(Z)$ is triangular with nonzero diagonal. Inverting separately in each index, even though the coefficients depend on the row, costs at most a further factor $(2d)^s$ in partition rank for each specified type. This is because each summand is multiplied only by separate diagonal factors.

Finally reinstate the at most $e$ dependent rows at cost at most $se$ slices. Thus every disjoint restriction of each type combination has rank at most
$$
                      (2d)^{2s} e^2 2^s+se<U .
$$
At least one combination has a nonzero coefficient vector. This contradicts the preparation and proves the critical codimension bound.

## Division and the cubic conclusion

The incidence with projective coefficient space of dimension $N-1$ now puts the rank-deficient locus of the symbol map in codimension at least two over every inside point with $x\ne0$. With no symbols the projection has full rank directly. Apply the [divisor argument](forget.md#why-divisors-survive-projection) to
$$
     W\longrightarrow\operatorname{Spec}\mathbb Q[V_J][T_1,\ldots,T_N].
$$
A quotient regular on $W$ is regular in the formal ring after inverting $x$. As a polynomial in the symbols over the inside fraction field, its symbol weight is at most that of the numerator, at most $dD=L$. The two independence tests therefore apply. The one at $x=0$ removes the last possible pole and the one at the leading cone preserves the ordinary degree, exactly as in [lifting the quotient](forget.md#lifting-a-quotient). Indeed each symbol in (1) is homogeneous in the ordinary weights, and its row count is at most its ordinary weight. This proves the projection theorem for degree $d$.

Use this version wherever the [bounded projection argument](partial.md#all-relations-on-boundedly-many-readings) and the [affine factor argument](collapse.md#the-case-of-a-common-affine-factor) use quadratic readings. In the latter argument the quotient can now have degree up to $2d$ on the chain. Its leading term still survives and is positive somewhere for a definite form, exactly what integral specialization requires. The [remaining proof](faithful.md#spanning-and-local-points) uses only polynomiality, spanning, integrality and the fact that bounded regular functions on the honest rays are constant. None restricts their degree. This proves the theorem. ∎
