# How many rows can a quadratic projection see?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The character chain](fixed.md#a-chain-of-quadratic-characters) · [Handoff](HANDOFF-2026-12-26.md)

## A projection theorem including division

Use coordinates $x,z_i,y_i$ over $\mathbb Q$, with $d_i\ne0$ rational. Write
$$
 W=\{z_i^2=xy_i-d_i,\ 1\le i\le m\}.
$$
For $J\subseteq[1,m]$ let $W_J$ keep just the indicated equations, with **all** coordinates still present. Degree on either variety means least total degree of a polynomial representative. Write $V_J$ for the variety on just $x$ and the indicated rows, so $W_J$ is $V_J$ times an affine space.

**Theorem.** Fix $r,D\ge1$. There is a computable $E(r,D)$ independent of $m,d_i$ with the following property. Given $r$ polynomial functions $P$ of degree at most two on $W$, there is a set $|J|\le E(r,D)$ and a list $\widetilde P$ of polynomial functions on $W_J$ restricting to $P$. For every rational polynomial $B$ of degree at most $D$ in the readings,

* $B(\widetilde P)$ is zero if $B(P)$ is zero, and otherwise has exactly the same degree.
* If $b(P)\ne0$ and $B(P)=b(P)A$ with $A$ regular on $W$, then
  $B(\widetilde P)=b(\widetilde P)\widetilde A$ for a regular function on $W_J$ restricting to $A$, of exactly the same degree when nonzero. Here $b$ can be any polynomial in the readings.

All the lifts are rational. They may differ from the original expressions away from $W$. The arithmetic use will take care of their fixed denominators separately.

For instance, for a fixed number of readings the equations cutting out the image through degree three and the **polynomial quotient of a cubic by one affine coordinate** can be retained while discarding all but a bounded number of the chain equations. The second conclusion requires more than algebraic independence. A dominant map may miss the generic point of a divisor.

## Independent coordinates with many rows left

The normal monomials on $W$ have exponent at most one in each $z_i$, by monic division. Their independent leading terms can be seen by substituting $y_i=(z_i^2+d_i)/x$. The leading monomial of $x^a y^\beta z^\epsilon$ becomes
$$
                  x^{a-|\beta|}z^{2\beta+\epsilon}.
$$
These are distinct. In particular degree equals degree in normal form, restriction to $x\ne0$ is injective, and the leading cone is obtained by setting all $d_i$ to zero. On this cone the patch $x=1$ detects every nonzero homogeneous function. The identical statements hold for the constrained rows of $W_J$. The original varieties $W,W_J,V_J$ are smooth, including at $x=0$ since there each constrained $z_i$ is nonzero.

We construct a ring of formal readings
$$
                 \mathcal R=\mathbb Q[V_J][L_1,\ldots,L_l,T_1,\ldots,T_h].
$$
The $L$ are formal symbols for linear combinations of entries on single rows outside $J$, each combination of just one of the two types
$$
            (z_i,y_i) \quad\hbox{or}\quad (z_i y_i,y_i^2).
$$
They have weights one and two respectively. The $T$ stand for quadratic polynomials in normal form on the whole space, of weight two. Give the coordinates on $V_J$ weight one. Each $P_i$ is represented by a polynomial in this ring of weight at most two. Evaluating the symbols by the same expressions on $W_J$ and on $W$ gives the desired lifts and the original functions.

For a combination of the $L$ its support counts rows with nonzero coefficient vector in the four slots. For a combination of the $T$ use the matrix of mixed second derivatives between the two slots $(z_i,y_i)$ on disjoint sets of outside rows. Take the largest rank over all such cuts. All tests on linear combinations are geometric, over the algebraic closure. Put $a=l+h$. We arrange that

1. every nonzero combination of the $L$ has support greater than $a+2D+2$,
2. every nonzero combination of the $T$ has a cut of rank greater than $20(a+1)(2D+2)$.

The conditions are vacuous on empty lists.

### Obtaining the two conditions

Begin with $h=r$ polynomials $T$, all in normal form, and no $L$. For now use all rows in the tests. At a stage with sizes $l,h$, put
$$
 K=l+h+2D+2,\qquad R=20(l+h+1)(2D+2)+4lK .
$$
If a nonzero combination of the $T$ has every cut of rank at most $R$, we can choose a rational combination with every cut of rank at most $hR$. Indeed the span of its Galois conjugates descends and uses at most $h$ conjugates in a basis. Apply this to the coefficient vectors, even in case of linear dependence among the polynomials. Make the rational combination one member by a change of basis, and remove it as follows.

Let $q\le hR$ be its maximum cut rank. Choose a nonsingular $q$-minor $A_{I,K'}$ in the off-diagonal blocks of its Hessian, with row and column slots on disjoint rows of the chain. For any slots $u,v$ on **different** rows outside those used in this minor,
$$
                    A_{uv}=A_{u,K'} A_{I,K'}^{-1} A_{I,v}
$$
by adjoining them to the cut. This also works for rank zero with zero right side. Hence the quadratic terms between different unused rows are given by at most $q$ products of linear forms up to single-row terms. Indeed use half the quadratic evaluation of the displayed matrix, which agrees in both orientations. Terms meeting a used row can be collected by its at most $4q$ slots, each multiplied by a linear form. Reduce squares $z_i^2$ to $xy_i-d_i$. The remaining single-row, linear and $x$-dependent terms need at most three further sums of slots, besides a polynomial in $x$. Thus at most $10q+3$ new symbols $L$ suffice. This substitution respects weights. Repeat with $h$ reduced by one.

Upon stopping, choose the exceptional set $J$, initially empty. In either type of $L$, if a nonzero combination has support at most $K$ outside $J$, take a rational one with that support bound by linear algebra on the complementary coordinates. Move its outside support into $J$ and eliminate this symbol. Remove from all other symbols $L$ their parts on $J$, accounting for them explicitly in the formulas. This takes at most $l$ eliminations, with $l,K$ as at the stopping stage. It enforces condition 1 since the two types use disjoint slots. Deleting those rows from a cut loses at most $4lK$ in rank, proving condition 2. A bound $E(r,D)$ is the maximum of $lK$ over these possible stopping stages. For a numerical recursion start at $(l,h)=(0,r)$ and at each step increase $l$ by $10hR+3$ and decrease $h$ by one until $h=0$. Monotonicity bounds every choice at the corresponding step.

## The two independence tests

First consider the restriction at $x=0$ with an arbitrary fixed geometric point of $V_J$ there. On each remaining row the constant and the four functions
$$
                     z_i,\quad y_i,\quad z_i y_i,\quad y_i^2
$$
are independent in the ring with $z_i^2=-d_i$. This is independence on **both signs together**. The same independence holds on the leading cone at $x=1$ where the four entries are the first four powers of $z_i$.

In either setting filter by the number of different outside rows used in a product. Give each formal $L$ weight one for this test, and each $T$ weight two. In the part using the maximum possible number of rows, each $T$ contributes just its mixed blocks, and the participating rows of all factors must be distinct. On the leading cone we use just the ordinary top of each symbol. We claim that every nonzero polynomial in the symbols of this new weight at most $2D$ gives a nonzero function. The argument is uniform in the point on the inside rows.

Indeed, on the top weight $d$ it suffices to test the coefficients with one specified slot on each of $d$ **distinct** rows. Products on fewer rows cannot affect these coefficients, by choosing vector space bases extending the five independent entries on each row. Suppose all coefficients for a nonzero weighted homogeneous expression $G$ vanish. Argue by induction from $d=0$. Fix $d-2$ distinct row slots when $d\ge2$. On two further disjoint sets of rows the matrix of the remaining two-slot coefficients, restricted to the basic slots $z,y$, is
$$
                    \sum_j c_j A(T_j)+M ,
$$
where $c_j$ is the chosen $(d-2)$-slot coefficient for $\partial G/\partial T_j$. These are precisely the terms where both new rows come from the same factor. Otherwise each new row comes from an $L$ or is paired by a $T$ to one of the fixed rows. Thus the columns of $M$ lie in the span of at most $l+(d-2)h$ vectors. The fixed rows cost at most $4(d-2)$ in cut rank. Condition 2 forces all $c_j=0$. By induction the derivatives in the $T$ vanish identically. Now fix $d-1$ slots. The coefficients at one further row are a combination of the $L$ with coefficients from the derivatives in the $L$. Condition 1 and induction force these derivatives to vanish too. In characteristic zero this is impossible for $d>0$.

On the leading cone this proves that evaluating any expression of symbol weight at most $2D$ for this test preserves **ordinary** filtered degree, using the ordinary weights of $\mathcal R$. Indeed take its highest ordinary part in normal form in the inside rows and specialize at a point of the leading cone with $x=1$ where some coefficient is nonzero. The preceding independence applies to this part. The same degree is then obtained on $W_J$, since further restricting to $W$ can only lower degree. At $x=0$ we have proved injectivity on expressions of the same symbol weight over the whole inside fibre, which is reduced. Both conclusions allow arbitrary degrees in inside coordinates.

## Why divisors survive projection

Away from $x=0$, fix the inside coordinates over an algebraically closed field of characteristic zero. We show that the map of the remaining $n=m-|J|$ free $z$ coordinates to the $a$ symbols has Jacobian of full rank except in codimension at least two. We may assume $a>0$. Substitute $y_i=(z_i^2+d_i)/x$ on these rows.

For any nonzero linear combination involving just $L$, the gradient can vanish only if a nonzero univariate derivative vanishes on each row of its support. Hence its critical locus has codimension greater than $a$. For a combination involving the $T$, suppose the gradient vanishes on a variety of codimension $e\le a$. At its general smooth point the Hessian has rank at most $e$, since it kills the tangent space. But take a high-rank cut from condition 2. Delete the at most $e$ variables outside a transcendence basis chosen among the free row coordinates on this variety. The cut loses at most $4e$ in rank. One of the four submatrices given by a fixed choice of slot type on the left and right has rank greater than $e$.

The mixed second derivative after substitution between rows $i,j$ is the mixed block evaluated on $(1,2z_i/x)$ and $(1,2z_j/x)$. In a determinant its coefficient choosing the second slot on all rows of a given side, or the first slot on all of them, is the corresponding original minor times a nonzero scalar. Indeed the two index sets are disjoint and each row variable occurs at most once. Thus a nonzero minor of size greater than $e$ survives over the independent coordinates, a contradiction. This argument uses no derivatives on a single row. Taking the incidence with projective coefficient space of dimension $a-1$ proves the stated codimension.

Including the inside coordinates, the map from $W$ to $\operatorname{Spec}\mathcal R$ over $x\ne0$ is therefore dominant and submersive outside codimension at least two. Both coordinate rings there are polynomial rings with $x$ inverted. Every irreducible divisor in the target has a component of its preimage dominating it. Indeed a nonunit irreducible polynomial cannot pull back to a unit, since the only units are constants times powers of $x$, already in the target, and pullback is injective. A hypersurface component of its vanishing locus meets the submersive open. On that open the fibres have the expected dimension, so the component must map densely into the divisor. This argument also covers no symbols.

## Lifting a quotient

Let $P^*$ denote the representation of the readings in $\mathcal R$. Dominance already proves the assertion about identities. The fraction
$$
                         B(P^*)/b(P^*)
$$
is regular after inverting $x$. Otherwise a pole on a target divisor would survive on a dominating component, in contradiction with the regularity of $A$. We can assume the numerator nonzero. Over the fraction field of the inside coordinates, the quotient is now a polynomial in $L,T$. Its symbol weight for the distinct-row test is at most $2D$, by additivity of weighted degree under multiplication and the weight bound on $B(P^*)$.

Write the quotient as $x^{-j}G$ with $G\in\mathcal R$ and $j\ge0$ minimal. If $j>0$, $G$ pulls back to $x^j A$, which is zero on the entire fibre $x=0$. The independence test there gives $G\in x\mathcal R$, a contradiction. Thus $j=0$. Ordinary degree preservation on the leading cone applies to the numerator and to this quotient. Evaluating now on $W_J$ proves the theorem. ∎

The degree bound in the tests is essential to the argument. On $x=0$ even one weighted sum of all the $z_i$ can distinguish every sign vector. A polynomial of unrestricted degree in that sum can record every sign. The number of rows in a coefficient of bounded degree is what allowed a remaining cut of high rank.
