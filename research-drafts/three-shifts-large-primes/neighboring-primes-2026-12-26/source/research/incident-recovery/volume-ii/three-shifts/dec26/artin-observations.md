# Replacing an inert prime while keeping its residue and its neighbors in order

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[The two lists](subpower-forecast.md#the-matrix) · [The previous spectral reduction](spectral-forecast.md#the-prime-kernel) · [Finite checks](check_artin_observations.py)

## The replacement and what must change

Write $E=\mathbf Q(\omega,\sqrt[3]2)$, $\omega^2+\omega+1=0$. Among primes $p>3$ congruent to one modulo three, let $I$ denote the inert primes of $\mathbf Q(\sqrt[3]2)$ and $S$ the completely split ones. Write $L=\log P$. Fix any $\epsilon>0$.

**Theorem 1.** In $[P,2P)$ choose *any* modulus
$$
                           1\le m\le P/L^{4+\epsilon}.
$$
Apart from $O_\epsilon(P/L^{1+\epsilon/2})$ exceptions we can assign each $p\in I$ a prime $p'\in S$ with the following properties.

* $p'=p\bmod m$ and $|p'-p|\le m L^{4+\epsilon}$.
* Their indices differ by at most $\lceil L^{3+\epsilon}\rceil$ in the ordered list of all primes $1\bmod 3$ in that residue class.
* Each $p'$ is used at most twice. All but $O_\epsilon(P/L^{1+\epsilon/2})$ places in this two-to-one assignment are filled.

The construction of the **blocks** within which we make the assignment uses no cubic labels. The same conclusions hold with either reciprocal weights or counts for the aggregate discrepancy of the two populations within the blocks, as specified below. The modulus may even be chosen after seeing every label. The exceptional set can depend on the modulus.

The [last part](#an-ordinary-variation-test-at-constant-accuracy) transfers this to the *actual* two-list problem. On failure of strict avoidance the distribution of the opposite list has to change by a fixed amount on replacing one prime within these short blocks. A single bounded test of the opposite list detects the change simultaneously for **every** choice of moduli, including choices conditional on all the other entries of the first list. This gives a criterion for strict avoidance with no large cubic labels in the matrix and only a constant accuracy requirement.

## A bound uniform in the observations

Use finite Galois $F/\mathbf Q$ with group $G$, order $D$ and root discriminant $r_F$. For $C$ a conjugacy class of $G$, let $b_C$ be an arbitrary complex function on $[0,\log2)$, bounded by one and of finite total variation $V_C$. Set
$$
          J=D+\sum_C |C| V_C,\qquad
          \lambda(p)=-\operatorname{tr}\sigma(\operatorname{Frob}_p),
$$
where $\sigma$ is the standard two-dimensional representation of $\operatorname{Gal}(E/\mathbf Q)=S_3$. Thus $\lambda$ is $1,-2,0$ at the inert, split and transposition primes respectively. Put $b(p)=b_C(\log(p/P))$ for the Frobenius class at $p$, averaging over the Frobenius coset modulo inertia at a ramified prime.

**Theorem 2.** Suppose $E\not\subset F$. Uniformly in $F$, the functions, $P\ge 10$ and $w(p)=1/p$ or $1/P$,
$$
 \left|\sum_{P\le p<2P}w(p)\lambda(p)b(p)\right|
             \ll \log(2P r_F)\sqrt{J/P} + J/P.                     \tag{1}
$$
If $E\subset F$, the same conclusion holds provided $b(t,\cdot)$ is orthogonal to $\operatorname{tr}\sigma$ on $G$ at every $t$. All implied constants in (1) are absolute for this fixed $\sigma$.

There is no restriction to independent characters, bounded exponent or abelian observations. In particular every abelian $F$ is allowed. The variation term charges an interval endpoint only to the classes where the output changes. Charging a separate copy of every class at every endpoint would lose the ordered-list assertion.

### A uniform estimate for one character

For an irreducible complex representation $\rho$ of $G$ of degree $d_\rho$, use $V=\sigma\otimes\rho$ over $\mathbf Q$, inflating both to the common quotient. The only $\rho$ that can give invariants is $\sigma$ itself, since $\sigma$ is self-dual, irreducible and faithful on $S_3$. In that event $F$ contains $E$ and the coefficient is zero by hypothesis. Otherwise, by [OpenAI, *Artin holomorphy and positive interpolation*, Artin holomorphy and the Riemann hypothesis](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L142-L152), the completed function is entire with all zeros on the line $\Re s=1/2$.

The conductor satisfies
$$
     \log N_V\le d_\rho\log N_\sigma+2\log N_\rho,\qquad
     \log N_\rho\le 2d_\rho\log r_F .
$$
For the first inequality use the tensor product of the fixed subspaces in each ramification group. For the second compare normalized codimensions with the regular representation. For each nontrivial ramification group the latter normalized codimension is at least $1/2$. The regular representation has conductor $|\operatorname{disc} F|$ by the conductor-discriminant formula.

Write $a_V(p)$ for the trace on inertia invariants. For smooth $\phi$ on a fixed compact interval and $|\tau|\le P^6$ we have
$$
 \left|\sum_p\frac{\log p}{p} a_V(p)\phi(\log(p/P)) (p/P)^{i\tau}\right|
       \ll_\phi d_\rho P^{-1/2}\log(2P r_F).                         \tag{2}
$$
We detail the uniformity. Use the [completed factors and functional equation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L345-L406). The order-one factorization gives
$$
 \sum_\gamma\frac{3/2}{(3/2)^2+(u-\gamma)^2}
       =\Re\frac{\Lambda'_V}{\Lambda_V}(2+iu)
       \ll \log N_V+d_\rho\log(3+|u|).
$$
Here $\gamma$ lists zero heights with multiplicity. In the logarithmic derivative the constant real part cancels by evaluating on the critical line away from the zeros and applying the functional equation. Order at most one follows also from the Brauer quotient of order-one functions after clearing poles, by Hadamard factorization and cancellation of the denominator zeros. The bound on the right follows by absolute convergence at two and Stirling's formula.

Insert $\widehat\phi(s-1+i\tau)P^{s-1}$ against $-L'_V/L_V(s)$ on $\Re s=2$, with $\widehat\phi(z)=\int\phi(t)e^{zt}\,dt$. Each zero on shifting to $\Re s=-1/2$ costs $O_\phi(P^{-1/2}(1+|\tau+\gamma|)^{-3})$. The displayed count sums these costs. The possible trivial zero at zero costs $O_\phi(d_\rho/P)$. On the new line apply the functional equation and absolute convergence at $3/2$. The rapid decay justifies the shift, for example along heights a reciprocal polynomial distance from the zeros using the count and the logarithmic derivative factorization. These estimates are uniform for smooth tests of fixed support with bounded derivatives through any fixed sufficiently large order. Terms with prime powers of exponent at least two cost $O_\phi(d_\rho P^{-1/2}\log P)$ by elementary counting. This gives (2), retaining all ramified factors.

### Paying for changes in each class separately

Use the argument $t=\log(p/P)$ on a circle of length four with fundamental interval $[-1,3)$. Extend $b$ by zero off $[0,\log2)$. Put the uniform probability on each of the circle and $G$. Let $b_{k,\rho}$ be its coefficients in the orthonormal system $e^{2\pi i kt/4}\operatorname{tr}\rho$. For every dyadic $K\ge1$,
$$
     \sum_{K\le |k|<2K,\rho}|b_{k,\rho}|^2\ll J/(DK).
$$
Indeed translate by $1/K$. On this band the multiplier of the difference is bounded away from zero. Its squared $L^2$ norm is at most twice the $L^1$ norm, bounded by $O(J/(DK))$ by integrating the variation in each class. The zero-frequency sum of squares is at most one. Since $\sum_\rho d_\rho^2=D$, Cauchy gives
$$
         \sum_{|k|\le P^5,\rho}d_\rho |b_{k,\rho}|
                            \ll \sqrt J\log P .                      \tag{3}
$$

Take the Fejér mean of degree $\lfloor P^5\rfloor$ in time. At each prime in the support of a fixed smooth cutoff equal to one on $[0,\log2]$ and supported inside $(-1,2)$, the error is at most the local variation within distance $P^{-2}$ plus $O(P^{-3})$ from the Fejér tail. The intervals are disjoint for distinct primes for all sufficiently large $P$, by spacing of the logarithms. Even summing the local variations over **all** classes costs $O(J)$, so the weighted error is $O(J/P)$. This also treats jumps at sample points with arbitrary assigned values counted in the variation.

Multiply the cutoff by $(\log P)/(\log P+t)$ and also by $e^t$ in the $1/P$ version. For $P$ sufficiently large these are uniformly smooth tests in (2). At $p>3$ we have $a_V(p)=-\lambda(p)$ times the inertia average of $\operatorname{tr}\rho$. Divide (2) by $\log P$ and sum using (3). This proves (1), enlarging the absolute constant for bounded $P$. This is the same Fourier inversion operation as in [OpenAI's simultaneous prescriptions](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L7953-L8036), here applied to the signed cubic trace with arbitrary time cuts and explicit conductor cost.

## Simultaneous control of distance and position

Take $F=\mathbf Q(\zeta_m)$. Then $D=\varphi(m)\le m$, $r_F\le m$, and $E$ cannot be contained in $F$. At the primes in question there is no ramification. On each residue class, partition the list of primes $1\bmod3$ into consecutive blocks of $\lceil L^{3+\epsilon}\rceil$ primes with a possible last shorter block. Intersect with common intervals of length $mL^{4+\epsilon}$ in $[P,2P)$. Call the resulting nonempty blocks $\mathcal B$. Their number is at most
$$
                O\left(m+\frac{P/L}{L^{3+\epsilon}}
                           +m\frac{P}{mL^{4+\epsilon}}\right)
                    =O(P/L^{4+\epsilon}).
$$
The number of parts in a common refinement of two interval partitions is at most the sum of the numbers of parts. Choose on each block the sign of its signed sum in (1), extending the signs to a step function in the residue class with at most that many changes. Values on transposition primes are immaterial. Thus $J\ll P/L^{4+\epsilon}$ and
$$
        \sum_{B\in\mathcal B}
           \left|\sum_{p\in B}w(p)\lambda(p)\right|
                       \ll_\epsilon L^{-1-\epsilon/2}.               \tag{4}
$$
We can intersect all blocks with any one subinterval and retain (4). With weight $1/P$ we can match within a block, giving two slots to each split prime. The unfilled slots and unmatched inert primes together number exactly the sum of the absolute count discrepancies. This proves Theorem 1.

For example, on failure of the strict bound take the [set of predicted inert primes](subpower-forecast.md#the-theorem) of positive reciprocal mass and vanishing split mass. In each of its $\gg\log X$ rich dyads and for every permitted $m$, all but $o(P/L)$ of the selected inert primes can be paired with an **unselected split prime** within the two distances, with capacity two. Indeed the selected split primes use only $o(P/L)$ slots. In particular the rule on that dyad must change value at least $\gg P/L^4$ times in total in the ordered lists modulo $m$. To see the stated exponent without $\epsilon$, interpolate the selector itself in each class. Its signed mass is $\gg 1/L$, so (1) requires $J\gg P/L^4$, while $D=o(P/L^4)$.

## An ordinary variation test at constant accuracy

Use the [two-list matrix $G$](subpower-forecast.md#the-matrix), now using $G$ for a matrix, with its fixed cutoffs $\eta,\delta,\kappa$. Its row and column marginals are at most $M\sigma$ for a fixed finite $M$, where $\sigma(v)=1/\prod_{p\in v} p$. The only input about cubic labels in the construction is the table through $X^\delta$. Let $c>0$ be the absolute constant in the [first-prime lower bound](subpower-forecast.md#a-first-prime-and-two-lists).

Take either orientation $G_i$ and $1\le j\le k\le2$. A tuple $u$ is the medium list and $k-1$ other large primes. Put $\pi(u)=1/\prod_{r\in u}r$. Insert $p$ at position $j$ among the large primes, obtaining $v=v(p,u)$. The large prime range is
$$
                 \mathcal P=\{p\equiv1\bmod3:
                           X^{.39}<p\le X^{1-\eta},\ p\text{ prime}\}.
$$
For a subset $H$ of the opposite lists form the bounded function
$$
          B_H(p,u)=\frac{G_i(v,H)}{\sigma(v)}\in[0,M]
$$
with value zero on any inadmissible insertion, including incorrect order. Extend to the product of the individual ranges as in the [partial trace](spectral-forecast.md#tracing-out-all-entries-except-one). Both $\sum_u\pi(u)$ and $\sum_{p\in\mathcal P}1/p$ are bounded independently of $X$ for the fixed cutoffs.

In each dyad of $\mathcal P$ and for each $u$, choose a modulus as in Theorem 1 and form the blocks there. Write $\mathcal A$ for this choice over the whole product. On each block $\mathcal A B_H$ denotes the mean with weights $1/p$ keeping $u$ fixed. Define
$$
     \mathcal V_X=
       \max_{i,k,j,H}\ \min_{\mathcal A}
        \sum_u\pi(u)\sum_{p\in\mathcal P}
             \frac{|B_H(p,u)-(\mathcal A B_H)(p,u)|}{p}.             \tag{5}
$$
The cuts at the ends of the large-prime range are included. Use any fixed $\epsilon>0$. For a computable finite test one can take $\epsilon=1$ and replace $L$ in constructing the blocks and modulus bounds by the integer binary length of the dyadic left endpoint. Constant changes in the cutoffs preserve (4).

**Theorem 3.** For all sufficiently large $X$, either the number $C_X$ of $X<t\le2X$, $t=3\bmod108$, with $t,t-1,t-2$ avoiding $I$, satisfies
$$
             C_X\ \ge\ \frac{c}{486}\frac{\delta^{2/3}X}{\log X},
              \qquad\text{or}\qquad \mathcal V_X\ge c/4000.          \tag{6}
$$
In particular for strict avoidance it suffices to bound (5) below the constant in (6). The choices of moduli can depend on the test $H$.

**Proof.** If the first inequality fails, [telescoping the four large slots](short-forecast.md#applying-the-lemma-twice) gives some orientation and slot with
$$
 \left|\sum_u\pi(u)\beta(u)\sum_{p\in\mathcal P}
                    \frac{\lambda(p)}{2p} B_H(p,u)\right|\ge c/1944
$$
for $|\beta|\le1$. Indeed that argument gives a test taking values in $[0,1]$ on the opposite list. Integrate its superlevel indicators and keep one witnessing the bound. The factor $\beta$ is the test on the remaining entries. All the restrictions involving $p$ are in the insertion convention.

Replace $B_H$ by $\mathcal A B_H$ in this sum. For each $u$ the absolute inner sum is now $O_\epsilon(M(\log X)^{-\epsilon/2})$ by adding (4) with $w(p)=1/p$ over $O(\log X)$ dyads on which $\log P\asymp\log X$. This is uniform even with full knowledge of the labels when choosing the moduli. The outer measures have bounded mass. The error of replacement is at most the sum in (5) for these choices, since $|\lambda|\le2$. Taking the minimum proves (6). $\square$

There is a useful way to read (5) directly on pairs of primes. On each block replace the absolute deviation from the mean by the mean of $|B_H(p,u)-B_H(p',u)|$ with $p'$ independently sampled from that block by reciprocal mass. The sum lies between (5) and twice (5) after the same extrema, by Jensen and the triangle inequality. Every tested difference is now along a progression step at most $L^{4+\epsilon}$ times its modulus and changes the index by only $O(L^{3+\epsilon})$.

### The first missing bound

For a fixed opposite test we have to compare two averages over rows on which only the *name* of a prime was changed. Inserting $p$ fixes a divisor of one shifted integer. Keeping its complementary factor fixed when switching to $p'$ changes the other two integers, including the primality condition at the first site. Equation (4) gives no preservation of those two tests. The observable in (5) averages over the complementary factors **before** taking the absolute difference and uses one and the same $H$ for all pairs. Taking absolute values on individual rows or choosing $H$ separately on each pair loses these two opportunities for cancellation.

A concrete next experiment is to let $m$ contain the small local obstructions of the remaining entries of $u$ and compare the two distributions by interchanging complementary factors on short cycles of blocks. One would have to retain the opposite-list test at a vertex while the incident rows are changed. A bound just on the number of lists or the rank of their correlation matrix cannot by itself do this. An arbitrary selector of $I$ on the prime names gives a rank-one kernel and already has the large variation just proved.
