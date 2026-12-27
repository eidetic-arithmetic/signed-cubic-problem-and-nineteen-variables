# A sharp single-site limit for the common Selberg square

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The marked estimate](../../Arithmetic-Records.tex#L715) · [A successful asymmetric use of two sieves](full-pascadi.md) · [An obstruction for abstract labels](../Weighted-labels.md)

Use $X<t\le2X$ with $t\equiv3\bmod108$, $n_i=(t-i)/(3-i)$ and $I$ the inert primes above three in $\mathbb Q(\sqrt[3]2)$. Write $K_i$ for the indicator that $n_i$ has no inert prime factor. Fix $0<\epsilon<1/4$. Consider
$$
 W(t)=\left|\sum_{d_i\mid n_i,\ i=0,1,2}\lambda_{d_0,d_1,d_2}\right|^2
$$
with arbitrary complex coefficients on pairwise coprime squarefree products of $I$ primes, satisfying
$$
 d_0d_1d_2\le X^{1/2-\epsilon},\qquad
 |\lambda_{d_0,d_1,d_2}|\le C^{1+\omega(d_0d_1d_2)} .
$$
Fix a site $i$ and suppose that on its face $d_i=1$ we also have $d_j d_k\le X^{1/4-\epsilon}$ for the other two indices. There is no such extra restriction away from that face.

**Theorem.** For every fixed $A>0$,
$$
 \sum_t K_i W
 \ \le\ \left(\frac{3\sqrt3}{2\pi}\,(1/2-\epsilon)^{1/3}+o(1)\right)
            \sum_t W+O_{A,\epsilon,C}(X(\log X)^{-A}).              \tag{1}
$$
The constant is sharp with just the one face restriction. The same bound holds for sums of squares with a fixed power of $\log X$ terms by increasing $A$.

In particular if all three face restrictions hold then
$$
   \sum_t (K_0+K_1+K_2-2)W
       \le -.030\sum_t W+O_{A,\epsilon,C}(X(\log X)^{-A})           \tag{2}
$$
for large $X$, since $9\sqrt3/(2\pi\,2^{1/3})<1.970$. Thus this common square and the first moment of the number of clean sites cannot give the desired lower bound, even with different coefficients for every assignment of actual prime names. The proof gives an inequality on the integers. It does not assume a joint law on the three entire sites.

## A conditional comparison for the numerator

Use independent categorical variables over $q\in I$, $q\le X$. At $q$ assign each of the three sites probability $1/q$ and leave the prime unassigned otherwise. A divisibility by $q$ means that it was assigned to the corresponding site. Let $\mathbb E$ refer to this model, $B_i$ the event that no prime is assigned to $i$, $V=\prod_{q\in I,\ q\le X}(1-1/q)$ and $W_0$ the square using only the face $d_i=1$. Put $L=\log X$, $Y=X/108$ and $C_0(z)=e^{-\gamma z}/\Gamma(1+z)$.

Expansion and CRT give
$$
         \sum_t W=Y\mathbb E W+O(X^{1-\epsilon}).                   \tag{3}
$$
In fact the two coefficient indices together cost $X^{1-2\epsilon+o(1)}$, and each combination specifies either one progression or none. At a given prime the three roots are disjoint.

We claim the following uniform comparison for every fixed $A$:
$$
    \sum_t K_i W
       = (C_0(-1/3)+o(1))Y\mathbb E[W\mathbf1_{B_i}]
                         + O_{A,\epsilon,C}(XL^{-A}).              \tag{4}
$$
On $K_i=1$ only $W_0$ remains. Fix $\eta=10^{-3}$ and then $0<\delta<\eta$. Mark an allowed prime $p\in(X^\delta,X^\eta]$ on $n_i=p h$, using the cofactor weight
$$
     \rho(h)/(1+\Omega_*(h)),
$$
where $\rho$ is the clean indicator and $\Omega_*$ counts primes in this interval with multiplicity. This counts the clean integers having a mark once up to repetitions of a marked prime. The total repetition error is negligible to every logarithmic order, even multiplied by $W_0\le X^{o(1)}$ by the divisor bound. The mark splits into the two allowed Frobenius classes.

Apply [the marked distribution estimate (5)](../../Arithmetic-Records.tex#L715) to the expanded $W_0$. The moduli are at most $X^{1/2-2\epsilon}$, with divisor-power costs including assignments, and the marked integer is a unit there. All prescribed classes are units. For a unit residue each assigned prime costs $1/(q-1)$, exactly its probability for that other site given $B_i$. Thus the main term is the one-site marked mass times $\mathbb E[W_0\mid B_i]$, with error $O_{\delta,A,\epsilon,C}(XL^{-A})$.

The one-site clean mass is $(C_0(-1/3)+o(1))YV$ by [the fixed-class mean (3a)](../../Arithmetic-Records.tex#L652). To control missing marks in both the one-site mass and the numerator we prove
$$
 \sum_{t:\,K_i=1,\ \Omega_*(n_i)=0} W_0(t)
        \ll \delta^{2/3}Y V\,\mathbb E[W_0\mid B_i]
                         +O_{\epsilon,C}(X^{.6}).                  \tag{5}
$$
The constant on the first term is independent of $\delta$. This applies also with $W_0=1$.

### Missing marks against an arbitrary nonnegative square

On the $i$ site exclude inert primes through $X^\eta$ and all allowed primes in the marked interval. Use the even Bonferroni upper polynomial of order $2(j+1)$ on each band $(X^{\eta 2^{-j-1}},X^{\eta 2^{-j}}]$, $j\ge0$, and take their product. The level is at most $X^{8\eta}$. These polynomials are nonnegative and majorize simultaneous avoidance. Multiplying by $W_0$ and expanding gives their independent model expectation times $Y$, with total CRT error $O_{\epsilon,C}(X^{.6})$ by the two face lengths and this level. Adjoin independent Bernoulli variables of probabilities $1/q$ for the allowed primes in the interval.

Condition now on the assignments to $j,k$ at all inert primes, leaving a prime **available** if neither of these sites was assigned to it. Here $j,k$ again denote sites. The remaining $i$-site hits at available inert primes are independent with probabilities $1/(q-2)$. At unavailable primes they are impossible. The face square is fixed by the conditioning.

Uniformly in these choices the expectation of the upper polynomial is at most a constant times the exact conditional survival. Indeed, each band has bounded sum of hit probabilities and individual probabilities bounded away from one. So its survival is bounded below absolutely, while the even truncation error is at most the next binomial moment, bounded by $C_1^{2j+3}/(2j+3)!$ in band number $j$. These relative errors cost a bounded factor in the product. The additional allowed-prime survival is $\ll_\eta\delta^{2/3}$ by Mertens in the fixed field. Extending the inert exclusions from $X^\eta$ to $X$ costs only a bounded factor since $\sum_{X^\eta<q\le X}1/(q-2)\ll_\eta 1$ over primes. After averaging, the full inert survival against $W_0$ is exactly $V\mathbb E[W_0\mid B_i]$. This proves (5).

Sending $\delta\downarrow0$ after the upper limit in $X$ proves (4). For the uniform formulation, one can first obtain any prescribed fixed relative tolerance by choosing $\delta$, then absorb the fixed constants on the logarithmic errors by proving those estimates at exponent $A+1$. Increasing the large-$X$ cutoffs along tolerances tending to zero gives the stated form.

## How much of the square can sit on a clean site?

Keep the conditioning on the other two sites. Let $Z_q$ be the Bernoulli variable for $i$ at an available prime and put $h_q=1/(q-2)$. The inner polynomial of $W$ is now a linear combination of monomials in the $Z_q$ indexed by squarefree $d\le R=X^{1/2-\epsilon}$. It lies in the span of the orthonormal products indexed by these same $d$, using
$$
            (Z_q-h_q)/\sqrt{h_q(1-h_q)} .
$$
Indeed the index set is closed under taking divisors. Cauchy at the all-zero vector bounds the squared value by the conditional mean square times
$$
               \sum_{d\le R}\prod_{q\mid d}\frac{h_q}{1-h_q},
$$
where $d$ ranges over squarefree products of available primes. Multiply by the conditional probability of all zeros. The resulting multiplier is precisely
$$
       \mathbb P\left(\prod_{\text{available }q}q^{Z_q}\le R
                       \,\middle|\,\text{other two sites}\right).    \tag{6}
$$

Except for negligible weighted mass, at most $L^2$ primes are unavailable. In fact the unconditioned mean number is $O(\log L)$ and independence bounds the probability of exceeding $L^2$ by $\exp(-L^2+O(\log L))$ using the exponential moment at one. Also $\mathbb E W^2\ll L^{O_C(1)}$, since the number of possible divisors and the coefficient bound cost at most a fixed constant to the power of the total number of assigned primes. Thus the exception contributes less than any logarithmic error.

For all remaining choices (6) is uniformly at most
$$
                C_0(1/3)(1/2-\epsilon)^{1/3}+o(1).
$$
For detail couple to independent primes with probabilities $1/q$ at every inert prime through $X$. On available primes this can only decrease the product. The expected omitted log mass on the scale $L$ is $o(1)$ uniformly, by Mertens below $e^{\sqrt L}$ and the bound $L^2 e^{-\sqrt L}$ above it. Markov and the [continuous limiting Selberg distribution](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L72) give the claim, since the law for intensity $(1/3)\,du/u$ has distribution function $C_0(1/3)x^{1/3}$ for $0<x\le1$.

Average the conditional estimate and substitute it in (4), using $W=W_0$ on $B_i$. Now (3) and $C_0(-1/3)C_0(1/3)=3\sqrt3/(2\pi)$ prove (1). ∎

For sharpness in (1) take the one-site optimal Selberg square at divisor cutoff $R$ and density $1/q$, with constant coefficient one. The usual coefficients are bounded by one. The all-zero evaluation is one and the independent model mean square is the reciprocal of $\sum_{d\le R}\prod_{q\mid d}1/(q-1)$ over squarefree inert products. This follows also by using the all-zero evaluation vector in the orthonormal basis above without the other sites. The normalized denominator $V\sum_{d\le R}\prod_{q\mid d}1/(q-1)$ tends to $C_0(1/3)(1/2-\epsilon)^{1/3}$. Equation (3) gives the denominator on the integers and the one-site clean mean gives the numerator, attaining (1). The two additional face restrictions of (2) are not asserted in this sharpness example.
