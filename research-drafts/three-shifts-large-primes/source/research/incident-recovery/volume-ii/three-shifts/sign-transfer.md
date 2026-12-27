# A divisor weight on one shift and prime factors on another

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Three shifts](HANDOFF-2026-12-26.md) · [Central strip](sign-hyperbola.md#restoring-a-central-divisor-strip) · [Bilinear estimate](../Arithmetic-Records.tex#L715)

Write $L=\log X$, $n_i=(t-i)/(3-i)$ on $X<t\le2X$, $t\equiv3\pmod{108}$, and use uniform expectation over this progression. Write $\chi$ for the quadratic character modulo three, $r=1*\chi$ and
$$
 c_6=L(1,\chi)\prod_{p\mid6}(1-\chi(p)/p)>0 .
$$
The symbol $L(1,\chi)$ denotes the Dirichlet value. The weight $r(n)$ is nonnegative and vanishes if a transposition prime has odd exponent.

## Transfer for a bilinear mark

**Theorem.** Fix $i\ne j$ and $0<\epsilon<1/2$. Consider the mark
$$
 A(n)=\sum_{ph=n}\alpha_p\beta_h,
$$
where $p$ is a prime in a subinterval of $[X^\epsilon,X^{1-\epsilon}]$ in a fixed Frobenius class for the splitting field of $x^3-2$. On these primes $\alpha_p$ is either one or $\log p/L$. The cofactor coefficients $\beta_h$ are arbitrary with $|\beta_h|\le1$. Then
$$
 \mathbb E\big[A(n_i)r(n_j)\big]
 =2\mathbb E\big[A(n_i)C(n_i)\big]+O_\epsilon(L^{-1/40}),
 \qquad
 C(n)=\prod_{p\nmid6n}
 \left(1+\frac{\chi(p)}{(p-1)(1-\chi(p)/p)}\right).
 \tag{1}
$$
The Euler factors are taken in increasing prime order. The factor $C(n)$ retains the local correction when $\beta$ depends on small prime divisibility.

**Proof.** The mark is bounded by $O_\epsilon(1)$, since there are at most $O_\epsilon(1)$ possible distinct marked primes. Choose $D=\sqrt X/L^K$ for a sufficiently large fixed $K$. The [central-strip estimate](sign-hyperbola.md#restoring-a-central-divisor-strip) replaces $r(n_j)$ by $2\sum_{d\mid n_j,d\le D}\chi(d)$ at the stated cost in expectation. The fixed change of scale and endpoints in $n_j$ only change the constants. One can directly use the same proof with $n_j\asymp X$, replacing the constants in the strip bounds.

All contributing $d$ are coprime to $6$. The condition $d\mid n_j$ imposes the unit class $(j-i)/(3-i)$ modulo $d$ on $n_i$. We use the following form of the [marked distribution argument](../Arithmetic-Records.tex#L715), with a sum over all moduli and the principal term restricted to units.
$$
 \sum_{d\le D,(d,6)=1}\max_{(b,d)=1}
 \left|\mathbb E[A(n_i)\mathbf1_{n_i\equiv b\ (d)}]
 -\frac{\mathbb E[A(n_i)\mathbf1_{(n_i,d)=1}]}{\varphi(d)}\right|
 \ll_\epsilon L^{-1}.
 \tag{2}
$$
For clarity, separate the fixed unit classes of $p,h$ modulo $108/(3-i)$ and divide both variables into dyadic blocks $P,H$ with $PH\asymp X$. Orthogonality separates off the displayed principal term. For a nonprincipal character induced from conductor $q$ write $d=q\ell$, retaining coprimality to $\ell$ on both factors. For $q\le L^B$ the [small-conductor prime estimate](../Arithmetic-Records.tex#L623) with the product interval imposed gives arbitrary logarithmic savings, with at most $O(\log X)$ primes removed by $\ell$ for each fixed cofactor. Indeed $q$ is prime to six and the fixed prime classes are allowed there. Summing over $q\le L^B$ and $\ell$ with $1/\varphi(d)\le1/(\varphi(q)\varphi(\ell))$ costs only powers of $L$.

At larger conductors $q\asymp Q$, apply the primitive multiplicative large sieve separately to the two factors and Cauchy–Schwarz. Before division by the population size the bound for fixed $\ell$ is
$$
 \ll\frac{L^{O(1)}}{\varphi(\ell)}
 \left(\frac{X}{Q}+\frac{X}{\sqrt P}+\frac{X}{\sqrt H}+\sqrt X\,Q\right).
$$
The truncated Perron separation of the product interval in the [same proof](../Arithmetic-Records.tex#L747) applies without change. The argument did not require $q$ and $\ell$ to be coprime or $d$ to be squarefree. Both lengths exceed fixed powers, and $L^B\ll Q\ll\sqrt X/L^K$. Sum over $\ell$ and the blocks, first choosing $B$, then $K$ sufficiently large. This proves (2).

It remains to restore the Euler product. Uniformly for $n\asymp X$,
$$
 \sum_{d\le D,(d,6n)=1}\frac{\chi(d)}{\varphi(d)}
 = C(n)+O(D^{-1/2} X^{o(1)}).
$$
Indeed $\mathbf1_{(d,6n)=1}\chi(d)d/\varphi(d)=(\chi*g_n)(d)$ with $g_n$ multiplicative, supported on squarefree numbers, and
$$
 g_n(p)=\begin{cases}
 -\chi(p),&p\mid6n,\\
 \chi(p)/(p-1),&p\nmid 6n.
 \end{cases}
$$
The sum $\sum_e|g_n(e)|/\sqrt e$ is $X^{o(1)}$ by the divisor bound on $6n$ and absolute convergence at the remaining primes. Use $\sum_{m\le T}\chi(m)/m=L(1,\chi)+O(1/T)$ in the convolution. The product $L(1,\chi)\sum_e g_n(e)/e$ is precisely $C(n)$. Substitution into (2) proves (1). ∎

## Labelled prime factors at fixed positive scales

**Corollary.** Under the probability measure proportional to $r(n_j)$, the joint law of all prime factors of $n_i$ of logarithmic exponent above any fixed $\epsilon>0$, with their Frobenius classes, has the same limit as under the uniform measure. More precisely, for distinct primes $p_1,\ldots,p_k$ with $u_l=\log p_l/L$ in fixed subintervals $J_l\subset[\epsilon,1]$ and with prescribed classes of densities $c_l\in\{1/6,1/3,1/2\}$, the expected number of ordered tuples dividing $n_i$ tends to
$$
 \int_{u_l\in J_l,\ \sum u_l<1}\prod_{l=1}^k c_l\,\frac{du_l}{u_l}.
 \tag{3}
$$
For example the limiting probability of an allowed prime above $\sqrt{2X}$ on site $i$ is $(2/3)\log2$. Conditional on such a prime, the signs of its cofactor are negative and positive in proportions $3/4$ and $1/4$, respectively.

**Proof.** Write $A$ for the tuple count, initially also cutting every prime at $X^{1-\eta}$ for a fixed $\eta>0$. It is bounded in terms of $k,\epsilon$. Repeated factors $p^2\mid n_i$ with $p>X^\epsilon$ have probability $O(X^{-\epsilon}+X^{-1/2})$ under uniform counting, and negligible weighted mass by the divisor bound for $r$. Thus one can mark $p_1$ and place all the other tests on its cofactor, ignoring repeated primes, using (1) after dividing the cofactor weight by a fixed bound.

The function $C(n_i)$ can be approximated in mean by its factors at primes up to any sufficiently large fixed cutoff $Z$, uniformly in the upper limit as $X\to\infty$. In fact write
$$
 C(n)=C(1)\prod_{p\mid n,\ p>3}(1+a_p),
 \qquad a_p=O(1/p).
$$
Expand the product. The terms with a prime above $Z$ cost $O(\sum_{p>Z}p^{-2})$ in mean, since $\Pr(d\mid n_i)\ll 1/d$ for $d\le 2X$ coprime to six and $\prod_{p>3}(1+|a_p|/p)<\infty$. At each fixed set of primes the large tuple count has the uniform limiting distribution in the induced progressions. Indeed when $\prod_l p_l\le X^{1-\nu}$ the elementary remainders total $O_{k,\epsilon}(X^{-\nu})$ in expectation, since the product determines the tuple up to permutation. The remaining products up to $2X$ cost $O_{k,\epsilon}(\nu)+o(1)$ by the trivial bound $O(1/\prod_l p_l)$ and Chebotarev–Mertens in the boundary strip. This also gives (3) under uniform counting. Thus $\mathbb E[A C(n_i)]=c_6\mathbb E A+o(1)$, since the mean local factor at $p>3$ is
$$
 \frac1p+\left(1-\frac1p\right)
 \left(1+\frac{\chi(p)}{(p-1)(1-\chi(p)/p)}\right)
 =(1-\chi(p)/p)^{-1}.
$$
As $\mathbb E r(n_j)=2c_6+o(1)$ by [the hyperbola formula](sign-hyperbola.md#restoring-a-central-divisor-strip), (1) proves (3) with the cutoff.

For the upper endpoint sum $\log p/L$ over all prime classes in $[X^\eta,X^{1-\eta}]$ at site $i$. Its weighted expectation tends to $1-2\eta$ by the result just proved, using step approximation. The sum over all primes is at most $1+O(1/L)$ pointwise. The weighted probability of a prime above $X^{1-\eta}$ is therefore at most $2\eta/(1-\eta)+o(1)$. Let $\eta\downarrow0$ to complete (3). The number of primes above $X^\epsilon$ is bounded independently of $X$, so the mixed factorial moments determine all the asserted interval-count laws. The factor $\sqrt2$ in the example is harmless by shrinking a fixed interval about exponent $1/2$. ∎

Only two sites enter this transfer. A further divisor restriction on the third site would multiply the modulus in (2), which already reaches the half level. Also the weight $r$ can favor integers with large split or inert prime multiplicity. It does not enforce the strict avoidance condition.
