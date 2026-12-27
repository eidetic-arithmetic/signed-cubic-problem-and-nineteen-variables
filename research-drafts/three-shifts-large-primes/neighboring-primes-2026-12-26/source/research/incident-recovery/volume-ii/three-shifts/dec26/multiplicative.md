# An unrestricted multiplicative test against neighboring primes past the square root

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December · [One neighboring prime](beyond-half.md) · [Two separate neighboring primes](two-neighbors.md) · [One-prime deletion](refresh.md)

The comparison here takes **all** parameters in the small-prime sieve. There is no prime-size hypothesis, factorization hypothesis or special choice of cofactor at the site being tested. The multiplicative function may vary with $X$ and need not have a computable mean.

Take $X<t\le2X$, $t\equiv3\pmod{108}$ and $n_i=(t-i)/g_i$, $g_i=3-i$. Permute $i,j,k$ arbitrarily. Write $L=\log X$, $y=X^\zeta$, and $\mathcal S$ for the parameters with no inert prime through $y$ on any of the three sites. Let $\rho$ denote complete avoidance of inert primes of $\mathbb Q(\sqrt[3]2)$. Use either of the following families of tests.

* $\lambda=q$ a prime in $(\sqrt{2X},X^{.503}]$, with $E_\lambda(t)=\mathbf1_{q\mid n_j}$ and $h_\lambda=1/q$.
* Fix $0<v<1/4$, $u=1/2-v$, $b=\min(v,u-v)/1000$. Take $\lambda=(q,r)$ a pair of primes in $(X^u,X^{u+b}]\times(X^v,X^{v+b}]$, with $E_\lambda(t)=\mathbf1_{q\mid n_j,\ r\mid n_k}$ and $h_\lambda=1/(qr)$.

**Theorem 1.** For every $A>0$ and all sufficiently small fixed $\zeta>0$,
$$
 \limsup_{X\to\infty}\frac L X
 \sup_{f}\sum_\lambda\left|\sum_{t\in\mathcal S}
                 f(n_i)(E_\lambda(t)-h_\lambda)\right|
       \ll_A \zeta^A .                                               \tag{1}
$$
Here $f$ runs over all complex multiplicative functions of modulus at most one. In the second family constants and thresholds may depend on $v$. For instance take $f=\rho$. Writing $U=\#\{t\in\mathcal S:\rho(n_i)=1\}$, one has $U\asymp \zeta^{-2/3}X/L$, and **the whole vector** of counts with a fully clean site $i$ is within the error in (1) of $(U h_\lambda)_\lambda$ in the sum of absolute differences. Any Frobenius classes can be prescribed at the neighboring primes. The first family gives counts of distinct parameters. In the second family the marked count has bounded multiplicity.

In either case one may multiply $f(n_i)$ by **an arbitrary bounded function of the full list of prime powers of $n_i$ outside**
$$
                   (\exp(\sqrt L),\exp(\sqrt L\log L)] .             \tag{2}
$$
This may include a different function of the exact factorization at every $X$. Take the bound on its modulus to be one. The supremum in (1) includes these choices as well.

## Reading all but one prime and choosing the table at the erased prime

Let $\mathcal B$ consist of the transposition primes in (2), and let $\omega_*(n)$ be the number of distinct primes from $\mathcal B$ dividing $n$. For $t\in\mathcal S$ with $\omega_*(n_i)>0$, choose one such prime $a$ uniformly. Put $m=n_i/a$. For a table $w$ write
$$
 \Delta_w(a,t)=\sum_\lambda w(a,\lambda)(E_\lambda(t)-h_\lambda).
$$
This is bounded independently of $X$ for $|w|\le1$, by the lower exponents of the primes and their bounded reciprocal sums.

**Theorem 2.** With the same limits and error as in (1), one has
$$
 \limsup_{X\to\infty}\frac L X\sup_{|F|,|w|\le1}
 \left|\sum_{t\in\mathcal S}\frac1{\omega_*(n_i)}
       \sum_{a\in\mathcal B,\ a\mid n_i} F(n_i/a)\Delta_w(a,t)\right|
      \ll_A\zeta^A .                                                 \tag{3}
$$
The summand is zero when $\omega_*=0$. Thus $F$ can read everything left after the deletion, and the table on the neighboring primes can vary arbitrarily with the deleted prime. The two weights must be separated in this way.

To obtain (1), discard the parameters where $a^2\mid n_i$ for some $a\in\mathcal B$, which cost $O(X e^{-\sqrt L})$, and those with $\omega_*(n_i)=0$. For the latter, the cost is $o_\zeta(X/L)$. Sieve the original progression with the three inert roots through $y$ and the one additional root at each prime in $\mathcal B$, using an upper sieve at level $X^{1/2}$. Its dimension is bounded by four and the extra survival factor is
$$
              \prod_{a\in\mathcal B}(1-1/a)\ll(\log L)^{-1/2}
$$
by Chebotarev–Mertens. On the remaining parameters, $f(n_i)=f(m)f(a)$. Insert the extra function of prime powers outside (2) into $F(m)$ together with $f(m)$. Take $w(a,\lambda)=f(a)w_0(\lambda)$ and select $w_0$ by duality. This proves the implication.

## Keeping the sieve inside the square

Put $\theta=.00001$ in the first family and $\theta=b/100$ in the second. Write $c_i(n)$ for the indicator that $n$ avoids inert primes through $y$. Use a polynomial
$$
 W(t)=\sum_{d\le X^\theta}\gamma_d\mathbf1_{d\mid n_j n_k},
 \qquad |\gamma_d|\le\tau(d)^C ,
$$
over squarefree products of inert primes through $y$. Take $\zeta$ sufficiently small that these primes are below every prime in the test family. The following estimate holds with the original interval and progression imposed:
$$
 \sum_{t} W(t)\sum_{a\in\mathcal B,\ a\mid n_i}
              \alpha_{n_i/a}\Delta_w(a,t)
           \ll_{C,M} X L^{-M}                                      \tag{4}
$$
for every $M$, uniformly over $|\alpha|,|w|\le1$.

In the two dispersion proofs cited below the short variable had fixed positive exponent. Here it is subpower. Summing over $d$ after applying those estimates separately would lose the diagonal saving. We include the whole polynomial **before** applying Cauchy.

On a dyadic block write $t=g_i a m+i$, $a\sim N$, $m\sim P$, $NP\asymp X$. Absorb $g_i$ into the short variable in the residue calculations. Split into fixed classes of $a$ modulo $108/g_i$ and absorb the corresponding class of $m$ into $\alpha_m$. The remaining height condition is an interval $J_a$ on $m$. Cauchy in $m$ costs a factor $O(P)$ in the square. For $a=a'$ the second moment inside this factor is
$$
                  \ll_C NP L^{O_C(1)}.
$$
Indeed $\Delta_w$ is bounded, $|W(t)|\le \tau(n_j n_k)^{C+1}$ on the progression, and away from it one can use the polynomial defined by $d\mid(t-j)(t-k)$, identical there. Bound the resulting divisor powers by fixed divisor powers of $g_i a m+i-j$ and $g_i a m+i-k$. For each of these two affine expressions, the needed moments follow by bounding $\tau(n)^B\le\tau_J(n)$ for suitable fixed integer $J$ and deleting a largest factor in an ordered $J$-factorization. The remaining product $e\ll X^{1-1/J}$ has $(e,g_i a)\le2$ on compatible classes because this gcd divides a nonzero shift of absolute value at most two. Thus the count of $m$ is at most $2P/e+1$. Summing against $J\tau_{J-1}(e)$ gives $O_J(P L^{O_J(1)})$ since $P=X^{1-o(1)}$. Use Cauchy for the product of the two moments.

For $a\ne a'$ expand the two copies of $W$. Each $d,d'$ and pair of root assignments imposes either an impossible test or a single class $m\equiv m_*\pmod{d_*}$, $d_*=[d,d']\le X^{2\theta}$. Indeed the inert primes are coprime to the transposition primes $a,a'$ and to $g_i$. No equality of the two assignments is needed. For fixed $a,a'$ and this class the sum over $m$ and the two test indices costs
$$
 \begin{cases}
 O(X^{.997})&\text{in the first family},\\
 O_v(X^{1-3b})&\text{in the second}.
 \end{cases}                                                       \tag{5}
$$
Here are the exact dependencies of this use of the earlier proofs.

* In [the one-prime calculation (4)–(6)](beyond-half.md#the-inverse-phase), the common progression is used only via $m_*$ and $D=d_* g_i^2 aa'$. Now $D\le X^{2\theta+o(1)}<X^{.0042}$, $P\ll X$ and the inverse numerator is nonzero. The same overlap and rounding estimates apply. The mode and constant bounds there give the first line.
* In [the two-prime calculation (3)–(5)](two-neighbors.md#removing-one-prime-weight-while-retaining-a-nonconstant-phase), again only $m_*$ and $D$ occur. Here $D\le X^{2\theta+o(1)}<X^{4.2b}$. Both short variables lie in a common half-open dyad, so both required unit coefficients survive. All [periodic-shift bounds](two-neighbors.md#two-periodic-shifts) are unchanged. The smooth-factor loss is now $O(X^{4b})$ since $P\ll X$. Even with this loss the total oscillatory cost is $\ll X^{1+4b+4b-12.5b+o(1)}$, below the second line. The constant and rounding bounds are unchanged.

The coefficient and assignment cost in summing $d,d'$ is $X^{2\theta+o(1)}$. Since $N=X^{o(1)}$, (5) saves a fixed power in the Cauchy square even after these sums and the $O(N^2)$ choices. The diagonal contribution to the original sum is at most $O_C(X L^{O_C(1)}/\sqrt N)$, and $N\gg\exp(\sqrt L)$. Summing dyadic blocks proves (4).

## Returning to the exact tests

For each $a\mid n_i$ use
$$
          \alpha_m=\frac{c_i(m) F(m)}{1+\omega_*(m)} .
$$
The denominator agrees with $\omega_*(n_i)$ except for repeated prime factors in the band. The total unsigned weight at any $n_i$ is at most one since $1+\omega_*(m)\ge\omega_*(n_i)$ for each such divisor. Also $c_i(m)=c_i(n_i)$. Thus the repeated-factor error for the exact tests is negligible.

Take upper and lower fundamental-lemma polynomials $W^+,W^-$ for the two other sites at level $X^\theta$. Apply (4) with $W^+$. The error in removing that polynomial is bounded by a constant times
$$
 \sum_t (W^+(t)-W^-(t))\, c_i(n_i)
         \sum_{a\in\mathcal B,\ a\mid n_i}\frac1{1+\omega_*(n_i/a)}.  \tag{6}
$$
It suffices to evaluate these two unsigned sieve sums. The prime $a$ in them ranges over transpositions, with all other weights on $m$. Both factors are units at each modulus prime. The [marked large-sieve proof](../sign-transfer.md#transfer-for-a-bilinear-mark) gives the principal density $2^{\omega(d)}/\varphi(d)$ with total error $O_M(X L^{-M})$ against the sieve coefficients. For clarity, on a block the small conductors $q\le L^B$ are at most $(\log N)^{3B}$, so [the small-conductor prime estimate](../../Arithmetic-Records.tex#L635) on $a$ saves arbitrary powers of $L$ on the actual intervals. For larger primitive conductors $q\sim Q$, the separated estimate costs
$$
 L^{O(1)}\left(X/Q+X/\sqrt N+X/\sqrt P+\sqrt X\,Q\right).
$$
There are no extra unit restrictions. In summing multiples of a primitive conductor, divisor and assignment weights cost $\ll \tau(q)^{O(1)} L^{O(1)}/\varphi(q)$ as in [the profile argument](../sign-menus.md#summing-the-discrepancies). To avoid weight losses, first prove the estimate without weights for the sum of the maximum discrepancy per $d$ by this argument with no divisor factors. The maximum is $O(X/\varphi(d))$ since the total mass per integer is at most one. Cauchy then inserts any fixed divisor power and the root multiplicity since $\sum_{d\le X}\tau(d)^J/\varphi(d)\ll_J L^{O_J(1)}$. Choose $B$ large. The lower bound on $N$ and $Q\le X^\theta$ give the asserted saving.

The unsigned principal mass before sieving is $\ll X/(\zeta L)^{1/3}$ by the one-site upper sieve for $c_i$. The difference of sieve multipliers is $O_{A}(\zeta^{A+2})$ times $\prod_{\ell\in I,\ell\le y}(1-2/(\ell-1))\asymp (\zeta L)^{-2/3}$, where $I$ denotes the inert primes. This bounds (6) by the required error and proves (3).

Finally, replacing $c_i$ by $\rho$ in the same unsigned calculation gives a principal mass before sieving of order $X/L^{1/3}$ by the [clean mean in the fixed progression](../../Arithmetic-Records.tex#L653). The omitted cases $\omega_*=0$ have negligible mass on this scale by the one-site sieve through $y$ with the extra transposition exclusion, and squares in the band are negligible too. Restoring those cases after the other two sieves uses the three-site bound following (3). The two multipliers are bounded above and below by positive constants times $(\zeta L)^{-2/3}$ for sufficiently small $\zeta$. This proves the stated order of $U$. ∎
