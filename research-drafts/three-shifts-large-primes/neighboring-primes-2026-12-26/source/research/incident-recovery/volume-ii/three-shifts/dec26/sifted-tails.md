# Two complete large-prime parts on the three-site sieve

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Ordinary comparison for all sites](affine-tails.md) · [Two complete avoidance tests](pair-asymptotic.md) · [Conditional law for clean partitions](pair-partitions.md) · [A count on all three sites](band-survival.md) · [Finite checks](check_sifted_tails.py)

The error in this comparison is relative to the mass of the **joint three-site sieve**. At two of the sites all the prime names and powers above a fixed positive exponent can be tested separately. At the opposite site of a conditional mean one can retain much more, including all of its inert primes at every scale.

## Statement

Take $X<t\le2X$, $t\equiv3\pmod{108}$ and any ordering $w,v,u$ of $t,t-1,t-2$. Let $I$ be the inert primes outside six in $\mathbb Q(\sqrt[3]2)$, $\rho_y(n)$ their avoidance through $y$, $L=\log X$ and
$$
 \mathcal A_y=\{t:\rho_y(w)\rho_y(v)\rho_y(u)=1\},\qquad
 V_j(y)=\prod_{p\le y,\ p\in I}(1-j/p).
$$
Use the constants $C,D$ from [the third-site sieve](third-centers.md#centering-an-arbitrary-test) and put
$$
              B=L^D,\qquad Y=X^{\exp(-C\sqrt{\log L})}.
$$
Uniformly for $1\le y\le Y$, $|\mathcal A_y|\sim (X/108)V_3(y)$ by CRT and the fundamental lemma. Let $v_\circ$ denote $v$ after removing all occurrences of the candidate primes of [the pair comparison](pair-transfer.md#the-comparison) and [the third-site comparison](third-centers.md#centering-an-arbitrary-test). They are all completely split, congruent to one modulo 108 and at most $\exp(L^{.46})$ for large $X$.

Fix $0<\eta<1$, put $Z=X^\eta$, $R(n)=\prod_{q>Z} q^{v_q(n)}$ and write $a_X$ for the ordinary mean of $A(R(n))$ on $X<n\le2X$.

**Theorem 1.** On the uniform distribution on $\mathcal A_y$,
$$
          \mathbb E_y\left|\mathbb E_y[A(R(w))\mid v_\circ]-a_X\right|=o(1) .       \tag{1}
$$
The error is uniform over $1\le y\le Y$ and all complex functions $|A|\le1$, including functions varying with $X$. In particular for any two such functions $A,G$ one has
$$
             \mathbb E_y A(R(w)) G(R(v))=a_X g_X+o(1),              \tag{2}
$$
where $g_X$ is the analogous ordinary mean. The same holds with either $w$ or $v$ divided by its fixed normalization factor $3,2$ or $1$. The uniformity in (1) allows the test to vary with the height. It does not allow a different $A$ at each value of $v_\circ$.

## Removing the third part of the sieve

First replace $\rho_y(u)$ by $\rho_b(u)$, $b=\min(B,y)$, with the multiplier $V_1(y)/V_1(b)$. More precisely set
$$
 \mathcal D_{y,b}=\{t:\rho_y(w)\rho_y(v)\rho_b(u)=1\},\quad
 W(y,b)=V_2(y)\prod_{p\le b,\ p\in I}\left(1-\frac1{p-2}\right).
$$
The density relative to the progression is $(1+o(1)) W(y,b)$, again uniformly by the fundamental lemma. For $|F|,|H|\le1$ invariant under multiplication by the third graph's candidate primes, one has
$$
  \sum_{\mathcal A_y} F(w)H(v)
   =\frac{V_1(y)}{V_1(b)}\sum_{\mathcal D_{y,b}}F(w)H(v)+o(X V_3(y)).           \tag{3}
$$
For $y\le B$ this is immediate. For $y>B$ apply [the centered estimate (3)](third-centers.md#centering-an-arbitrary-test) to $F\rho_y,H\rho_y$ with the progression in the first factor and the no-hit event through $y$ in the interval $(B,Y]$. Its Bernoulli mean is the indicated multiplier. The error $O(XL^{-4})$ suffices here.

For clarity, the [coin removal](third-centers.md#the-sharp-cutoff-and-the-joint-laws) holds on both of these populations. It also holds for the pair graph's coin on $\mathcal D_{y,b}$. Here one can impose precisely the stated masks without enlarging the sieve. Record the two endpoint hit sets at the candidate primes. Except for $O_A(XL^{-A})$ parameters at every fixed $A$, the product of the distinct hits is at most $X^{.01}$ by [the factorial moment bound](pair-transfer.md#the-cost-of-the-coins), which also applies to the smaller third graph groups. Given those sets, impose their hit congruences. At the other candidate primes forbid both endpoint roots. Add the two or three inert roots at every required prime. These latter primes are disjoint from the candidates. All sieve primes are $X^{o(1)}$ uniformly. An upper sieve at level $X^{1/3}$ costs at most a constant times $X$ times the required inert survival product times the independent probability of the two hit sets. This holds uniformly since the progression length is $\gg X^{.99}$. The independent mean of one minus either coin is $o(1)$ by the corresponding coin calculations. Thus dropping either coin costs a relative $o(1)$ against bounded weights. Finally
$$
                \frac{V_1(y)}{V_1(b)} W(y,b)=(1+o(1))V_3(y)
$$
since for $y>B$ the local discrepancy above $B$ is $1+O(p^{-2})$, and for $y\le B$ there is equality. This proves (3) and the normalization assertion there.

## The small cofactor on the actual sparse set

Fix $0<\sigma<\min(1/4,\eta/2)$. We have
$$
  \#\{t\in\mathcal D_{y,b}:R(w)>X^{1-\sigma}\}
                 \ll_\eta \sigma X W(y,b)                           \tag{4}
$$
uniformly in $y$ for sufficiently large $X$ depending on $\sigma$. The same proof works on $\mathcal A_y$.

Write $w=h r$ with $r=R(w)$, $h\le 2 X^\sigma$, $\rho_y(h)=1$. For each such $h$ ignore the fixed progression. Sieve $r$ for absence of **all** primes through $X^{\eta/100}$, and keep the inert masks on $v,u$ exactly as upper-sieve conditions. For $X$ large, $y<X^{\eta/100}$. Every inert sieve prime is a unit on $h$. At that prime the neighbor roots in $r$ are nonzero, and distinct when both are present. The upper sieve of bounded dimension at level $X^{1/3}$ on an interval of scale $X/h$ gives
$$
    \ll_\eta \frac{X}{hL}
          \prod_{p\le b,\ p\in I}(1-2/(p-1))
          \prod_{b<p\le y,\ p\in I}(1-1/(p-1))
      = O_\eta\left(\frac{X}{hL}\frac{W(y,b)}{V_1(y)}\right).
$$
The level error is negligible since $h\le2X^{1/4}$. Now
$$
      \sum_{h\le 2X^\sigma}\frac{\rho_y(h)}{h}
      \le V_1(y)\prod_{p\le2X^\sigma}(1-1/p)^{-1}\ll \sigma L V_1(y)
$$
as $y\le X^\sigma$ eventually. This proves (4). In particular the cost of discarding long divisors will not incur any inverse power of $V_3(y)$. Without sieve masks the same rough-number bound gives an ordinary exceptional proportion $O_\eta(\sigma)$.

## Centering two factors at a time

Möbius inversion as in [the affine comparison](affine-tails.md#from-divisor-tests-to-prime-factors) gives the truncated polynomial and its main term
$$
 P(w)=\sum_{e\mid w} c_e,\qquad
 m_P=\sum_e c_e/e,\qquad
 c_e=\mathbf1_{R(e)=e,\ e\le X^{1-\sigma}}\sum_{d\mid e}\mu(e/d)A(d).
$$
The coefficients, the polynomial on $w\le 3X$, and its main term are $O_\eta(1)$ by the bound on the number of large prime factors and the reciprocal Euler product. The truncation is exact unless $R(w)>X^{1-\sigma}$. By ordinary rounding and the last paragraph, $a_X=m_P+O_\eta(\sigma)+o_X(1)$.

We claim for any $|G|\le1$ invariant at the pair graph's candidate primes that
$$
       \sum_{\mathcal D_{y,b}}(P(w)-m_P)G(v)=o_{\eta,\sigma}(X W(y,b)).             \tag{5}
$$
Insert the pair coin as justified above. Replace the third test by an upper sieve polynomial $U(u)$ at level $b^s$, where $s$ is a sufficiently large fixed parameter. Use the simultaneous upper and lower polynomials $U,\mathcal L$ of [the pair asymptotic](pair-asymptotic.md#approximating-the-clean-test), evaluated at density $1/(p-2)$ on inert primes $p\le b$. The error against the bounded weights is
$$
 \ll_\eta\sum_t \rho_y(w)\rho_y(v)(U-\mathcal L)(u)
     \ll_\eta (e^{-c_0s}+o_X(1))X W(y,b).                           \tag{6}
$$
Indeed the endpoint masks can be evaluated by CRT through $y$ with the additional polynomial. Truncate inclusion-exclusion on their combined hit set at $\lceil C_1\log L\rceil$ terms, where $C_1$ is a sufficiently large fixed constant. The next factorial moment saves any required power of $L$ by taking $C_1$ large, even against absolute values of the third polynomial. To see this, fix a term of the latter with index $d$. A prescribed hit $d\mid u$ rules out endpoint hits at primes of $d$, so the moment costs at most $1/d$ times $(O(\log L))^j/j!$ at order $j$ in the independent model. Sum $1/d$ over these squarefree indices at cost $L^{O(1)}$. All moduli are $X^{o(1)}$ since $(\log L)\log Y=o(L)$ and $b^s$ has fixed log-power size. Thus the same estimate holds on the integers up to negligible total rounding. Given both endpoint exclusions the remaining root has local probability $1/(p-2)$, proving (6).

For the centered term put $T=\exp(L^{.1})$, $T'=\min(y,T)$. In $\rho_y(w)$ retain $\rho_{T'}(w)$ and truncate inclusion-exclusion on the inert primes in $(T',y]$ after $\lceil C_2\log L\rceil$ terms. Call the latter polynomial $J(w)$. The same factorial estimate gives arbitrary log-power precision on increasing $C_2$, since $P-m_P$ stays bounded and the other masks and coin can be dropped in the absolute error. For $U$ one may either use the preceding CRT argument or Cauchy and its divisor moment bounds.

The product $J(w)(P(w)-m_P)$ is a divisor polynomial with zero reciprocal main term, since its two index supports involve disjoint prime sets. Its indices are at most $X^{1-\sigma+o(1)}$, supported on inert primes above $T$ and arbitrary primes above $X^\eta$, and its coefficients are $O_\eta(1)$ by disjointness. The terms of $J$ other than one are absent if $y\le T$. Apply [the pair comparison](pair-transfer.md#the-comparison), with the [extension of the support](pair-partitions.md#divisor-weights-on-a-clean-integer), using $\rho_{T'}$ in place of $\rho_T$ and $G(v)\rho_y(v)$ with the progression imposed on $v$. The smaller initial cutoff is valid in the same proof. In [the small-divisor model and Mellin estimate](pair-transfer.md#the-free-integer-in-the-mellin-estimate) it merely deletes some primes from the extra subset expansion. All remaining divisors of that model are still coprime to every centered index. The truncation, all moment bounds and candidate invariance persist. The term $U(u)$ has the allowed fixed log-power level. The smooth weighted sum is therefore $O_A(XL^{-A})$ for every fixed $A$.

To pass to a sharp interval one can carry out the two approximations first with a smooth weight supported inside $(1,2)$ and then use (6) on the original sharp interval as an upper bound. Strips of relative width $\xi$ at the ends cost $O_\eta(\xi XW(y,b))$ for the original bounded weights by the same upper sieve at fixed $\xi$. Remove the coin on these bounded weights. Taking $X\to\infty$ first and then $s\to\infty$, $\xi\to0$ proves (5).

Apply (3) to $(A(R(w))-a_X)G(v_\circ)$ divided by two, then use (4) and (5), and send $\sigma\downarrow0$. Both candidate families have been removed from $v_\circ$, and the primes through $Z$ do not affect $R(w)$. The resulting $o(1)$ error is uniform over $|G|\le1$. Choosing the phase of the conditional difference proves (1). Applying (1) again with the sites interchanged gives (2). ∎

## What a missing atom now requires

Take $R_i$, $k$, $\delta$, and the band of [the transposition count](band-survival.md#the-two-intervals). For fixed integers $0\le r_i\le k$ let
$$
 F_{\mathbf r}(y)=\frac1{(X/108)V_3(y)}
       \sum_{t\in\mathcal A_y}\prod_i\binom{R_i}{r_i}.
$$
If **any** $r_i=0$ then uniformly through $Y$
$$
              F_{\mathbf r}(y)=\prod_{i=0}^2\frac{m^{r_i}}{r_i!}+o(1) .             \tag{7}
$$
Indeed use (2) with any smaller fixed lower exponent than the band. On one integer the unordered divisor prescriptions have the stated mean by CRT, since even $k$ factors have product $\le X^{1-\delta/4}$. The same one-integer calculation is unchanged on a one-site sieve through $y\le Y$ by the fundamental lemma, using the remaining fixed power of $X$ after the prescriptions. Thus all these coefficients of the product comparison in [the band test](band-survival.md#a-fixed-finite-set-of-tests) have vanishing discrepancy on every interval through $Y$.

This last conclusion is a signed interval bound. Total variation in the cutoff is a stronger assertion. The estimate does not give (7) with all three exponents positive, or even for two exponents on a common sieve through a fixed power of $X$.
