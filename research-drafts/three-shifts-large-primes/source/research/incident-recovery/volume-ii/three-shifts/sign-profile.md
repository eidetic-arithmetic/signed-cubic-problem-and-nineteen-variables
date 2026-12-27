# One exception with complete small factors at all three sites

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Three shifts](HANDOFF-2026-12-26.md) · [The last-exception inequality](../Three-Consecutive-Cubic-Norms.tex#L2939) · [Prescribed divisors](Prescribed-factors.md#a-lower-bound-with-three-prescribed-divisors)

This result keeps the exact powers of every sufficiently small prime at every site. In particular we can prescribe the signs of all three remaining cofactors modulo three. This forces further prime factors even on the site of the possible last obstruction.

Write $X<t\le 2X$, $t\equiv3\pmod{108}$, $g_i=3-i$, $n_i=(t-i)/g_i$, $Q_i=108/g_i$ and $L=\log X$. Write $I$ for the inert primes in $\mathbb Q(\sqrt[3]2)$, and $G$ for the other primes above three. The normalizing quantities are
$$
 w=X^{1/4},\qquad V_j(w)=\prod_{p\in I,\ p\le w}(1-j/p),
 \qquad H=\frac{X}{108}V_3(w)\asymp X/L .
$$
Use $Y=X^\delta$, where $\delta$ will be small and fixed. Write $m_i$ for the full part of $n_i$ supported on the primes through $Y$. Thus every prime factor of $n_i/m_i$ is above $Y$.

Consider profiles $\mathbf m=(m_0,m_1,m_2)$ of pairwise coprime integers supported on $G\cap[1,Y]$, including arbitrary powers. Put $D=\prod m_i$ and
$$
 \nu(\mathbf m)=\frac1D
 \prod_{p\in G,\ p\le Y,\ p\nmid D}(1-3/p)
 \prod_{p\mid D}(1-1/p).
$$
This is a probability law over the unrestricted profiles. At $p$ the probability of no divisibility is $1-3/p$, and the probability of exponent $a\ge1$ at a given site is $(1-1/p)p^{-a}$.

For the **exact** profile $\mathbf m$, let $C(\mathbf m)$ count fully clean triples and $S(\mathbf m)$ triples with exactly one inert factor across all three sites, counted with multiplicity, that factor exceeding $X^{.319}$.

**Theorem.** For every sufficiently small fixed $\kappa>0$ and every sufficiently small fixed $\delta>0$ depending on $\kappa$, for every $A>0$,
$$
 \sum_{D\le X^\kappa}
 \big(.0004 H\nu(\mathbf m)-2C(\mathbf m)-S(\mathbf m)\big)_+
 \ll_{A,\kappa,\delta} X L^{-A}.
 \tag{1}
$$
Here and below a sum indexed by $D$ runs over the profiles in the indicated range.

**Consequence for signs.** Prescribe any three signs $\sigma_i\in\{1,-1\}$. Then $\gg X/\log X$ parameters counted by $C+S$ satisfy
$$
 \chi(n_i/m_i)=\sigma_i\qquad(0\le i\le2)
$$
for the quadratic character modulo three. In particular, taking all signs negative, each of the three sites has an odd number of transposition prime factors above $X^\delta$, counted with multiplicity. If an inert obstruction occurs, its cofactor after removing all the small primes and the obstruction still has negative sign.

Indeed $\chi(n_i)=1$ and $\chi(n_i/m_i)=\chi(m_i)$. In the reference law $\nu$, every nonempty parity product over a subset of the sites has mean tending to zero. Each transposition prime contributes $1-2k/(p+1)$ if the subset has size $k$, and the prime harmonic sum diverges. Thus each sign pattern has mass $1/8+o(1)$. Also $\mathbb E_\nu \log D=3\sum_{p\in G,p\le Y}\log p/(p-1)=O(\delta L)$, so restricting to $D\le X^\kappa$ discards at most $O(\delta/\kappa)$ of that mass. Apply (1). The conclusion still allows a single inert prime, of positive sign, at any of the sites.

## One-site masses after removing the small primes

Put $V_G(Y)=\prod_{p\in G,p\le Y}(1-1/p)$. We need a version of the [one-site obstruction masses](../Arithmetic-Records.tex#L655) with a rough cofactor. The limit statements below first take $X\to\infty$ at fixed positive parameters, then $\delta\downarrow0$, then $\kappa\downarrow0$.

Fix a site $i$, $m=m_i\le X^\kappa$ and $T=X/m$. Use integers $h$ with $X<g_i m h+i\le 2X$ and $h\equiv m^{-1}\pmod{Q_i}$. Require $h$ free of all primes through $Y$ and of inert primes through $w$. For $j\ge1$ count $h$ having exactly $j$ inert factors with multiplicity. Relative to
$$
 \frac{T}{108}V_1(w)V_G(Y)
 \tag{2}
$$
their upper limits, uniformly over $m$, are at most
$$
 B_j=\frac{b_0}{3^j j!}
 \int_{u_l>1/4,\ \sum u_l<1}
       (1-\textstyle\sum u_l)^{-1/3}\prod_l\frac{du_l}{u_l},
 \qquad b_0=\frac{e^{\gamma/3}4^{-1/3}}{\Gamma(2/3)}.
 \tag{3}
$$
For $j=1$ one may further impose $p\le X^{.319}$ by the corresponding upper endpoint in the integral. Four or more factors have zero limiting mass.

Here are details of the rough count used in (3). For $r$ bounded above and bounded away from zero, put $U=X^r/g_i$. Count $Y$-rough integers $b\in(U,2U]$ supported on $G$, in one unit class modulo $Q_i$. At fixed $\delta$ the count is
$$
 \frac{U}{\varphi(Q_i)\log Y}
 \left(\sum_{\psi\bmod Q_i}\overline{\psi}(a)
             \omega_{\lambda_\psi}(\log U/\log Y)+o_X(1)\right)
 \tag{4}
$$
for the specified class $a$, using $\delta$ smaller than half the lower bound for $r$. Here $\lambda_\psi$ is the prime mean of $\psi(p)\mathbf1_{p\in G}$, and
$$
 f(v)=\mathbf1_{v\ge1}/v,\qquad
 \omega_\lambda(v)=\sum_{k\ge1}\frac{\lambda^k}{k!} f^{*k}(v)
$$
with additive convolution. There are finitely many terms on any bounded interval. To see (4), discard repeated large primes at cost $O(U/Y+\sqrt U)$, expand by ordered prime tuples and use the fixed-field prime theorem on the last prime. With the other $k-1$ primes of product $B$, the main term away from the lower edge is $\lambda_\psi U/(B\log(U/B))$. The range $U/Y<B\le2U/Y$ is negligible for $k\ge2$ by the harmonic prime measure in a strip of vanishing exponent width. The remaining $k-1$ prime sums give $\prod dv_l/v_l$ with $v_l=\log p_l/\log Y$, yielding the stated convolution. The argument is uniform on compact subintervals of $v>1$ by continuity of the terms for $k\ge2$ and passage to converging subsequences.

The principal prime mean is $2/3$. The only other possible nonzero mean is $-1/3$, for the quadratic sign. Indeed the cyclotomic intersection with the $S_3$ splitting field is quadratic, and the two allowed classes have densities $1/6$ and $1/2$. For $\lambda>0$,
$$
 \omega_\lambda(v)\sim e^{-\gamma\lambda}v^{\lambda-1}/\Gamma(\lambda).
 \tag{5}
$$
For completeness the Laplace transform of $\delta_0+\omega_\lambda(v)\,dv$ is
$\exp(\lambda\int_1^\infty e^{-sv}dv/v)\sim e^{-\gamma\lambda}s^{-\lambda}$.
Karamata's Tauberian theorem gives the cumulative mass through $v$ asymptotic to $e^{-\gamma\lambda}v^\lambda/\Gamma(1+\lambda)$. Multiplying the convolution series by $v$ gives
$v\omega_\lambda(v)=\lambda(1+\int_0^{v-1}\omega_\lambda(u)du)$ for $v>1$, proving (5). Also $|\omega_{-1/3}|\le\omega_{1/3}=o(\omega_{2/3})$.

Now remove the $j$ large inert primes $p_l$ first, so $r=1-\log m/L-\sum_l\log p_l/L$. For $r\ge\xi>0$ apply (4) and (5) in the induced unit class, with the $O(1)$ endpoint shift harmless. In fact the shift of the endpoints in $b$ is $O(1)$ per tuple, and these tuples have product $\le T X^{-\xi}$. Use
$$
 V_1(w)V_G(Y)\sim
 \frac{Q_i}{\varphi(Q_i)}\frac{e^{-\gamma}}{\delta L}(4\delta)^{1/3}
$$
by Mertens' formula. After division by (2) the principal factor on the cofactor is $b_0 r^{-1/3}$ in the successive limits, besides $1/\prod_l p_l$. Chebotarev–Mertens on the inert primes gives (3) on the truncated region as $\kappa\downarrow0$. Repeated inert primes above $w$ are negligible. To restore $r<\xi$, fix $b\le 2X^\xi$ and all but the last inert prime. The last prime costs $O(T/(b L\prod_{l<j}p_l))$ by the ordinary prime upper bound. The cofactor reciprocal sum is
$$
 \ll \prod_{Y<p\le 2X^\xi,\ p\in G}(1-1/p)^{-1}
 \ll (\xi/\delta)^{2/3}
$$
for $\delta<\xi$. Thus the normalized endpoint cost is $O(\xi^{2/3})$. Let $\xi\downarrow0$. This proves (3), including the boundary $j=4$.

## Proof of the profile inequality

It suffices to give the lower bound with arbitrary weights $0\le v_{\mathbf m}\le1$ on the profiles in (1), with main term $.0004 H\sum v_{\mathbf m}\nu(\mathbf m)$ and additive error $O_A(XL^{-A})$. Select the profiles of positive deficit at the end. In the main factors below $o(1)$ refers to the same successive limits as for (3). Each of the uniform distribution errors is absorbed at fixed $\delta,\kappa$.

First impose $m_i\mid n_i$ at the three sites. This gives one progression of modulus $108D$. Exactness at $p\mid D$ costs one forbidden class modulo $p$ in the new progression. At the other $G$ primes through $Y$ three classes are forbidden. These tests on $G$ have survival product $D\nu(\mathbf m)$. Independently the inert tests through $w$ cost three classes at each prime.

Use lower and upper linear sieve weights on the inert primes at level $X^{1-3\kappa}$, and upper and lower fundamental-lemma weights on the $G$ primes at level $X^\kappa$. The latter have bounded dimension two, uniformly in the profile, with main factors tending to one since $\kappa/\delta\to\infty$. Combine the lower and upper bounds by the elementary inequality
$$
 ab\ge l_a u_b+u_a l_b-u_a u_b
 \quad(0\le a\le u_a,\ 0\le b\le u_b,\ l_a\le a,\ l_b\le b).
$$
The progression remainders summed over profiles cost $O(X^{1-\kappa+o_X(1)})$, since the number of profiles is $X^{\kappa+o_X(1)}$ and the coefficients cost fixed divisor powers. The resulting lower main factor in units $H\nu(\mathbf m)$ is $f(4)-o(1)$, with $f$ the lower linear sieve function.

On this sifted population charge each site the cost
$$
 c(h)=\mathbf1_{j\ge1}+\mathbf1_{j\ge2}
       +\mathbf1_{j=1,\ p\le X^{.319}},
$$
where $j$ counts inert factors and $p$ in the last term is the unique such factor. Two minus the sum of costs is at most twice the clean indicator plus the specified single-exception indicator, by the [last-exception argument](../Three-Consecutive-Cubic-Norms.tex#L2956).

Fix $i$ and $m=m_i$. For a charged composite $h=n_i/m$, mark an inert $p>w$ and write $h=p b$. Use coefficient $c(h)/j$ summed over the distinct marked prime divisors, dropping repeated large factors at negligible cost. Enforce $b>1$, $Y$-roughness and avoidance of inert primes through $w$ on $b$. The coefficient splits into bounded cofactor weights and fixed prime intervals, by separating the case $j=1$. The cofactor has size at least $Y$ and the prime is at least $w$. Write $R=D/m$. As a function of $h$ the remaining prescriptions impose one unit class modulo $R$. The subsequent sieves impose unit classes modulo $Rd$ with $d$ a sieve index, including a further power at $q\mid R$ when exactness is tested there. At $q\mid m$ exactness already follows from the roughness of $h$, and the other sites are units there.

Use inert sieve level $X^{1/2-4\kappa}$ and $G$ sieve level $X^\kappa$. Thus $Rd\le X^{1/2-2\kappa}$, below $T^{1/2}$ by a fixed power. The [bilinear proof for arbitrary moduli](sign-transfer.md#transfer-for-a-bilinear-mark) gives any prescribed logarithmic saving in $T$, also with fixed divisor powers by Cauchy and the trivial bound $O(T/\varphi(Rd))$. The prime classes on $h$ modulo $Q_i$ are fixed unit classes once $m$ is fixed. The imposed moduli are coprime to six. For fixed $m$ the multiplicity for each $Rd$ is bounded by a fixed divisor power, even for nonsquarefree prescriptions. Summing over $m$ costs at most a logarithm. Repeated large factors cost $O(X^{1+\kappa}/w+X^{1/2+\kappa+o_X(1)})$ even by separately bounding each profile. All progression errors are therefore admissible for arbitrary weights $v_{\mathbf m}$.

The principal sum is the full marked mass because $h$ is a unit at every prime used. Apply the [alternating upper sieve](../Simultaneous-Cubic-Fibres/surface/surface.tex#L78) to the inert tests, of density $2/(p-1)$ through $w$. The limiting upper multiplier is below $1.206$ by the [continuous bound at two](../Simultaneous-Cubic-Fibres/direct/direct.tex#L74), as used in the [last-exception proof](../Three-Consecutive-Cubic-Norms.tex#L2965). The independent upper fundamental-lemma weight for the $G$ tests has multiplier $1+o(1)$. One can first insert this nonnegative upper weight in the counting sequence for the inert upper sieve, since the estimates just given hold for the product levels. For $q\in G$, $q\le Y$, the local exclusions are
$$
 0\quad(q\mid m),\qquad 1/q\quad(q\mid R),\qquad
 2/(q-1)\quad(q\nmid D).
$$
In the middle case the principal denominator changes from $\varphi(R)$ to $\varphi(qR)=q\varphi(R)$. Multiplying the survival factors by $V_G(Y)/\varphi(R)$ from (2) restores exactly $D\nu(\mathbf m)/R$. Similarly $V_1(w)$ times the two inert survival factors gives $V_3(w)$.

The remaining charged case $h=p$ prime has cost negligible as $\delta\downarrow0$. In the progression for $p$ of length comparable to $T/R$, upper sieve for primality through $X^{1/50}$, for both inert tests through the same cutoff and for the exact $G$ tests through $Y$. Assume $\delta<1/50$. At primes above three not dividing $D$ the primality class and the two additional classes, when required, are disjoint. At primes dividing $m$ there is just the primality class. At primes dividing $R$ only the extra valuation class is needed. Thus the survival product is
$$
 \ll L^{-5/3}\prod_{q\le Y,\ q\in G,\ q\nmid D}
                     (1-2/(q-1)).
$$
The dimension is bounded by three and an upper sieve at level $X^{1/3}$ gives this factor with a constant independent of small $\delta,\kappa$, plus $O(X^{1/3+o_X(1)})$ per profile. Dividing by the survival product in $H\nu(\mathbf m)$ costs at most $O(L^{-2/3}/V_G(Y))=O(\delta^{2/3})$ relative to that unit. The local comparison at $q\mid D$ is exact because there is only one excluded class. This also explains why no large-prime condition on the prescribed factors is needed.

Combining these bounds gives, in the chosen units, the lower main factor
$$
 2f(4)-3(1.206)(B_1+2B_2+2B_3)
 -1.206\,b_0\int_{1/4}^{.319}\frac{du}{u(1-u)^{1/3}}-o(1).
$$
The [certified estimates](../Three-Consecutive-Cubic-Norms.tex#L2984) put the part before the last integral above $.1858356$ and the integral with its coefficient below $.1852403$. The remaining difference is strictly greater than $.0004$ for sufficiently small fixed parameters in the stated order. This proves (1). ∎
