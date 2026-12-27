# Three large primes and the classes of two of them

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Thread](../README.md) · [Three-shift handoff](HANDOFF-2026-12-26.md) · [Marked distribution estimate](../Arithmetic-Records.tex#L715)

Use $X<t\le 2X$, $t\equiv3\pmod{108}$ and $n_i=(t-i)/(3-i)$, $0\le i\le2$. A prime outside $6$ is allowed if it is not inert in $\mathbb Q(\sqrt[3]2)$. Write $S_\delta$ for the parameters avoiding all inert divisors through $X^\delta$ at all three sites. For every fixed sufficiently small $\delta>0$, the linear sieve gives $|S_\delta|\asymp_\delta X/\log X$.

**Theorem.** For every sufficiently small fixed $\delta>0$, a positive proportion of $S_\delta$ has a prime $p_i>\sqrt{2X}$ at each site, with at least two of the three $p_i$ allowed. The proportion is at least $.002$ for all sufficiently large $X$.

**Prescribing one site instead.** Fix $i$, $1/2<a<b<1$ and either one of the two allowed Frobenius classes. For all sufficiently small fixed $\delta>0$, there are $\gg_{a,b,\delta} X/\log X$ members of $S_\delta$ with all three $p_j>\sqrt{2X}$, with $p_i\in(X^a,X^b]$ in that class and with $n_i/p_i$ fully clean. In this assertion there is no class restriction at the other two large primes. In particular one may prescribe either sign for the whole cofactor $n_i/p_i$ modulo three, since $n_i\equiv1\pmod3$ and the transpositions have negative sign.

The two conclusions require separate arguments. Neither requires a distribution theorem for two simultaneous large prime factors. In the first conclusion the cofactors can have inert divisors above $X^\delta$. Thus these counts leave the [strict lower bound](HANDOFF-2026-12-26.md) open.

## The moment estimates

Use expectation on $S_\delta$. An $o(1)$ below tends to zero by taking the upper limit in $X$ first and then letting $\delta\downarrow0$. Put
$$
 A_i=\frac1{\log n_i}\sum_{p\le\sqrt{2X}}v_p(n_i)\log p,
 \qquad B_i=1-A_i.
$$
Then $B_i$ is zero or $\log p_i/\log n_i$ for the unique prime $p_i>\sqrt{2X}$ dividing $n_i$. Split $B_i=H_i+F_i$ according as this prime is allowed or inert. For $s=.24$ let $W_i$ denote the part of $A_i$ through $X^s$.

For distinct $i,j,k$ one has
$$
 \mathbb E A_i=1/2+o(1),\qquad
 \mathbb E A_iA_j=1/4+o(1).
 \tag{1}
$$
For $M_i=H_i,F_i$, respectively, write $\mathbb E_{M_i}$ for expectation weighted by $M_i$ and renormalized. Then
$$
 \begin{aligned}
 \mathbb E H_i&=1/3+o(1),&\mathbb E F_i&=1/6+o(1),\\
 \mathbb E_{M_i}A_j&=1/2+o(1),&
 \mathbb E_{M_i}A_jA_k&\ge 1/8-o(1),\\
 \mathbb E_{M_i}W_j&=s+o(1),&
 \mathbb E_{M_i}W_j^2&=3s^2/2+o(1).
 \end{aligned}
 \tag{2}
$$

Here are details of the estimates. Write $L=\log X$ and $Y=X^\delta$. The linear sieve on the original progression gives
$$
 |S_\delta|=(1+o(1))\frac X{108}\prod_{p\le Y,\ p\text{ inert}}(1-3/p).
$$
In the moment calculations replace $\log n_i$ by $L$, at uniform cost $O(1/L)$. With $u=\log p/L$, a sum over one specified prime divisor with weight $u$ gives limiting measure $du$. For a repeated occurrence of the same prime in a square the weight $u^2$ gives $u\,du$. This follows from Mertens' formula with divisibility probability $1/p$.

For precision, first restrict the primes in $A_j,W_j$ to fixed positive exponent intervals bounded away from zero and the upper endpoint $1/2$, with total exponent below $1-\epsilon$ in (1) or below $1/2-\epsilon$ in (2). In (2) also restrict the marked prime to $\sqrt{2X}<p_i\le X^{1-\eta}$, $\eta>0$ fixed. All these primes exceed $Y$ when $\delta$ is sufficiently small. Repeated prime powers then cost $o_X(1)$ after normalization by the elementary count of multiples of squares. At different sites the primes are distinct by the shift differences. Diagonals deleted from a product measure cost $o_X(1)$ as well.

For (1) the indicated divisors give a single progression per tuple. Sieve the three remaining roots through $Y$ at level $X^{\epsilon/2}$. The summed CRT remainders are $O(X^{1-\epsilon/2+o_X(1)})$. The linear sieve main factors tend to one as $\delta\downarrow0$. This proves the claimed product measures on the restricted ranges.

For (2) use $n_i=p_i h$, with $h$ avoiding the inert primes through $Y$. The [bilinear estimate](../Arithmetic-Records.tex#L715) applies with the other prescribed prime divisors included in the modulus, using the version with [principal sum restricted to units](Prescribed-factors.md#a-lower-bound-with-three-prescribed-divisors). In detail, if $R$ is the product of the distinct other prescribed primes and $d$ is a remaining sieve index through level $X^{\epsilon/2}$, then $Rd\le X^{1/2-\epsilon/2}$ and the imposed residue classes are units. The multiplicity at a fixed modulus is at most a fixed divisor power. The primitive-character large sieve proof there works unchanged for squarefree moduli coprime to $6$, retaining the unit restriction for all factors. In particular, for an imprimitive character of conductor $q\le L^C$ the extra restriction on $p_i$ excludes only $O(\log X)$ primes dividing the modulus from each prime sum. The small-conductor saving survives since the prime interval has power size.

The principal numerator is independent of $d$, because the marked site avoids all these sieve primes. The coprimality restriction at $R$ can be removed after sieving. Its error, with the factor $1/\varphi(R)$, is bounded by
$$
 \ll \frac X{\varphi(R)}\sum_{r\mid R,\ r\text{ prime}}1/r
$$
before applying the remaining survival product, by uniqueness of the marked prime and the count of multiples of $r$. This is negligible even summed over the tuples, whose primes exceed a fixed power of $X$. Also $\varphi(R)\sim R$ uniformly. Sieve the other two roots of densities $2/(p-1)$ at the inert primes through $Y$ using upper and lower linear sieve bounds. The main factors tend to one, and multiplying this survival product by the marked site's $\prod(1-1/p)$ gives $\prod(1-3/p)$.

At the marked site alone the main mass relative to $(X/108)\prod(1-1/p)$ is the density of its class times $1/2-\eta+o(1)$. Indeed, fix $p_i$ and sieve the cofactor in its induced unit progression through $Y$ at level $X^{\eta/2}$. The total progression errors are $O(X^{1-\eta/2+o_X(1)})$. Sum $\log p_i/(p_i L)$ by Chebotarev. This gives the stated measures on the restricted ranges, including the same-site diagonal $\int_0^s u\,du$ in the square.

For (1), remove a strip of width $\epsilon$ at the upper end of each prime range, then restore it at cost $O(\epsilon)+o(1)$ by the one-prime estimate. The omitted exponents below $\epsilon$ have expected log-mass $O(\epsilon)+o(1)$ too. To see this, for each allowed prime $p\le X^\epsilon$ sieve on its multiples through $Y$ at level $X^{1/2}$, for $\epsilon<1/4$. At an inert $p>Y$ the same bound applies, and inert $p\le Y$ contribute zero. The sum of the extra powers costs $O(1/L)$ in normalized expectation by the same bound for $p^a\le X^{1/4}$, $a\ge2$, using $\sum_{p,a\ge2}\log p/p^a<\infty$. Larger powers with base $p\le X^\epsilon$ occur on $O(X^{3/4+\epsilon})$ integers by taking the first power exceeding $X^{1/4}$. Prime powers with base above $X^\epsilon$ were already removed. All factors are bounded, so these estimates also restore the ranges in (2).

Finally $\mathbb E B_i=1/2+o(1)$ by (1). Subtracting the sum over both classes of allowed primes and the inert primes up to $X^{1-\eta}$ bounds the discarded marked tail by $\eta+o(1)$, and we can send $\eta$ to zero. The lower estimate in (2) retains just the contributions from $u+v<1/2$ at the other two sites. Their limiting area is $1/8$. For $W_j^2$ the entire square fits since $2s<1/2$. This proves (1) and (2).

## Two bounds for the same weighted count

Let
$$
 T=\mathbb E B_0 B_1 B_2,\qquad
 D=\sum_i \mathbb E H_i B_j B_k - T,
$$
where $j,k$ are the remaining two sites in each term. Pointwise the score in $D$ vanishes unless all three large primes are present. It is then their product of log weights times the number of allowed large primes minus one times that same product.

First, by (2),
$$
 \mathbb E_{H_i}B_jB_k
 =1-\mathbb E_{H_i}(A_j+A_k)+\mathbb E_{H_i}A_jA_k
 \ge 1/8-o(1).
$$
Consequently $D\ge 1/8-T-o(1)$.

For the second bound we need a strict saving over estimating $F_i B_j B_k$ by $F_i B_k$. Under $\mathbb E_{F_i}$ the variance of $W_j$ is $s^2/2+o(1)$ by (2), and that of $B_k$ is at most $1/4$. Cauchy–Schwarz gives
$$
 \mathbb E_{F_i} A_j B_k
 \ge \mathbb E_{F_i} W_j B_k
 \ge s\left(\tfrac12-\tfrac1{2\sqrt2}\right)-o(1)
 >.035-o(1).
$$
Thus $\mathbb E_{F_i}B_jB_k\le .465+o(1)$ and
$$
 D=2T-\sum_i\mathbb E F_iB_jB_k
 \ge 2T-.2325-o(1).
$$
Adding twice the first bound to the second gives $3D\ge .0175-o(1)$. The positive part of the score is at most two and requires two allowed large primes. This proves the first assertion.

## A clean marked site of either cofactor sign

For the second assertion give the marked site weight $M_i=1$ precisely when it has a prime in the stated band and class with fully clean cofactor, and zero otherwise. By the [clean mean on the fixed unit progression](../Arithmetic-Records.tex#L652), the single-site count relative to $(X/108)\prod_{p\le Y,\ p\text{ inert}}(1-1/p)$ is asymptotic, at fixed $\delta<a$, to
$$
 c\, C_0(-1/3)\,\delta^{1/3}
 \int_a^b (1-u)^{-1/3}\frac{du}{u}
$$
where $c=1/2$ or $1/6$ is the class density and $C_0(x)=e^{-\gamma x}/\Gamma(1+x)$. Here $\delta<1-b$ may also be assumed. Indeed the cofactor height is comparable to $X/p_i$ and all relevant unit classes have the same leading coefficient. The [marked estimate](../Arithmetic-Records.tex#L715) with the fully clean cofactor indicator and the two remaining sieves therefore gives $\mathbb E M_i\asymp_{a,b}\delta^{1/3}$ in the successive limits.

To restore the one-prime intervals under this thinner conditioning, take $\epsilon=\sqrt\delta$ in the preceding argument. The total normalized log-mass in either omitted strip is $O(\epsilon)$ in the upper limit in $X$, by the unconditional one-prime bounds above with fixed sieve level $X^{1/4}$ for the upper strip. Dividing by $\mathbb E M_i$ gives $O_{a,b}(\delta^{1/6})$. All distribution estimates are used at fixed $\delta$ and the remaining sieve parameter $\epsilon/(2\delta)$ tends to infinity. Thus $\mathbb E_{M_i}A_j=1/2+o(1)$ and $\mathbb E_{M_i} A_jA_k\ge1/8-o(1)$, as before. It follows that $\mathbb E_{M_i} B_j B_k\ge1/8-o(1)$, proving the assertion.

## An allowed prime on every site above the cube root

**Theorem.** For every sufficiently small fixed $\delta>0$ and all sufficiently large $X$, at least $.001$ of $S_\delta$ has an allowed prime above $X^{5/14}$ at **each** site. This allows additional inert primes exceeding $X^\delta$. The three exponents sum to $15/14$, so merely prescribing one divisor per site would exceed the elementary joint level.

**Proof.** Use $b=3/10$ and $r=5/14$. Let $D_i$ be the part of $A_i$ through $X^b$ and set $R_i=1-D_i$. Let $G_i=R_i$ if site $i$ has an allowed prime above $X^r$, and $G_i=0$ otherwise. The CRT moment argument of (1) applies to the entire product of the three $D_i$ since $3b<1$. Thus
$$
 \mathbb E R_0R_1R_2=(1-b)^3+o(1).
$$

Write $u(p)=\log p/L$. The following three sums, with primes dividing $n_i$, decompose $G_i$ up to $O(1/L)$ in the normalization and a negligible error from repeated large primes.

* Count $u(p)$ for each allowed $p>X^r$.
* Count $u(p)$ for each inert $p>X^r$ with a further allowed $q>X^r$.
* Count $u(p)$ for each $X^b<p\le X^r$ with a further allowed $q>X^r$.

In the last two sums there is at most one possible $q$ since $b+2r>1$. Hence all three are marked prime sums with a bounded cofactor weight. Keep only terms with $p\le X^{1-\eta}$ in the first sum and $pq\le X^{1-\eta}$ in the other two. The cutoff on $pq$ may be imposed by taking a fixed finite union of closed exponent rectangles inside $u(p)+u(q)<1-\eta$ with disjoint interiors, counting shared edges once. The resulting lower weight is denoted $G_i'$, with the exact $\log n_i$ denominator.

The argument for (2) gives, for this retained weight of positive mean,
$$
 \mathbb E_{G_i'} D_j=b+o(1),\qquad
 \mathbb E_{G_i'} D_jD_k\ge b^2-\tfrac12(2b-1/2)^2-o(1).
$$
Indeed in the last two sums the condition on $q$ is a condition on the cofactor of $p$, which still avoids inert primes through $Y$. The marked multiplicity is bounded by $1/b+O(1)$, enough for the unit-restriction error at $R$. The cross moment keeps the region $0<u,v<b$, $u+v<1/2$. Consequently
$$
 \mathbb E G_i R_jR_k\ge (.485-o(1))\mathbb E G_i'.
$$

To compute $\mathbb E G_i'$ use the one-site argument in (2), this time sieving the cofactor after both $p,q$ have been fixed in the last two sums. Its summed progression errors are $O(X^{1-\eta/2+o_X(1)})$, since the distinct pairs have product at most $X^{1-\eta}$. Fill the triangle by rectangles and let $\eta\downarrow0$ after the successive limits. The limiting retained mass is
$$
 h=\frac23(1-r)+\frac29\int_r^{1-r}\log\frac{1-u}{r}\,du
        +\frac23\int_b^r\log\frac{1-u}{r}\,du >.473.
$$
The last two terms use the prime measure $du\,dv/v$ after weighting $p$ by $u$. For the numerical inequality the antiderivative in $1-u$ is $z(\log(z/r)-1)$. Bound the two logarithms with arguments $(1-r)/r$ and $(1-b)/r$ by $2\sum_{j=0}^4 w^{2j+1}/(2j+1)$ and that sum plus $2w^{11}/(11(1-w^2))$, where $w=(x-1)/(x+1)$ for argument $x$.

It follows in the successive lower limits that
$$
 \sum_i \mathbb E G_i R_jR_k-2\mathbb E R_0R_1R_2
 \ \ge\ 3(.485)(.473)-2(.7)^3>.002.
$$
The pointwise score can be positive only when all three tests hold, and is then at most one. This proves the assertion. ∎
