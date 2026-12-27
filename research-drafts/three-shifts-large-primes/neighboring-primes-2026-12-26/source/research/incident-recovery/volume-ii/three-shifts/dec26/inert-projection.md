# A missing clean triple must change the inert partitions at fixed total mass

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The three shifts](HANDOFF.md) · [A one-site beta law](relaxed-marginals.md) · [One free prime](Split-Prefix.tex#L216) · [Rational certificate](check_inert_projection.py)

A test of the *internal partition* of the inert part suffices, even if the joint law of its three total sizes is left completely free. On the sparse population below, truncated Möbius sums have computable mixed means. Replace each sum by its one-site conditional mean given the logarithm of the entire inert part. If the strict lower bound fails, this operation changes at least one of the mixed means by more than $.0003$ in the indicated normalization.

The key positivity step is finite. A nonnegative measure on five possible labels at each site is enough. No independence is required for those labels. We give a rational inequality and an arithmetic proof of the means before replacement.

## The observables

Use $X<t\le2X$, $t\equiv3\bmod108$, $n_i=(t-i)/(3-i)$, $D=X/108$, $L=\log X$, and let $I$ be the inert primes outside six in $\mathbb Q(\sqrt[3]2)$. Write $\rho_y(n)$ for avoidance of $I$ through $y$, $\rho$ for complete avoidance, and $V_j(y)=\prod_{p\in I,\ p\le y}(1-j/p)$. Put $\alpha=1/3$ and
$$
 Y=X^\delta,\qquad r_\delta=\frac{e^{\gamma\alpha}}{\Gamma(1-\alpha)}\delta^\alpha,\qquad
 \langle F\rangle=\frac{\sum_t F(t)\prod_i\rho_Y(n_i)}{D V_3(Y)}.
$$
Here $\gamma$ is Euler's constant. Throughout, $o_*(1)$ means that the upper limit of the absolute error as $X\to\infty$ tends to zero as $\delta\downarrow0$. In particular $\delta$ can always be fixed before taking the height large.

Use the four indices
$$
 (b_0,b_1,b_2,b_3)=(0,.550,.693,.793),\qquad a_j=b_j^3 .
$$
At an individual integer $n$ put
$$
 s(n)=\frac1L\sum_{p\in I} v_p(n)\log p,\qquad C(n)=\rho(n)/r_\delta .
$$
The signed polynomials are $P_0=1$ and, for $1\le j\le3$,
$$
 P_j(n)=\frac{1}{m_\delta(a_j)}
       \sum_{\substack{d\mid n,\ d\le X^{a_j}\\ p\mid d\ \Rightarrow\ p\in I,\ p>Y}}\mu(d).
                                                                    \tag{1}
$$
The positive constant $m_\delta(a)$ is the limit of the same sum with $\mathbf1_{d\mid n}$ replaced by $1/d$. We evaluate it [below](#the-one-site-conditional-expectation).

For $s>0$ put $w_j(s)=(1-a_j/s)_+^\alpha$ including $w_0(s)=1$, and $w_4(s)=0$. Define five nonnegative functions
$$
 A_0(n)=C(n),\qquad A_h(n)=
   \mathbf1_{s(n)>0}\big(w_{h-1}(s(n))-w_h(s(n))\big)
                       \quad (1\le h\le4).
$$
Use the value zero for the latter four at $s=0$. The projected quantities are
$$
 U_j=b_j A_0+\sum_{h=j+1}^4 A_h
      = b_j C+\mathbf1_{s>0} w_j(s)\qquad(0\le j\le3).               \tag{2}
$$
Thus $U_0$ is the indicator of a nonclean site. The convention of assigning zero at a clean site in this one column will cost $o_*(1)$.

For four functions $F=(F_0,F_1,F_2,F_3)$ use these averaged tests, writing $\operatorname{Sym}$ for the arithmetic mean over the six permutations $(i,l,m)$ of the sites,
$$
 \begin{aligned}
 T_j(F)&=\langle F_j(n_0)F_j(n_1)F_j(n_2)\rangle \qquad(j=0,2),\\
 H_{jkh}(F)&=\operatorname{Sym}\left\langle A_h(n_i)
       \left(F_j(n_l)F_k(n_m)-\mathbf1_{h>0}F_0(n_l)F_0(n_m)\right)
                                                   \right\rangle ,
 \end{aligned}                                                     \tag{3}
$$
where $(j,k)$ and $h$ need only range over nonzero entries of the table below.

**Theorem.** Every test in (3) satisfies
$$
                  T_j(P)=1+o_*(1),\qquad
                  H_{jkh}(P)=\mathbf1_{h=0}+o_*(1).                 \tag{4}
$$
Let $\mathcal E$ be the maximum absolute change in a test in (3) on replacing $P$ by $U$. Then
$$
           \left\langle C(n_0)C(n_1)C(n_2)\right\rangle
                   \ge .05 -146.699642\,\mathcal E-o_*(1).          \tag{5}
$$
The scale $D V_3(Y)r_\delta^3$ is asymptotic to a fixed positive constant times $X/L$ by fixed-field Mertens. In particular an upper limit at most $.0003$ for $\mathcal E$ at any sufficiently small fixed $\delta$ implies the unrestricted strict lower bound. Conversely, along any sequence of heights with strict count $o(X/L)$, for every sufficiently small fixed $\delta$ the lower limit of $\mathcal E$ exceeds $.0003$. In fact it is at least $.00033$.

This is an estimate about the measured change in mixed means. The conditional expectation used in the replacement is from **one integer**. The proof does not assert that conditioning the three integers jointly gives those expectations.

## The positive inequality

For any nonnegative $A_0,\ldots,A_4$ at each of the three sites, form the four linear combinations $U$ in (2). Then
$$
 10^6\langle A_0(n_0)A_0(n_1)A_0(n_2)\rangle
 \ \ge\ 6524903\,T_2(U)-9793700\,T_0(U)
                 +\sum_{j,k,h} c_{jkh} H_{jkh}(U).                  \tag{6}
$$
The table gives $c_{jkh}$ in columns indexed by $h$.

| $(j,k)$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| $(0,0)$ | 3392848 | 0 | 0 | 0 | 0 |
| $(0,1)$ | 2895250 | 0 | 0 | 0 | 2232867 |
| $(0,2)$ | 0 | −4896750 | −2205862 | 0 | −1978090 |
| $(0,3)$ | 344778 | 0 | −1723314 | −254776 | −509553 |
| $(1,1)$ | 4656483 | 0 | −9793500 | 12457383 | 12457383 |
| $(1,2)$ | −7970562 | −4896750 | 3929176 | −26892857 | −26892857 |

To verify this, expand the two sides before summing over parameters. They are linear separately in the five-dimensional vector at each site. For three coordinate vectors whose indices are $x,y,z$, substitute $U_j(x)=b_j$ if $x=0$, and $U_j(x)=\mathbf1_{x>j}$ otherwise. The left side divided by $10^6$ is $\mathbf1_{x=y=z=0}$. Subtract the right side with each table term averaged over all six orders, including repetitions. The minimum difference over $0\le x\le y\le z\le4$ is $1199/6000000$. The [35 exact substitutions](check_inert_projection.py) use rational arithmetic. This proves (6) pointwise and hence for every positive averaging measure.

Inserting the values $1,\mathbf1_{h=0}$ of (4) in the right side gives exactly $50000$. The sum of absolute coefficients is $146699642$. Thus (4) implies (5). The use of both the level-one calculation at $(2,2,2)$ and the two-neighbor calculation in (3) permits the positive coefficient in (5).

## The one-site conditional expectation

We specify why (2) is the projected version of (1). In this section we take the one-site limit at fixed $\delta$, with the sieve only on that site. Use convolution on $[0,\infty)$, the point mass $\delta_0$ at zero, and
$$
 \beta_\delta(dt)=\alpha\mathbf1_{t>\delta}\,dt/t,\qquad
 J_\delta=\sum_{q\ge0}\frac{\beta_\delta^{*q}}{q!},\qquad
 M_\delta=\sum_{q\ge0}\frac{(-1)^q\beta_\delta^{*q}}{q!},
 \qquad m_\delta(a)=M_\delta([0,a]).
$$
The zeroth terms equal $\delta_0$. These sums are locally finite, and $J_\delta*M_\delta=\delta_0$. The prime theorem in the fixed field and the negligible reciprocal sums of repeated primes give precisely the reciprocal interpretation of $m_\delta$ in (1).

The limiting one-site measure of $s$ with weight $\rho_Y$ and normalization $D V_1(Y)$ is
$$
            r_\delta\,\mathbf1_{s<1}(1-s)^{-\alpha} J_\delta(ds).   \tag{7}
$$
Its total mass is $1+O(\exp(-c/\delta))$ by the fundamental lemma. Dividing by that mass gives the probability law conditional on one-site survival. The constant cancels in the conditional laws at fixed $s$ used below.

Indeed a tuple of distinct inert primes above $Y$ with product $d$ leaves a completely clean cofactor. Away from $s=1$, the [one-site clean estimate (3a)](../../Arithmetic-Records.tex#L649) in its required fixed unit class gives $(1+o(1))(D/d) V_1(X/d)e^{\gamma\alpha}/\Gamma(1-\alpha)$ rows, uniformly for $X/d\ge X^\epsilon$ at any fixed $\epsilon>0$. The ratio $V_1(X/d)/V_1(Y)$ is asymptotic to $(\delta/(1-s))^\alpha$. Each unordered tuple has the $1/q!$ normalization by distinctness. Prime squares above $Y$ contribute $o(D V_1(Y))$ by counting multiples. For the omitted boundary write $n_i=e d$, $e\le 2X^\epsilon$ clean, and count $Y$-rough $d$ by the upper sieve at cost $O_\delta(X/(eL))$. The reciprocal sum over such $e$ is $O((\epsilon L)^{1-\alpha})$ for large $X$ by the Euler product on allowed primes. This gives relative error $O_\delta(\epsilon^{1-\alpha})$, as needed. These calculations also give the full conditional tuple law, by retaining any continuous test of the individual logarithms.

With $s$ fixed, summing over the subtuples in (1) replaces the factor $J_\delta(ds)$ of (7) by
$$
 \frac{1}{m_\delta(a)}\left(M_\delta|_{[0,a]}*J_\delta\right)(ds).   \tag{8}
$$
Indeed the chosen subtuple contributes the signed exponential and all remaining entries the positive one. Thus the density of (8) relative to $J_\delta$ is the one-site conditional mean in question. This is a statement about the disintegration of the limiting law of the logarithms. At a finite height, knowing the exact real value $\log d/L$ would specify the integer $d$.

### Evaluation of the density

Let $G_\delta(t)=J_\delta([0,t])$. Write $j_\delta(t)$ and $m_\delta'(t)$ for the densities of $J_\delta$ and $M_\delta$ off zero. Multiplying the convolution sums by $t$ gives, for $t>\delta$,
$$
      t j_\delta(t)=\alpha G_\delta(t-\delta),\qquad
      t m_\delta'(t)=-\alpha m_\delta(t-\delta).
$$
Both cumulative functions are one on $[0,\delta]$. In particular $m_\delta$ stays positive. At a first zero the identity
$$
 t m_\delta(t)=\int_0^t m_\delta(u)\,du
                       -\alpha\int_0^{t-\delta}m_\delta(u)\,du
$$
would have a strictly positive right side.

Uniformly as $t/\delta\to\infty$ we have
$$
 \begin{aligned}
 m_\delta(t)&\sim \frac{e^{\gamma\alpha}}{\Gamma(1-\alpha)}
                                (\delta/t)^\alpha,\\
 j_\delta(t)&\sim \frac{e^{-\gamma\alpha}}{\Gamma(\alpha)}
                                \delta^{-\alpha}t^{\alpha-1}.
 \end{aligned}                                                     \tag{9}
$$
For a direct verification, scale to $\delta=1$. The last integral identity and monotonicity give $m_1(t-1)/m_1(t)=O(1)$ for $t\ge2$, then the differential identity improves this to $1+O(1/t)$ by integration on a unit interval. Likewise $G_1(t-1)/G_1(t)=1+O(1/t)$ using $G_1'/G_1\le\alpha/t$. Thus $t^\alpha m_1(t)$ and $t^{-\alpha}G_1(t)$ tend to strictly positive finite constants by integrating logarithmic derivatives. Their Laplace transforms before rescaling are
$$
 \int_0^\infty e^{-\lambda t}\{m_1(t),G_1(t)\}\,dt
   =\lambda^{-1}\exp\left(\{\!-\alpha,\alpha\!\}
                          \int_\lambda^\infty e^{-u}\,du/u\right)
$$
with the two signs in the displayed order. Use $\int_\lambda^\infty e^{-u}\,du/u=-\log\lambda-\gamma+o(1)$ and integrate the power laws to identify both constants. The density identity then gives (9).

For a fixed $a>0$ the relative density in (8) at zero is $1/m_\delta(a)\sim a^\alpha/r_\delta$. It is zero for $0<s\le a$ on the support, by the convolution inverse. For $s>a$ it equals
$$
 \frac{-m_\delta'(s)+\displaystyle\int_a^s
                    (-m_\delta'(u))j_\delta(s-u)\,du}
               {m_\delta(a)j_\delta(s)}
     = (1-a/s)^\alpha+o_{\delta\downarrow0}(1),                     \tag{10}
$$
uniformly for $a<s\le 2$. To see uniformity, the isolated term is $O_a(\delta^\alpha)$ by (9). The integral over $0<s-u<\epsilon$ after normalization is $O_a(\epsilon^\alpha+\delta^\alpha)$ by the bound on $G_\delta$. Elsewhere substitute (9) and the density identities uniformly. The limiting expression is
$$
       \alpha a^\alpha s^{1-\alpha}
         \int_a^s u^{-1-\alpha}(s-u)^{\alpha-1}\,du
                     =(1-a/s)^\alpha
$$
by differentiating $((s-u)/u)^\alpha$. This proves (10).

Consequently using the density (8) on the actual size $s(n)$ in place of each $U_j$, $1\le j\le3$, changes every projected mean in (3) by $o_*(1)$. Also $U_0$ may be replaced there by one. Indeed the former errors are $o_{\delta\downarrow0}(1)(1+C)$ apart from choices at density discontinuities, where we use the indicated formulas, and the latter error is $r_\delta C$. Products of $1+C$ at distinct sites have bounded bracket mean, uniformly as $\delta\downarrow0$. For this bound expand and sieve the sites with $C$ through $X^{.01}$ and the others through $Y$, taking $\delta<.01$. The dimension-one upper sieve at level $X^{1/3}$ costs at most a constant times $DV_3(Y)(V_1(X^{.01})/V_1(Y))^d$ for $d$ selected sites, since the local corrections beyond $Y$ have convergent product. The ratio is $O(\delta^\alpha)$ and cancels each $r_\delta^{-1}$. Thus the gap in (5) persists for the conditional expectations themselves.

## The arithmetic signed means

The tests have
$$
         3a_2<.999,\qquad a_j+a_k<.4995
                              \quad\text{on every row of (6)}.       \tag{11}
$$
All nontrivial divisor indices in (1) are composed entirely of primes above $Y$. Their absolute reciprocal sums before normalization are at most $O(\delta^{-\alpha})$ by fixed-field Mertens as $X\to\infty$. Each normalization costs $O(\delta^{-\alpha})$ by (9). Cross-site shared primes in reciprocal sums have negligible mass at fixed $\delta$, using $\sum_{p>Y}p^{-2}=o(1)$. Such collisions are impossible on the integers. We use the fundamental lemma at level $X^\theta$, $\theta=.0001$, with relative errors $O(e^{-c/\delta})$ for an absolute $c>0$, reducing $\delta$ as needed. These errors absorb all fixed inverse powers of $\delta$ below.

For $T_2(P)$ expand (1) independently. Given pairwise coprime divisors $d_i$ the progression has density $1/\prod d_i$ inside the original progression, with all three roots still available at every inert prime through $Y$. The dimension-one sieve gives the factor $V_3(Y)$ and the just stated relative error. Rounding over the three divisor indices and the sieve level costs $O_\delta(X^{3a_2+\theta+o(1)})$ before normalization, which suffices by (11). Summing the signed main terms gives one by the reciprocal definition of $m_\delta$. With no divisors the same argument gives $T_0(P)$.

### A full observable against two short divisors

For any permutation $(i,l,m)$ and any entry of the table we show
$$
 \left\langle A_h(n_i)P_j(n_l)P_k(n_m)\right\rangle
      =\frac{1}{D V_1(Y)}\sum_t A_h(n_i)\rho_Y(n_i)+o_*(1).        \tag{12}
$$
On the right the sum is over the original progression. In particular for $h=0$ the right side tends to one at fixed $\delta$ by the one-site theorem. For $h>0$ we subtract (12) with $j=k=0$ to obtain (4).

First work at fixed $\delta$. Insert a mark $q\equiv2\bmod3$ prime in $(X^\eta,X^{.1}]$ dividing $n_i$, with the sum over marks divided by their number $R(n_i)$. Excluding the integers with $R(n_i)=0$ costs $O_\delta(\sqrt\eta)$ in upper limit in (12). Indeed all the polynomials and $A_h$ are bounded in terms of $\delta$ alone, since at most $2/\delta$ prime factors exceed $Y$. In addition to the inert masks, exclude the transposition root at $i$ through the specified interval by the upper sieve. This costs the factor $\prod_{X^\eta<q\le X^{.1},\ q\equiv2\ (3)}(1-1/q)\ll\sqrt\eta$ over primes $q$, with an absolute sieve constant at level $X^{1/2}$. The same estimate applies to the single-site expression. Marked squares give $o_X(1)$ at fixed $\eta,\delta$ even against log powers by counting multiples.

Write $n_i=q d$. In the reciprocal mark weight use $1/(1+R(d))$, exact except at the discarded squares. The weight $A_h(n_i)\rho_Y(n_i)$ equals $A_h(d)\rho_Y(d)$ with the original height retained, as $q$ is not inert. The resulting sequence has one free prime and a bounded cofactor weight at fixed $\delta$. Both variables have fixed positive power lengths at fixed $\eta$. Split into the finitely many unit classes needed for $q d\equiv1\bmod 108/(3-i)$ and dyadic ranges with a product interval. By [the marked distribution estimate](Split-Prefix.tex#L216) its unit-class errors, summed with any fixed divisor-power weight over moduli prime to six through $X^{.4999}$, are $O_{A,\eta,\delta}(XL^{-A})$ for every fixed $A$.

Expand $P_j P_k$, with $d_l,d_m$ denoting their divisor indices. Sieve the two neighboring sites through $Y$ with upper and lower weights at level $X^\theta$. For each fixed pair of divisors the sequence on the marked site before inserting the signs is nonnegative. Every assignment of those divisors and a sieve index $e$ to the neighbors specifies a single unit class of $n_i$ modulo $d_l d_m e$ since the differences of the three shifts are units there. This modulus is below $X^{.4999}$ by (11). Multiplicities and coefficients at one modulus cost at most a fixed divisor power times a constant depending on $\delta$. Thus the sum of absolute distribution errors has arbitrary logarithmic saving. For signed coefficients use the upper and lower bounds separately before summing their errors absolutely.

In the principal sums $n_i$ is already a unit at the primes of $e$. The unit requirement at $d_l d_m$ can be removed with negligible total cost. In fact the mass divisible by any given prime $p\mid d_l d_m$ is $O_\delta(X/p)$ even on dropping its masks, since the marked weight after summation is bounded. Summing with $1/\varphi(d_l d_m)$ saves a factor $\sum_{p>Y}p^{-2}$ up to log powers. The sieve indices have only a log-power reciprocal cost. Replacing the reciprocal totients at $d_l,d_m$ by reciprocal integers and restoring omitted cross-site coincidences cost equally little.

The two neighbor roots at a smaller inert prime $p$ have density $2/(p-1)$ on units and hence survival product $V_3(Y)/V_1(Y)$. After the fundamental lemma the signed reciprocal sums give one at fixed $\delta$ in the limit, just as for $T_2$. The absolute reciprocal sums including normalizations cost only fixed powers of $1/\delta$, and the marked single-site mass divided by $D V_1(Y)$ is bounded by a fixed power of $1/\delta$, independently of $\eta$. Thus the sieve errors are $o_*(1)$. Sending $\eta\downarrow0$ at fixed $\delta$ before the final limit in $\delta$ proves (12), completing (4). ∎

## A sufficient conditional hypothesis

For precision, fix small $\delta$ and take any weak limit of the three lists of normalized inert prime logarithms on the bracket measure as $X\to\infty$. Use descending order with multiplicities, padded by zeros to length $\lceil 2/\delta\rceil$. The lists lie in a compact cube and the measures have bounded mass. Call the sums of their entries $s_i$. Clean sites are isolated from the other sites in the space of lists by the gap $\delta$.

The statistic $P_j$ on a list is the alternating sum over sublists of total mass at most $a_j$, divided by $m_\delta(a_j)$. Repeated large prime factors on the integers are negligible even relative to the bracket by the square bound. Boundary sublists of total exactly $a_j$ have zero mass in every limit. Indeed, for any such band of width $\epsilon<.01$ the divisors are at most $X^{.51}$. Impose each divisor on its site, then use the upper sieve with all three masks, at cost $O(1/d)$ in bracket mass for divisor $d$. The reciprocal sum over the band has upper limit $O_\delta(\epsilon)$ by the fixed-field prime theorem and the bounded number of factors. Thus (3) passes to these limits. The endpoint $s_i=1$ also has no mass. For $s_i>1-\epsilon$ sum over the clean cofactor $e\le2X^\epsilon$ as in (7), now sieving the rough part $d$ through $Y$ at all primes and the two neighbor forms at inert primes through $Y$. The nonzero roots at the latter primes are distinct because $e$ is clean. The previous bound gains a factor $O(V_1(Y)^2)$ by this same upper sieve, sufficient for the bracket.

One sufficient hypothesis is that in every such limit for all sufficiently small $\delta$, conditional on $(s_0,s_1,s_2)$, the three lists are independent draws from their respective one-site conditional laws in (7). The latter are obtained by disintegrating each convolution power of $\beta_\delta$ at its sum, with an empty list at zero. The calculation (8) then applies to each tested column separately, so $\mathcal E=o_*(1)$ by (10) and the product bound after it. No product law for $(s_0,s_1,s_2)$ is needed. This hypothesis may be weakened to a bound on just the signed products in (3), integrated against the indicated weights, with the tolerance in (5). The hypothesis is open.

This conditioning takes place after passage to normalized logarithms. A law of the full prime names given the two other factorizations would meet the [reconstruction obstruction](opposite-tails.md#reconstruction-with-high-probability). The [balanced mark estimate](band-differencing.md) concerns a different support of prescribed prime divisors. The signed arithmetic estimates here stay strictly within the levels in (11).

### One signed test entirely off the target

27 December. Let $\mathscr L(F)$ be the **integrand** on the right of (6) divided by $10^6$, replacing $U$ throughout by $F$ and taking the permutation means pointwise. Set $\mathcal B=\{\text{at least one inert factor occurs on the three sites}\}$. Then
$$
     \langle C(n_0)C(n_1)C(n_2)\rangle\ \ge\
        .05-\left\langle\mathbf1_{\mathcal B}\,
                  \big(\mathscr L(P)-\mathscr L(U)\big)\right\rangle
           -o_*(1).                                                  \tag{13}
$$
Indeed the signed mean of $\mathscr L(P)$ is $.05+o_*(1)$ by (4), and (6) bounds $\mathscr L(U)$ pointwise. On the complementary rows every $P_j-U_j$ is $o_{\delta\downarrow0}(r_\delta^{-1})$ by (9), also for $j=0$ since the difference there is one. There $\mathscr L(P)-\mathscr L(U)=o_{\delta\downarrow0}(r_\delta^{-3})$ by multilinearity. Their bracket mass is $O(r_\delta^3)$ by the product upper sieve after (10). This proves (13). A one-sided upper limit strictly below $.05$ for the single signed test on $\mathcal B$ as $\delta\downarrow0$ therefore suffices. Failure forces a positive excess of at least $.05-o_{\delta\downarrow0}(1)$ there in lower limit along the failing sequence.

There is a reason to retain the subtraction in (13). By (4), estimating just the signed polynomial on the dirty rows amounts to estimating the missing clean rows by subtraction, since the polynomial is constant there. With the subtraction we compare two responses on the same lists, and (6) gives a nonpositive projected score on every dirty row. The signed change can have either sign. The [weighted-label construction](../Weighted-labels.md#the-question-and-the-scope-of-the-model) warns against attempting to force positivity solely by low-weight marginal identities.

## What remains

The certificate permits arbitrary dependence of the three total sizes, including their atoms and all their joint singular parts. The missing estimate concerns changing the **signed subtuple sums** to their one-site conditional expectations in (3). Even with two inert prime factors, if both logarithms are below $a$ but their sum is above $a$, the unnormalized truncated sum is $-1$. Its conditional mean in (8) is nonnegative. No pointwise inequality from (1) to (2) has been used.
