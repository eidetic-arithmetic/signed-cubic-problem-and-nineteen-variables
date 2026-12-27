# Arbitrarily many free integer factors at all three sites

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Short and long divisor tests](short-long.md) · [Smooth approximation at the clean atom](smooth-atom.md) · [The marked-prime question](band-survival.md) · [Exact checks](check_free_factors.py)

For a prescribed number of factors at each site, one can replace the strict indicator by a finite linear combination of sums with **all those factors running over ordinary integers**. Each is between fixed positive powers of the height. Their ranges can be separated by arbitrarily large ratios of exponents, even across the three sites. The residual coefficient is explicit and multiplicative. The combined approximation has arbitrarily small **absolute** error at the scale of the clean count.

The construction introduces primality only in the proof of the approximation. The final sums use smooth real weights and characters modulo three on the free variables. One reason the argument works is the gain of $1/3$ in the prime average in (10) below. It is the same for one removed factor and for a hundred removed factors.

## The sums

Use $X<t\le 2X$, $t\equiv3\bmod108$, $n_i=(t-i)/(3-i)$, $L=\log X$ and $u(n)=\log n/L$. Write $\rho$ for the indicator of avoiding all inert primes outside six of $\mathbb Q(\sqrt[3]2)$. Use $I,S,T$ for inert, completely split and transposition primes respectively outside six. They have densities $1/3,1/6,1/2$ in the fixed-field Mertens estimate. On primes above three the character $\chi=\chi_{-3}$ is $1$ on $I,S$ and $-1$ on $T$. All $n_i$ are units at two and three.

For one site choose $k\ge1$ and ranges $(\delta_j,b_j)$, $1\le j\le k$. Choose smooth functions $V_j$ on positive arguments, zero through $\delta_j$ and from $b_j$ onwards, with values in $[0,1]$. Take $\lambda_j=1$ (the constant function, including at three) or $\chi$, and real frequencies $\tau_j$. For $\theta_j(n)=\lambda_j(n)e^{i\tau_j u(n)}$ use the multiplicative coefficient
$$
 \sum_{a\ge0} K(p^a)Z^a
        =\frac{\prod_{j=1}^k(1-\theta_j(p) Z)}
                    {1-\rho(p)Z}.                                  \tag{1}
$$
In particular $|K(p^a)|\le 2^k$. Define
$$
 F_{\boldsymbol\lambda,\boldsymbol\tau}(n)
   =\sum_{h g_1\cdots g_k=n} K(h)
       \prod_{j=1}^k \theta_j(g_j) u(g_j)V_j(u(g_j)).                 \tag{2}
$$
In the sum over $t$, each $g_j$ is an unrestricted integer in $(X^{\delta_j},X^{b_j})$ subject to the displayed product equations. In particular the residual $h$ is at most $2X^{1-\sum_j\delta_j}$.

**Theorem 1.** Fix any numbers $k_i\ge1$ of factors at the three sites, any $\varepsilon>0$, any upper bound $b_*>0$ and any order of the $\sum_i k_i$ slots. One can choose fixed ranges in that order, from largest down, with $b_j<b_*$ and even
$$
                  b_{\rm next}<\Phi(\delta_{\rm preceding})
$$
for any prescribed function $0<\Phi(d)\le d$. There are finite linear combinations $P_i$ of (2) using the chosen ranges such that
$$
       \limsup_{X\to\infty}\frac{L}{X}\sum_t
       \left|\prod_i P_i(n_i)-\prod_i \rho(n_i)\right|
                            <\varepsilon .                         \tag{3}
$$
All frequencies, weight functions and scalar coefficients are independent of $X$. The combinations may be real-valued by pairing opposite frequencies. The estimate permits any subsequent joint weight of modulus at most one on the rows.

For example the question of a lower bound $\gg X/L$ can be tested with a sequence of these approximations of error tending to zero. For fixed $k_i$ one can force each free factor to be shorter than any prescribed power of the preceding factor. There is no need for a prior sieve on any of the sites.

## The upper bound for absolute errors

We use the following standard consequence of the [Nair–Tenenbaum theorem, stated as Theorem 1 by Henriot](https://arxiv.org/pdf/1102.1643#page=2), as in the [moment argument](../../Three-Consecutive-Cubic-Norms.tex#L285-L313). For nonnegative multiplicative $f_i$ with $f_i(p^a)\le C(1+a)^C$ uniformly for $a\ge1$, one has
$$
 \sum_t \prod_i f_i(n_i)
       \ll_C X\exp\left(\sum_{p\le 2X,\ p>3}
                             \frac{\sum_i(f_i(p)-1)}{p}\right).
                                                                    \tag{4}
$$
Indeed use the three fixed primitive linear forms $1+108v/(3-i)$ at $t=3+108v$. Their product has no fixed prime divisor, and the roots are simple and distinct outside six. The product of the three functions satisfies the required exponential in total prime multiplicity and every fixed small power bound by the divisor estimate. Cover the interval by a bounded number of dyadic intervals, extend the nonnegative sums to Euler products and absorb higher prime powers since their local tails are $O_C(p^{-2})$. In this use the discriminant is fixed. All the functions below may vary with $X$.

## Inserting positive marks in disjoint bands

For each slot choose $0<a_j<b_j/8$, a smooth function $0\le f_j\le1$ supported in $(a_j,b_j/2)$ equal to one on $[2a_j,b_j/4]$, and put
$$
 H_j=\frac12\int_0^\infty f_j(s)\frac{ds}{s},\qquad
 w_j(s)=\frac{f_j(s)}{s H_j},\qquad
 D_j(q)=\frac{1-\chi(q)}2\,\frac{\Lambda(q)}{L}w_j(u(q)).
                                                                    \tag{5}
$$
Extend $w_j$ by zero at zero. Use $H_j\ge1$, as large as needed. All $b_j<1/4$. We will choose $\delta_j<a_j/4$ and the next band below $\delta_j$, so all bands are disjoint. Use $*$ for Dirichlet convolution. At a site set $W=\rho*D_1*\cdots*D_k$.

Outside $O(X^{1-c})$ rows, for some $c>0$ depending on the fixed bands, none of the $n_i$ has a prime power of exponent at least two in any band. Indeed count multiples of such powers and sum $X/q$, using convergence of $\sum_{p}\sum_{l\ge2}p^{-3l/4}$. We can discard these rows throughout the proof with a power saving. All divisor sums in use cost $X^{o(1)}$ for fixed parameters by fixed divisor bounds. On the other rows the marks are primes in $T$ in disjoint bands. Consequently
$$
      W(n)=\rho(n)\prod_{j=1}^k C_j(n),\qquad
      C_j(n)=\sum_{\substack{p\mid n\\p\in T}}\frac{f_j(u(p))}{H_j}.
$$
Each $W$ is nonnegative and supported on the clean integers even without discarding rows.

For either sign the sum of $\prod_i\rho(n_i)$ times $\exp(\pm\sqrt{H_j}(C_j(n_l)-1))$, with the mark on its own site $l$, is $O(X/L)$ with an absolute limiting constant. Apply (4) and expand the exponential at a prime. The linear term cancels the outside constant up to $o_X(1)$ for fixed bands since
$$
              \sum_{p\in T} f_j(u(p))/p=H_j+o_X(1).
$$
The quadratic and higher terms cost $O(1)$ by $f_j^2\le f_j$. Thus in the measure $(L/X)\prod_i\rho(n_i)$ on the rows, $C_j-1$ has each fixed positive integer moment in absolute value $O_m(H_j^{-m/2})$ in upper limit. Hölder and expansion give
$$
      \limsup_{X\to\infty}\frac LX\sum_t
           \left|\prod_i W_i(n_i)-\prod_i\rho(n_i)\right|
                    \ll_{\mathbf k} \sum_j H_j^{-1/2}.              \tag{6}
$$
Here and below a sum over slots of the three sites includes the site index.

## Cutting away short integer factors

Take $\psi$ smooth compactly supported on $\mathbb R$, between zero and one, equal to one on $[0,1]$ and zero on $[2,\infty)$. Replace $D_j(q)$ by
$$
 D'_j(q)=\frac{1-\chi(q)}2\,w_j(u(q))
        \sum_{gz=q} \mu(z)u(g)\big(1-\psi(u(g)/\delta_j)\big).       \tag{7}
$$
With the last parenthesis replaced by one the expression is exactly $D_j(q)$ by $\mu*\log=\Lambda$. The parenthesis can be multiplied by a smooth cutoff equal to one up through $b_j/2$ and zero from $b_j$ onwards, giving the function $V_j$ of (2). Put $W'=\rho*D'_1*\cdots*D'_k$.

**Claim.** In a term of the expansion of $\prod_i W'_i-\prod_i W_i$ let $J_i$ record the slots using $D'_j-D_j$ at site $i$, and $J$ their nonempty union. Write $\delta_{i,*}=\min_{j\in J_i}\delta_j$ when $J_i$ is nonempty. The sum of absolute values of this term satisfies
$$
     \limsup_{X\to\infty}\frac L X\sum_t|\text{term at }t|
        \ll_{\mathbf k,\,(w_j)_{j\in J}}
                         \prod_{i:J_i\ne\varnothing}
                                      \delta_{i,*}^{1/3}.           \tag{8}
$$
In particular the constant is independent of all uncut marks, however short their bands.

### The local calculation at several different scales

On one site first remove the uncut marks. On the remaining integer $m$ we need to bound the convolution of $\rho$ with the differences in $J_i$. Use $u(g)\psi(u(g)/\delta_j)=\delta_j \varphi(u(g)/\delta_j)$ with $\varphi(x)=x\psi(x)$. In slot $j$ keep the scalar $\delta_j$, split $1-\chi(q)$ into its two terms and use ordinary Fourier inversion on $w_j$ and $\varphi$, with frequencies $\tau_j$ and $s_j$ respectively and phase $e^{ix}$. Before Fourier inversion we may restrict $g$ to primes at most $X^{2\delta_j}$, since $\varphi$ already vanishes for larger $g$. After inversion retain this prime restriction alone on $g$, and sum over all its powers.

The resulting sum at fixed frequencies is multiplicative in $m$. Its local series at $p$, writing $v=u(p)$, is
$$
 \frac1{1-\rho(p)Z}
 \prod_{j\in J_i}\big(1-\theta_j(p)Z\big)
 \prod_{\substack{j\in J_i\\v\le 2\delta_j}}
            \big(1-\theta_j(p)e^{is_j v/\delta_j}Z\big)^{-1}.
                                                                    \tag{9}
$$
This uses multiplicativity separately on $g$ and $z$ in (7). All coefficients of order $a\ge2$ are bounded in absolute value by $C_k(1+a)^{C_k}$ uniformly in the frequencies and cutoffs.

Put $r(p)=\#\{j\in J_i:v>2\delta_j\}$. At first order the factors still paired in (9) contribute at most $\min(2,|s_j|v/\delta_j)$ each. In the unpaired factors replacing $\theta_j$ by $\lambda_j$ costs at most $\min(2,|\tau_j|v)$. After these two errors the absolute first coefficient has the following upper bounds.
$$
 \begin{array}{c|ccc|c}
        & I&S&T&\text{density average}\\ \hline
 r=0    &0&1&1&2/3\\
 r\ge1  &r&r-1&r+1&r+1/3
 \end{array}                                                       \tag{10}
$$
Indeed the remaining coefficient is $\rho(p)-\sum_{\rm unpaired}\lambda_j(p)$. The exact value $r-1$ on the split primes is important.

Take a nonnegative multiplicative majorant $B_i$ with first values this table plus the indicated errors, and the polynomial bound at higher powers, enlarged so that the local values on $T$ are nondecreasing from order zero. This is possible since their first bound is always at least one. Use this also at an unmarked site with no errors and the first line of the table. Removing any of the uncut prime marks in $T$ can only decrease $B_i$. Thus returning those marks costs at most the factor $\prod_{j\notin J_i} C_j(n_i)$ on this site, outside the discarded prime-power rows.

The harmonic cost of all the frequency errors is
$O_k(1+\sum_{j\in J_i}\log(2+|s_j|+|\tau_j|))$. For instance split the primes through $X^{2\delta_j}$ at $X^{\delta_j/(1+|s_j|)}$ and use $\sum_{p\le z}\log p/p\ll\log(2z)$ below and Mertens above. If the splitting point is below two use the whole upper interval. The same argument applies to the $\tau_j$ errors up to $2X$.

For nonempty $J_i$, subtract the first line of (10) from the second. The increase in the density average is $r-1/3$ where $r>0$. Since the active sets are nested, fixed-field Mertens on the intervals between cutoffs gives
$$
 \begin{split}
   \sum_{p\le 2X,\ p>3}\frac{B_i(p)-1}{p}
    &\le -\tfrac13\log L+\sum_{j\in J_i}\log(1/\delta_j)
                   -\tfrac13\log(1/\delta_{i,*})\\
    &\quad+O_k\left(1+\sum_{j\in J_i}
                         \log(2+|s_j|+|\tau_j|)\right).             \tag{11}
 \end{split}
$$
For empty $J_i$ only $-\tfrac13\log L+O(1)$ is needed. Bounding $\prod_{j\notin J_i}C_j$ by the exponential of their sum adds $O_k(1)$ to this prime estimate in upper limit. Indeed the extra factor in $B_i(p)$ is at most $\exp(\sum_{j\notin J_i} f_j(v)/H_j)$ on $T$ and one elsewhere, and $\sum_{p\in T} f_j(v)/p=H_j+o_X(1)$. This absorbs uncut marks uniformly, including those chosen later.

Apply (4) on all three sites. The factors $\prod_{j\in J}\delta_j$ from the logarithms cancel the positive cutoff terms in (11). The negative term leaves precisely the savings in (8). Polynomial growth in the frequencies is integrable against the rapidly decaying Fourier transforms. The prime estimates are uniform for all sufficiently large $X$ with fixed bands, so this integration also proves the asserted upper limit. This proves the claim.

### Choosing the bands in order

First make the right side of (6) less than $\varepsilon/3$ by requiring a sufficiently large common lower bound on all $H_j$. At each step take $b_j$ small enough for the required separation, then $a_j$ small enough for this lower bound. Fix the mark and then choose $\delta_j<a_j/4$. For all terms of (8) whose **last** difference is this slot, all the implicit constants are now fixed, independently of future choices. At least one factor in (8) is at most $\delta_j^{1/3}$, and the others are at most one. Thus one can make the sum of all the errors in (8) less than $\varepsilon/3$ by dividing this allowance among the finitely many nonempty sets. This proves (3) for $W'_i$ with room to spare.

## Finite separation of the coefficients

Fourier inversion of the marks $w_j(u(q))$ alone in (7) gives, at each site,
$$
 W'(n)=2^{-k}\sum_{\lambda_j\in\{1,\chi\}}
          (-1)^{\#\{j:\lambda_j=\chi\}}
             \int_{\mathbb R^k}\prod_j \widehat w_j(\tau_j)
                 F_{\boldsymbol\lambda,\boldsymbol\tau}(n)
                                         \,d\boldsymbol\tau .     \tag{12}
$$
Here $w(x)=\int\widehat w(t)e^{itx}dt$. Indeed grouping all the $z$ variables with the remaining clean factor gives exactly (1).

There is a useful bound even before taking the signed sum. With one arbitrary choice of characters and real frequencies on each site,
$$
             \sum_t\prod_i |F_i(n_i)|\ll_{\mathbf k,\mathbf V} X/L.
                                                                    \tag{13}
$$
The same bound holds with any one of the functions replaced by one of its first frequency derivatives. To see this, allow the frequencies $\tau_j$ to have imaginary parts of absolute value at most one. Fourier invert $u V_j(u)$ with auxiliary frequency $s_j$, keeping every prime in the unrestricted integer variable. This yields (9) with all factors paired and phase $e^{is_j v}$ in place of $e^{is_j v/\delta_j}$. Multiply the coefficient at $p^a$ by $e^{-av}$ to absorb the imaginary parts. This scales the value at $n$ by $e^{-u(n)}$, bounded below on the given range. The absolute first coefficient after scaling is at most
$$
                     \rho(p)+\sum_j\min(2,|s_j|v),
$$
and higher orders have the same polynomial bound. Formula (4) and Fourier integration now give (13), uniformly throughout these strips. Apply Cauchy's integral formula on a unit circle in one frequency before summing absolute values to obtain the derivative assertion.

Truncate all integrals in (12) at large fixed frequencies. By (13) the loss in the normalized sum of absolute values of the product is as small as desired. Within the frequency boxes replace each $F$ by its value at the center of a small fixed cell, retaining the integral of the Fourier weights over that cell. The derivative estimate and the fundamental theorem of calculus give normalized error $O_{\mathbf k,\mathbf V,\mathbf w}(\text{mesh})$ by changing one frequency at a time. Symmetric boxes and cells give real-valued sums. Make these last two errors together less than $\varepsilon/3$. This proves Theorem 1. $\square$

## A necessary discrepancy on the three sites

Write $\overline F=X^{-1}\sum_{X<n\le2X} F(n)$ on ordinary integers and put
$$
 V(z)=\prod_{p\in I,\ p\le z}(1-1/p),\quad
 C_*=\frac{e^{\gamma/3}}{\Gamma(2/3)},\quad
 \mathfrak S=\prod_{p\in I}\frac{1-3/p}{(1-1/p)^3},\quad D=X/108.
$$
For three separate terms of the form (2) define
$$
   \mathcal D(F_0,F_1,F_2)
       =\sum_t\prod_i F_i(n_i)-D\mathfrak S\prod_i\overline F_i .    \tag{14}
$$

**Theorem 2.** If the strict lower bound fails, then for **every** choice of the numbers, order and separation requirements in Theorem 1 there are fixed ranges, functions, characters and frequencies in (2) such that
$$
                        |\mathcal D(F_0,F_1,F_2)|\gg X/L            \tag{15}
$$
along a sequence of heights. For any one of the three sites $l$, on that same sequence and for those same choices, one also has
$$
 \left|\sum_t \left(F_l(n_l)-
             \frac{\overline F_l}{V(Y)}\rho_Y(n_l)\right)
                           \prod_{i\ne l}F_i(n_i)\right|\gg X/L,     \tag{16}
$$
where $\rho_z$ is avoidance through $z$ and
$Y=X^{\exp(-C\sqrt{\log L})}$ is the cutoff of the [third graph](third-centers.md#two-clean-sites-with-a-larger-third-sieve). An $o(X/L)$ estimate in (14) for all such terms at one prescribed pattern of separations would give the full asymptotic $D\mathfrak S(C_* V(X))^3$.

**Proof of (15).** Theorem 1 can include the three requirements
$$
                X^{-1}\sum_{X<n\le2X}|P_i(n)-\rho(n)|
                                      < \varepsilon L^{-1/3}       \tag{17}
$$
for all sufficiently large $X$. Indeed use the one-variable version of (4), given by [Shiu's estimate](https://arxiv.org/pdf/1102.1643#page=1) at modulus one, for the polynomial $n$ and just one factor $\rho$ in the measure for (6), replacing its normalization by $L^{1/3}/X$. In (8) retain just the corresponding site. At two and three the small-prime terms cost bounded factors since all higher coefficients have uniform polynomial bounds. A mark at either prime would require a discarded high power for large $X$. The identical argument gives the one-site version of (13). Choose the error allowances for these finitely many requirements simultaneously.

Use the [single clean mean](../../Arithmetic-Records.tex#L649-L688) to replace $\overline P_i$ by $C_*V(X)$ up to $O(\varepsilon L^{-1/3})+o(L^{-1/3})$. If the strict count is $o(X/L)$ along a sequence, take $\varepsilon$ sufficiently small. Equations (3) and (17) show $|\mathcal D(P_0,P_1,P_2)|\gg X/L$ there. Multilinearity and finiteness give (15) on a subsequence. Conversely take $\varepsilon$ arbitrarily small if every fixed term has discrepancy $o(X/L)$.

**Proof of (16).** For any fixed choices in (2), and distinct $l,j,m$, we have
$$
      \sum_t\rho_Y(n_l) F_j(n_j) F_m(n_m)
       =D\mathfrak S V(Y)\overline F_j\,\overline F_m
                    +o(X V(Y)L^{-2/3}).                            \tag{18}
$$
Here is the reduction to [the two fixed-power tails theorem (1)](two-power-tails.md#statement). Fourier invert $uV_j(u)$ as in (13) at both sites. Frequencies $s$ outside a large fixed box can be discarded with arbitrarily small relative error by the polynomial bounds in that proof, using (4) with $\rho_Y$ on the remaining site. For the ordinary means use the one-site bound. Inside the box let $A$ bound the auxiliary frequencies. Write $B$ for the multiplicative function with all factors paired obtained there, with phases $e^{is_j v}$. For $p\le X^\eta$, any $a\ge1$, it satisfies
$$
             |B(p^a)-\rho(p)^a|
                         \ll_{A,k} (1+a)^{C_k}u(p).                \tag{19}
$$
Indeed the paired ratios become one when their auxiliary phases are one, and every term in the difference has a factor $e^{is_j v}-1$. Replace these local functions by $\rho$ through $X^\eta$. The absolute cost is $O_{A,k}(\eta)$ in the indicated normalizations. To see this, at small primes take the multiplicative majorant with values
$$
        \rho(p)^a+\eta^{-1}|B(p^a)-\rho(p)^a|
$$
and at larger primes take $|B(p^a)|$. The absolute difference of the products is at most $\eta$ times the majorant, by expansion with at least one change. The local bounds in (4) are uniform for fixed $A,k$ and the extra first-order prime cost is $O_{A,k}(1)$ by $\sum_{p\le X^\eta}u(p)/p\ll\eta$ for large $X$. This also handles the ordinary means. One may use the majorants on both sites simultaneously.

The new functions are exactly $\rho_{X^\eta}(n)$ times a function of the whole part above $X^\eta$, bounded in terms of $\eta,k$ since there are at most $2/\eta$ prime occurrences there. Cap that function outside the required range if needed. Multiplication by $3-i$ now makes no difference, so the theorem cited above applies with $Z=Y$ and third test one. Its uniformity allows integration over the fixed boxes. Take the height limit, then $\eta$ to zero, then the boxes to infinity. This proves (18). Multiply by $\overline F_l/V(Y)$, using the one-site bound $\overline F_l\ll L^{-1/3}$, and subtract from (15). $\square$

[All seven simultaneous centerings](free-centering.md#all-three-subtractions-at-once) retain the same discrepancy. The [joint local law](free-centering.md#local-law-with-an-outside-congruence) also permits arbitrary weights on the cofactor tuple at one site.

## What remains to be counted

After fixing all but one free factor per site, writing the three remaining variables as $g_i$ and absorbing the other factors into $m_i$, their equations are
$$
              3m_0g_0-2m_1g_1=1,\qquad 2m_1g_1-m_2g_2=1 .
$$
If the $b_j$ are all small, the simultaneous progression when compatible is longer than the interval of parameters. Thus using just the length of this progression loses the contribution one seeks. A next operation is to vary different free factors in successive differences while retaining the signed weight on each $h$. The separation in Theorem 1 allows a later factor to be much shorter than every previous difference scale fixed in advance. No estimate here excludes (15).
