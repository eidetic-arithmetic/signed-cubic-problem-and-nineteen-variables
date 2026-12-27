# The same centered sum for the third tail and the avoidance atom

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Actual sieve](sifted-tails.md) · [Smooth approximation](smooth-atom.md) · [Adaptive tables](short-tables.md) · [Modulus differencing](band-differencing.md) · [Finite checks](check_joint_remainder.py)

There are two different normalizations. The third large-prime test asks for cancellation relative to the population left by the three small sieves. Exact avoidance needs cancellation, or a one-sided bound, on a smaller scale. Both questions reduce to *the same family of centered trilinear sums*. One can remove all lower-dimensional terms, all short neighboring pairs, and some products beyond the length of the interval. This reduction is uniform even if the divisor coefficients on each site are chosen after seeing the three small-prime profiles.

## The sum that remains

Use the [two-site notation](sifted-tails.md#statement), with $n_i=t-i$ unnormalized, $X<t\le 2X$, $t\equiv3\bmod108$, $L=\log X$ and
$$
 Y=X^{\exp(-C\sqrt{\log L})},\qquad \nu=1/\log L.
$$
Let $T(t)$ be the vector of inert hits through $Y$ on the three sites. Each prime records either a blank or one site. Fix $0<a<1/4$. For each possible profile $T$ take three arbitrary sequences $\lambda_{i,T}(d)$, bounded by one, supported on
$$
 d\le X^{1-a},\qquad p\mid d\ \Longrightarrow\ p>Y.
$$
Allow $d=1$. Write
$$
 Z_i(d;t)=\mathbf1_{d\mid n_i}-1/d,\quad
 K_{i,T}(n)=\sum_d\lambda_{i,T}(d)(\mathbf1_{d\mid n}-1/d).
$$
For a set $\mathcal U$ of triples define
$$
 \mathcal B(\mathcal U)=
 \sum_t\sum_{\mathbf d\in\mathcal U}
                \prod_{i=0}^2\lambda_{i,T(t)}(d_i) Z_i(d_i;t).
$$
One bounded profile multiplier can be incorporated in any one sequence. In particular we write $\mathcal B_y$ for coefficients independent of $T$ with the common extra multiplier $\mathbf1_{t\in\mathcal A_y}$, $1\le y\le Y$.

Start with the following set $\mathcal H$ of pairwise coprime triples:
$$
 d_i>1,\qquad \prod_i d_i>X^{1-\nu},\qquad
          d_jd_l>X^{1/2-\nu}\quad\text{for every pair}.              \tag{1}
$$
There is an optional further deletion. Partition into integer dyads $D_i\le d_i<2D_i$ with $D_i$ powers of two. In boxes satisfying
$$
 \min D_i\ge X^{.01},\qquad \min_{j<l}D_jD_l\ge X^{.5},\qquad
            X\le D_0D_1D_2\le X^{1.002}/8,                          \tag{2}
$$
delete the squarefree triples for which **the two indices opposite a longest dyad** have no prime exceeding $X^{.002}$. Here squarefree means that the product is squarefree. Break ties by least index. Write $\mathcal H'$ for what is left. There is no smoothness restriction on the longest index.

**Theorem 1.** For $\mathcal U=\mathcal H$ or $\mathcal H'$ and each fixed $A>0$,
$$
 \sum_t\prod_i K_{i,T(t)}(n_i)
             =\mathcal B(\mathcal U)+O_{A,a}(XL^{-A}).                \tag{3}
$$
In particular, one can sum absolute errors over all small profiles for fixed sequences, by choosing the phases profile by profile. One can also take the supremum over sequences separately at each profile before summing. No conditioning on two complete large-prime parts is involved.

### Reducing profiles to congruences

Any partial sum at one row is bounded by $\prod_i(\tau(n_i)+O(L))$ in absolute value, even after taking absolute values inside. Its fixed moments cost at most fixed powers of $L$ on average, by Hölder and the ordinary divisor moment bound. Terms with a shared prime $p>Y$ cost $O_A(XL^{-A})$ altogether. Indeed for site $i$ the part divisible by $p$ costs at most $\tau(n_i)\mathbf1_{p\mid n_i}+O(L/p)$. Multiply two such expressions. Simultaneous hits are impossible, $\sum_{p\mid n_i,p>Y}1/p\ll L/Y$, and $\sum_{p>Y}p^{-2}\ll1/Y$. These arguments apply to arbitrary subsets of the triples. An index one contributes zero.

Expand the profile dependence by subset inversion as in [the marked estimate](short-tables.md#the-marked-estimate-for-arbitrary-tables). For a given row, sum over subsets of its nonblank primes, with their site assignments, and at each such subset take the alternating sum over subprofiles setting the other entries to blank. In each summand the coefficient is still a product of three fixed sequences. Truncate the outer sum after $J=\lceil C_A\log L\rceil$ primes. With $H$ nonblank primes the error vanishes for $H\le J$, and otherwise costs at most $(1+3^H)\prod_i(\tau(n_i)+O(L))$. Since $3^H\le\prod_i\tau(n_i)^2$, Cauchy and the divisor moment bound suffice. Indeed
$$
 \#\{H>J\}\le \sum_t\binom H{J+1}
 \ll X\frac{(O(\log L))^{J+1}}{(J+1)!}+(3Y)^{J+1}
$$
by CRT. Taking $C_A$ large gives any desired log saving.

We are left with a squarefree modulus $s\le Y^J=X^{o(\nu)}$ carrying one site assignment per prime, besides the original progression. The total number of terms including subprofiles is $X^{o(\nu)}$ and their total reciprocal weight is $\ll\prod_{p\le Y}(1+6/p)\ll L^6$. The assignments and subprofiles may affect all three sequences. This last freedom will matter in the distribution argument below.

For any subset with $\prod d_i\le X^{1-\nu}$ the CRT length terms cancel on expanding the three centered factors, as the indices are pairwise coprime and coprime to $108s$. Rounding costs $O(X^{1-\nu+o(\nu)}L^2)$ by the ternary divisor bound. Two different short-pair conditions $d_jd_l\le X^{1/2-\nu}$ imply $\prod d_i\le X^{1-2\nu}$. Thus it remains to discard one short-pair region at a time, with the opposite index completely unrestricted within its original support. We can restore shared primes for each such region by the preceding absolute bound.

### A distribution estimate with one unrestricted integer factor

For fixed coefficients $\lambda$ as above write $K(n)=\sum_d\lambda(d)(\mathbf1_{d\mid n}-1/d)$. Let $N=X^{1-o(\nu)}$ up to fixed factors and let $J_N$ be any interval in $[N/3,3N]$. For unit $r$ put
$$
 E(q,r)=\sum_{n\in J_N,\ n\equiv r\bmod q} K(n)
       +\frac{|J_N|}{q}\sum_{(d,q)>1}\frac{\lambda(d)}d .
$$
Here $|J_N|$ denotes length. For every fixed $K_0>0$,
$$
 \sum_{q\le N^{1/2-\nu/2}}\tau(q)^{K_0}
  \max_{(r,q)=1}|E(q,r)|
                       \ll_{K_0,a} N X^{-\nu/10}.                     \tag{4}
$$
The saving beats the number of small profiles in the truncation. We apply (4) anew for each term, keeping one fixed sequence while the neighbor modulus varies.

First take weight one. For $d\le N^{1/4}$ use direct counting, costing $O(N^{1/4})$ per modulus apart from the missing main terms when $(d,q)>1$. The correction in $E$ restores these terms. For all $d$ together its absolute size is
$$
 \ll \frac Nq\sum_{p\mid q,\ p>Y}\frac{L}{p}\ll\frac{NL^2}{qY}.
$$
For larger $d$ expand the divisible count in characters of the unit group of $q$. The principal term for $(d,q)=1$ counts the free cofactor coprime to $q$, divided by $\varphi(q)$. It equals $|J_N|/(dq)+O(\tau(q)/\varphi(q))$ by inclusion-exclusion, with $|J_N|$ denoting length. These errors sum to $O(X^{1-a}L^{O(1)})$, including the harmless rounding of the subtracted constant.

For clarity, the nonprincipal argument is the [bilinear distribution calculation](../sign-transfer.md#transfer-for-a-bilinear-mark) with a free **integer**. For primitive conductor $1<f\le X^{a/10}$, $q=uf$, sum first over the cofactor in its exact interval, removing factors of $u$ by inclusion-exclusion. Complete periods give zero, hence the cost is at most $f\tau(u)$ per $d$ and character. There are at most $f$ primitive characters and $1/\varphi(uf)\le1/(\varphi(u)\varphi(f))$. Summing gives $O(X^{1-a+2a/10} L^{O(1)})$.

For $f\asymp F$ above $X^{a/10}$, fix $u$ and dyads $d\asymp R$, cofactor $\asymp S$, $RS\asymp N$. Separate the product interval by truncated Perron at half integers, height $X^4$, costing $O(L)$ in total integral weight and negligible errors. Indeed each product is an integer at distance at least $1/2$ from an endpoint after adjustment, so the per-product truncation error is $O(N/X^4)$ on the dyads. The two restrictions of coprimality to $u$ enter the two factors separately. By Cauchy and the multiplicative large sieve on each factor, the contribution is bounded by
$$
 \frac{O(L)}{F\varphi(u)}
      \sqrt{(F^2+R)R(F^2+S)S}
 \ll\frac{L}{\varphi(u)}
       (N/F+N/\sqrt R+N/\sqrt S+\sqrt N F).
$$
Here $R\gg N^{1/4}$ and $S\gg N X^{-1+a}$, both of fixed positive power size. The upper bound on $F$ saves a factor $\gg N^{\nu/2}$ in the last term. Sum over dyads and $u$, using $\sum_{u\le N}1/\varphi(u)\ll L$, giving a bound $O(N X^{-\nu/3})$ for large $X$. Finally the discrepancy for each unit class is $\ll NL/q$, by bounding $\tau(n)$ with twice the count of divisors up to $\sqrt{3N}$ and summing on the class. Weighted Cauchy using $\sum_{q\le N}\tau(q)^{2K_0}/q\ll L^{O_{K_0}(1)}$ restores the weights in (4). ∎

### Removing a short neighboring pair

Fix one expanded profile term. Write $s=gh$, with $g$ the part assigned to site $i$ opposite the short pair. Expand the two factors at $j,l$ with $d_jd_l\le X^{1/2-\nu}$, leaving the centered sum at $i$ intact. For each choice of active divisibilities let $b$ be the product of the active indices. If both are active they must be coprime. At fixed $b$ the sum of absolute coefficient weights, including the reciprocals of inactive indices, is $O(\tau(b)L^2)$. Here we can bound each inactive reciprocal sum by dropping its cutoff relation with the active index.

Put $c_i=3-i$ and write $n_i=c_i g n$. The fixed progression becomes $n\equiv\bar g\bmod (108/c_i)$, and all divisibility tests at site $i$ in $K$ survive unchanged. The assignments to sites other than $i$, including those at $b$, give one unit class of $n$ modulo $hb$ since their offsets from $i$ are nonzero of absolute value at most two. Thus $N=X/(c_i g)$ and
$$
                 q=(108/c_i)hb\le N^{1/2-\nu/2}.
$$
The interval for $n$ depends only on $g$ and $i$. The $E$ terms of (4) cost $O(N L^2 X^{-\nu/10})$ per expanded profile term, as $b$ determines $q$ injectively. The total over all such terms beats every log power. For the correction in $E$ use instead its pointwise bound $NL^2/(qY)$ up to a constant. Summing over $b$ with its weights costs $\ll XL^{O(1)}/(sY)$, and the reciprocal sum over profile terms is polynomial in $L$. This distinction avoids paying the number of profiles against just $Y^{-1}$. We have proved (3) for $\mathcal H$.

### Removing the boxes in (2)

We include details of how far the [reciprocal-phase argument](band-differencing.md#the-reciprocal-sum) transfers to arbitrary sequences. Fix a box and a term of the profile expansion. If any of the three centered factors contributes its constant part, the remaining modulus before $108s$ is at most $X^{.992}$. Rounding those terms, including the reciprocal sums of inactive indices, costs $O(X^{.992}L^{O(1)})$. Their length terms cancel that of the all-active count. It suffices to bound the all-active count minus its length term.

Take $i$ on a longest dyad and write $a_0=d_i$, $b_0=d_jd_l$, $A_0=D_i$, $B_0=D_jD_l$, $d_0'=108s$. Split $b_0$ into a bounded number of dyads. Since $A_0$ is the longest dyad, $A_0\ge (A_0B_0)^{1/3}\ge X^{1/3}$ and $B_0\le(A_0B_0)^{2/3}$. Thus
$$
 A_0\ge X^{.33},\quad X^{.49}\le B_0\le X^{.669},\quad
                   A_0B_0\le X^{1.002}.
$$
At most $\tau(b_0)=X^{o(1)}$ assignments to $j,l$ are possible. In the reciprocal phase (4) of [the differencing proof](band-differencing.md#the-reciprocal-sum), the residue of $t-i$ is a unit at every prime of $b_0$, and the two weights separate as the coefficient on $a_0$ and the product on an assigned $b_0$. The collision and frequency estimates there require only the following facts.

* After Cauchy removes the coefficient on $a_0$, pairs $b_0,b'_0$ with gcd exceeding $X^{.06}$ cost $O(B_0^2X^{-.06+o(1)})$ in number with assignments. For the rest, at frequencies $0<|h'|\le X^{.0021}$, primes supporting a unit coefficient have product at least $b_0 b'_0/((b_0,b'_0)^2 |h'|)>X^{.84}$. The modulus $Q=d_0'[b_0,b'_0]$ is at most $X^{1.34}$.
* The eligible primes have size at most $X^{.002}$. Form a squarefree factor $q_0$ between $X^{.52}$ and $X^{.522}$. All remaining prime powers are at most $X^{.002}$ as well, since $s,b_0,b_0'$ are squarefree and prime to the fixed factors of $108$, so three more groups of size at most $X^{.276}$ suffice. With translate length $\lfloor X^{.05}\rfloor$ the three differencing steps apply. The exceptional divisors $e$ in [the completion estimate](band-differencing.md#differencing-the-reciprocal-phase) now cost $\tau(q_0)28^{\omega(q_0)}=X^{o(1)}$ in place of a fixed constant. Likewise the Weil constants cost $C_3^{\omega(q_0)}=X^{o(1)}$. These follow from the ordinary maximum order bound for the divisor function.
* Consequently the saving after the two roots is still $X^{-.043/16+o(1)}$, which beats $X^{-.0026}$. No size restriction on the prime factors of $a_0$ was used.

Apply [the Poisson calculation](band-differencing.md#back-to-the-three-sieves) with smoothing exponent $\tau_0=10^{-7}$. The sharp endpoint change costs $O(X^{1-\tau_0+o(1)})$ per profile term by the pointwise divisor bound on the enlarged interval. The nonzero frequencies up to $O(X^{2\tau_0} A_0 d_0' B_0/X)$ are in the indicated range and cost $O(X^{1.002+6\tau_0-.0026+o(1)})$ by double partial summation. The remaining frequencies are negligible by integration by parts. This saves a fixed power even after summing over boxes and expanded profile terms. The all-active zero frequency is exactly the required length term. This proves (3) for $\mathcal H'$. ∎

## The full third test

Fix $\eta>0$. Write $R(n)=\prod_{p>X^\eta}p^{v_p(n)}$ and take separate $|F_i|\le1$ on such parts. Let $f_i$ be their ordinary means on $X<n\le2X$ after composing with $R$. On $X^\eta$-rough integers put
$$
 \lambda_i(d)=\mathbf1_{d\le X^{1-a}}
                       \sum_{e\mid d}\mu(d/e)F_i(e),                \tag{5}
$$
and put zero elsewhere. These coefficients are $O_\eta(1)$, so rescaling is harmless. Write $\mathcal B_y^{F,a}$ for this choice.

**Theorem 2.** Uniformly in the three functions and $1\le y\le Y$, with $0<a<\min(\eta/2,1/4)$ and either remaining region,
$$
 \mathbb E_y\prod_i F_i(R(n_i))-\prod_i f_i
       =\frac{\mathcal B_y^{F,a}(\mathcal U)}{|\mathcal A_y|}
                                +O_\eta(a)+o_{X;a,\eta}(1).          \tag{6}
$$
In particular the third test for fixed $\eta$ holds if and only if
$$
 \lim_{a\downarrow0}\limsup_{X\to\infty}
   \sup_{y,F_i}\frac{|\mathcal B_y^{F,a}(\mathcal U)|}{|\mathcal A_y|}=0.
$$

**Proof.** The sum $S_i(n)=\sum_{d\mid n}\lambda_i(d)$ agrees with $F_i(R(n))$ unless $R(n)>X^{1-a}$, by ordinary inversion. It is bounded by a constant depending only on $\eta$, since even the total number of large prime factors counted with multiplicity is bounded. The exceptional probability is $O_\eta(a)$ on $\mathcal A_y$ by [the small-cofactor bound](sifted-tails.md#the-small-cofactor-on-the-actual-sparse-set), and on ordinary integers by its proof without masks or progression. Thus $m_i=\sum_d\lambda_i(d)/d=f_i+O_\eta(a)+o_X(1)$ by ordinary rounding. In $\prod_i(S_i-m_i)$ all replacements cost $O_\eta(a)+o_X(1)$ in mean. The [two-site theorem (2)](sifted-tails.md#statement) then evaluates every proper subproduct. Apply (3) and $|\mathcal A_y|\gg X/L$. ∎

For example take $F_i$ to be any fixed binomial moment of the [common band count](band-survival.md#the-two-intervals), with $\eta$ below the lower band exponent. The inversion before truncation is supported on products of exactly that many distinct band primes. For $a<\delta/4$ there is no truncation loss at any order through $(k,k,k)$. The coefficients are indicators. Thus (6) holds with just $o_X(1)$ error for these moments. This locates the signed **values** through the subpower sieve. It does not estimate their total variation up to $X^\delta$.

## The exact atom

Let $C_X,H_X,C_*,V$ be as in [the smooth approximation](smooth-atom.md#the-main-term-and-a-signed-sum-with-no-preliminary-sieve), $V=V_1$, and put
$$
            r_X=C_* V(X)/V(Y),\qquad
            |\mathcal A_Y|r_X^3\sim H_X\asymp X/L .
$$
Give all three sequences the same coefficients
$$
 \lambda(d)=\mu(d)G_a(\log d/L)
   \mathbf1_{p\mid d\Rightarrow p\in I,\ p>Y}.                       \tag{7}
$$
Write $\mathcal B_Y^a$ for these sums on $\mathcal A_Y$.

**Theorem 3.** For either remaining region in (3),
$$
 \frac{C_X}{H_X}=1+\frac{\mathcal B_Y^a(\mathcal U)}{H_X}
                         +O(a^{1/3})+o_{X;a}(1).                    \tag{8}
$$
Consequently
$$
 \liminf_{X\to\infty}\frac{C_X}{H_X}>0
 \quad\Longleftrightarrow\quad
 \lim_{a\downarrow0}\liminf_{X\to\infty}
                    \frac{\mathcal B_Y^a(\mathcal U)}{H_X}>-1.       \tag{9}
$$

**Proof.** On a site with $\rho_Y(n)=1$, $S(n)=\sum_{d\mid n}\lambda(d)$ equals the full smooth sum $P_a(n)$ exactly. Let $m=\sum_d\lambda(d)/d$. On ordinary integers in $(X,2X]$,
$$
  \sum_n\rho_Y(n)S(n)=XV(Y)m+O_{A,a}(X L^{-A})
$$
for every $A$. Indeed truncate the single small mask as above, then use CRT with one divisor through $X^{1-a}$. The independent small-mask expansion has the same factorial bound on its reciprocal tail. The identical argument on the joint progression gives $\sum_{t\in\mathcal A_Y} S(n_i)=|\mathcal A_Y|m+O_{A,a}(XL^{-A})$. Since the clean indicator vanishes outside its small mask, the one-site [absolute approximation (1)](smooth-atom.md#a-general-approximation-theorem) and the ordinary clean mean give
$$
                  m=r_X(1+O(a^{1/3})+o_{X;a}(1)).                 \tag{10}
$$

For any nonempty subset $J$ of the three sites we have
$$
 \sum_{t\in\mathcal A_Y}\left|
            \prod_{i\in J}S(n_i)-\prod_{i\in J}\rho(n_i)\right|
          \ll a^{1/3}|\mathcal A_Y| r_X^{|J|}.                      \tag{11}
$$
For all three this follows directly from the absolute approximation. For a proper subset repeat [the simultaneous upper sieve](smooth-atom.md#paying-for-all-sites-at-once) with the other sites required clean only through $Y$. In its (5) each such extra site contributes $O(V(Y))$ in place of $O(L^{-1/3})$. In detail, expand the short positive divisors at the error sites in $J$ as before. At sites outside $J$ remove the inert root only through $Y$. The joint local product is still bounded above by the product of the individual survivals, with the same factor $K_0(D)$ at the prescribed primes. Thus the estimate after the geometric sums is $O(a^{1/3}X L^{-|J|/3}V(Y)^{3-|J|})$, giving (11).

The two-site clean mass on $\mathcal A_Y$ is $(1+o(1))|\mathcal A_Y| r_X^2$ by [the third-center theorem (1)](third-centers.md#two-clean-sites-with-a-larger-third-sieve) at its upper endpoint. Therefore each two-site $S$ product has sum $|\mathcal A_Y| r_X^2(1+O(a^{1/3})+o_{X;a}(1))$. The one-site means were calculated directly. The three-site $S$ sum is $C_X+O(a^{1/3}H_X)$ by (11). Expanding $\prod_i(S(n_i)-m)$ now gives
$$
 C_X-|\mathcal A_Y|r_X^3+O(a^{1/3}H_X)+o_{X;a}(H_X)
$$
after summation. Equations (3) and (10) prove (8). Taking the inner lower limits gives the outer limit in (9) by the displayed error, proving the equivalence. ∎

## What the scales say

In (6) a row of the small sieve has weight $1/|\mathcal A_y|$. In (8) the required size of an error relative to $|\mathcal A_Y|$ is of order
$$
            r_X^3\asymp\log Y/L=\exp(-C\sqrt{\log L}).
$$
Even a proof of the fixed-$\eta$ third test with an unspecified rate would leave this issue, as (7) also uses primes down to the moving threshold $Y$. Conversely (9) needs only one signed family and a one-sided margin. The [three-cut certificate](inert-projection.md#the-positive-inequality) permits arbitrary dependence of the three inert masses, but asks for stability under replacing internal subtuple sums by their conditional averages. Neither reduction implies that stability.

The elementary constraints are joint in the three indices. A single long index can be treated as an integer convolution while the other two together fit below the square root. When their product is longer, reconstruction from two complete parts can already occur [with high probability](opposite-tails.md#reconstruction-with-high-probability). This explains why conditioning on that pair of parts loses the question. It gives no sign bound on the separated sum in (9).

