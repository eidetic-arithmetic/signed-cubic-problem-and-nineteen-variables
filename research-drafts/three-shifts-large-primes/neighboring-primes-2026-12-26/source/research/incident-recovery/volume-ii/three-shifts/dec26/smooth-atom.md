# Smooth divisor sums at the product-one event

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Three shifts](HANDOFF.md) · [Pair truncation](pair-asymptotic.md#approximating-the-clean-test) · [Why weak limits lose the atom](relaxed-marginals.md#what-remains-at-the-atom) · [Checks](check_smooth_atom.py)

Smooth the Möbius sum at the **same** level $X^{1-a}$ on all three sites. The product approximates strict avoidance with absolute error $O(a^{1/3}X/\log X)$ summed over actual rows. There is no preliminary small-prime sieve. The approximation allows every additional bounded weight, including a joint reading of all the factorizations.

An error forces almost all the mass at a site into a squarefree forbidden divisor. This excludes every large allowed prime. Small forbidden primes cancel by finite differences. The gain is the difference between the densities of allowed and forbidden primes at **one** site. It survives multiplication at any fixed number of shifts.

## A general approximation theorem

Fix distinct integer shifts $h_1,\ldots,h_m$ and a progression of fixed modulus $M$. Write $X<t\le2X$ in the progression, $n_i=t+h_i$ and $L=\log X$. Let $\mathcal I$ be a set of primes greater than $m+1$ avoiding the divisors of $M\prod_{i<j}(h_i-h_j)$, with
$$
 V(z)=\prod_{p\le z,\ p\in\mathcal I}(1-1/p)
        \asymp(\log(2z))^{-\alpha},\qquad 0<\alpha<1/2 .
$$
Call primes in $\mathcal I$ forbidden and the rest allowed. Let $\rho$ indicate absence of forbidden prime factors. A star restricts a divisor to squarefree products of forbidden primes, including 1. Use a fixed smooth $0\le g\le1$ on the real line, equal to one through 0 and zero from 1 onwards. Put
$$
 G_a(x)=g((x-1+2a)/a),\qquad
 P_a(n)=\sum_{d\mid n}^*\mu(d)G_a(\log d/L),\qquad
 E_a(n)=|P_a(n)-\rho(n)|.
$$

**Theorem 1.** For every set of sites $J$ and fixed real $b_i\ge1$ on $J$ one has
$$
 \sum_t\prod_{i\in J} E_a(n_i)^{b_i}\prod_{i\notin J}\rho(n_i)
       \ll \frac X{L^{m\alpha}}\,a^{(1-2\alpha)|J|}.                  \tag{1}
$$
The constant may depend on the fixed system, exponents and smooth function. The estimate holds for all sufficiently small $a>0$ and $X$ sufficiently large depending on $a$. Consequently
$$
 \sum_t\left|\prod_i P_a(n_i)-\prod_i\rho(n_i)\right|
                 \ll a^{1-2\alpha} X L^{-m\alpha}.                  \tag{2}
$$
The same conclusion holds in every fixed absolute moment of order at least one. In fact $\rho E_a=0$ pointwise, so terms for distinct nonempty sets $J$ in the expansion of the difference have disjoint supports.

The proof permits different forbidden sets at different sites, each avoiding the indicated finite exceptional primes, with exponents $0<\alpha_i<1/2$. In (1) replace $m\alpha$ by $\sum\alpha_i$ and the power of $a$ by $\sum_{i\in J}(1-2\alpha_i)$.

## Only a short interval of primes can still branch

Fix an error site, write $n=n_i$, and suppose $E_a(n)>0$. Then $n$ is not clean. Write its distinct forbidden primes in increasing order, assigning each the size $\log p/L$. Pad the size list at the end by infinities. Fix a positive integer $r$ to be chosen. Let $s,v$ be the lower ends of the intervals
$$
                 (a2^{-j-1},a2^{-j}]\qquad(j\ge0)
$$
containing the first and $r$th sizes respectively after capping at $a$. Thus $s\le v$ and there is no forbidden prime through $X^s$. Put
$$
 N_v(n)=\#\{p\mid n:p\in\mathcal I,\ X^v<p\le X^{3a}\}.
$$
We claim that no allowed prime above $X^{3a}$ divides $n$, and that
$$
          E_a(n)\ll_r \frac{s}{a}\left(\frac{v}{a}\right)^{r-1}
                               2^{N_v(n)} .                         \tag{3}
$$

Select up to $r$ of the smallest forbidden primes, taking only those through $X^a$, and let $S$ be their product. Group the sum defining $P_a$ by its divisor $e$ outside this selection. Each group, apart from $\mu(e)$, is an iterated finite difference of $G_a$ starting at $\log e/L$, with steps the selected sizes. With a nonempty selection it vanishes if $eS\le X^{1-2a}$. For an empty selection use $G_a-1$ in the entire sum, since $\sum_{d\mid n}^*\mu(d)=0$. The same vanishing then holds. Successive integrations of derivatives bound each group by a constant depending on $r,g$ times the product of the selected sizes divided individually by $a$. This is $\ll_r(s/a)(v/a)^{r-1}$, including a shortened list since every missing capped entry then equals $a$.

Any nonzero group has $n/(eS)\le3X^{2a}<X^{3a}$. This proves the assertion about allowed primes. Every forbidden prime above $X^{3a}$ is forced into $e$, and every forbidden prime through $X^v$ is selected. Thus only the primes counted by $N_v$ can vary in $e$. This proves (3). The treatment of an empty selection matters since the term $d=1$ in the original sum always equals one.

## Paying for all sites at once

Choose an integer $B>4m+4$, set $b=\max(\{1\}\cup\{b_i:i\in J\})$ and $K=2^{Bb}$. With $N=N_v(n)$,
$$
 2^{bN}\ll_{B,b}
 \sum_{\substack{d\mid n,\ d\le X^{2/B}\\
         p\mid d\Rightarrow X^v<p\le X^{3a}}}^{*} K^{\omega(d)}.       \tag{4}
$$
Indeed use the product of the smallest $\lfloor N/B\rfloor$ eligible primes. Its log is at most $(\log n)/B$ and the unaccounted exponent in $2^{bN}$ is bounded by $Bb$. The sum of the exponents $2/B$ across all sites is less than $1/2$.

Fix all $s_i,v_i$ at error sites and expand (4). The prescribed divisors $d_i$ must be pairwise coprime by the restrictions on the primes. Together they give one progression of modulus $MD$ with $D=\prod d_i\le X^{1/2}$. Outside the fixed exceptional primes and those dividing $D$, impose the following exclusions for a small fixed $c>0$ with $3a<c$.

* At clean sites exclude forbidden prime divisors through $X^c$.
* At error sites exclude forbidden divisors through $X^{s_i}$ and allowed prime divisors in $(X^{3a},X^c]$.

The roots are distinct. At a prime with $j$ roots, $1-j/p\le(1-1/p)^j$. Omit primes dividing $D$ at a cost of at most $K_0(D)=\prod_{p\mid D}(1+C_m/p)$ for a sufficiently large constant. The bounded-dimension upper sieve at level $X^{1/4}$ gives a count
$$
 \ll \frac{X K_0(D)}{D L^{m\alpha}}
                  \prod_{i\in J} s_i^{-\alpha}a^{1-\alpha}.          \tag{5}
$$
Indeed each allowed-prime interval costs $O(a^{1-\alpha})$ by the assumed two-sided Mertens estimate and ordinary Mertens. Each small forbidden exclusion costs $O((s_i L)^{-\alpha})$. Choose $c$ small enough for the fixed sieve dimension. The CRT rounding sum $O(X^{1/4}\log^{O_m(1)} X)$ per progression is absorbed uniformly since $X/D\ge X^{1/2}$. This proof includes $J=\varnothing$.

For each $i\in J$ the sum of the weights from (4) with $K_0(d_i)/d_i$ is at most
$$
 \prod_{X^{v_i}<p\le X^{3a},\,p\in\mathcal I}
             (1+K(1+C_m/p)/p)\ll_{K,m}(a/v_i)^{K\alpha}.
$$
The $O_{K,m}(1/p^2)$ in the logarithmic comparison is summable. Raise (3) to $b_i$ and keep only the first power of the two ratios, both at most one. For each error site, after (5), the remaining cost is at most a constant times
$$
 \begin{aligned}
 \sum_{v}\sum_{s\le v}
      \frac{s}{a}\left(\frac{v}{a}\right)^{r-1}
      s^{-\alpha}a^{1-\alpha}(a/v)^{K\alpha}
 &\ll a^{1-2\alpha}\sum_v(v/a)^{r-(K+1)\alpha}\\
 &\ll a^{1-2\alpha}
 \end{aligned}
$$
by choosing $r>(K+1)\alpha$. Both sums use the indicated geometric grid. This proves (1) and (2). The different-set case changes only the local factors and the choice of $r$. ∎

## The main term and a signed sum with no preliminary sieve

Return to the inert primes $I$ outside six in $\mathbb Q(\sqrt[3]2)$, $t\equiv3\bmod108$, $n_i=t-i$ for $i=0,1,2$. Here $\alpha=1/3$ by fixed-field Mertens. Let $C_X=\sum_t\prod_i\rho(n_i)$, $D=X/108$, $C_*=e^{\gamma/3}/\Gamma(2/3)$ and
$$
 \mathfrak S=\prod_{p\in I}\frac{1-3/p}{(1-1/p)^3},\qquad
 H_X=D\mathfrak S (C_*V(X))^3\asymp X/L .
$$
This uses the [single-integer mean](../../Arithmetic-Records.tex#L649). As proved in [§2 of Three Consecutive Cubic Norms](../../Three-Consecutive-Cubic-Norms.tex#L89), strict avoidance implies that all three unnormalized integers are integral norms. Local acceptance also permits positive inert valuations divisible by three.

For pairwise coprime starred indices $\mathbf d=(d_0,d_1,d_2)$ write $q=d_0d_1d_2$. Let $N_X(\mathbf d)$ count $t$ in our progression and interval with $t\equiv i\bmod d_i$ at each site. This is a single residue-class count modulo $108q$. Define
$$
 \mathcal R_a(X)=
 \sum_{\substack{\mathbf d\ {\rm pairwise\ coprime}\\q>X/L^5}}^*
   \mu(q)\prod_{i=0}^2 G_a(\log d_i/L)
                   \left(N_X(\mathbf d)-\frac{D}{q}\right).
$$

**Theorem 2.** With the common transition above,
$$
       \frac{C_X}{H_X}=1+\frac{\mathcal R_a(X)}{H_X}
                               +O(a^{1/3})+o_{X\to\infty;a}(1).     \tag{6}
$$
In particular the strict lower bound is equivalent to
$$
          \lim_{a\downarrow0}\liminf_{X\to\infty}
                    \mathcal R_a(X)/H_X>-1.                        \tag{7}
$$
The outer limit exists. Failure along a sequence forces the normalized remainder within $O(a^{1/3})+o_{X;a}(1)$ of $-1$ for every sufficiently small fixed $a$ on that same sequence.

**Proof.** Set $\lambda_d=\mu(d)G_a(\log d/L)$ on starred indices and zero elsewhere. By (2) it suffices to expand the three $P_a$. The contribution of rounding for $q\le X/L^5$ is $O(X/L^3)$ since each class costs at most one and the number of ordered factorizations through $U$ is $O(U\log^2(2U))$. It remains to show
$$
 \sum_{\mathbf d\ {\rm pairwise\ coprime}}\prod_i\frac{\lambda_{d_i}}{d_i}
             =\mathfrak S\left(\sum_d\frac{\lambda_d}d\right)^3
                           +o_a(L^{-1}).                            \tag{8}
$$
The one-site sum is $(C_*+O(a^{1/3})+o_X(1))V(X)$ by (2) at one site, the ordinary clean mean and the rounding error $O(X^{-a})$ in its average.

For (8) use two probability models on the primes in $I$ through $X$, independent from prime to prime. In the first, each site has a hit independently with probability $1/p$ at $p$. In the second, each site alone is hit with probability $1/p$ and the remaining outcome is no hit. Evaluate $P_a$ on the product of the hit primes at its site. The expectations of the product of the three readings are the cube in (8) and its left side respectively.

Here is the absolute bound needed to compare them. Under either model, or any mixture choosing one of the two laws separately at each prime, with hits or blanks prescribed at one prime $p$, we have
$$
       \mathbb E\prod_i|P_a|\ll_a L^{-1}.
$$
If there is a prescribed hit the bound improves by a factor $O(\log p/L)$. Indeed at a site with hit set $S$ the sum is bounded by
$$
                 O_a(2^{|S|})\prod_{r\in U}\frac{\log r}{L}
$$
for any $U\subseteq S$ of size at most two, by pairing at those primes and integrating the derivatives. Choose the prescribed hit when present and the least remaining hit, or just the least hit if none is prescribed. For the latter minimum use size one in case of no remaining hit. Write that size as the integral over $0<u<1$ of the flag of no remaining hit through $X^u$. At every other prime $r$ each site contributes the local factor $1-1/r$ if exclusion is active and $1+1/r$ otherwise, in the independent model. In the second model the factor is $1+\sum_i \varepsilon_i/r$ with $\varepsilon_i=-1$ for exclusion, $+1$ otherwise. The ratio to the first model is $1+O(r^{-2})$. Thus the cost per site after taking products is
$$
 \ll \int_0^1 L^{1/3}(1+uL)^{-2/3}\,du\ll L^{-1/3}.
$$
Omitting one prime costs a bounded factor. This proves the bounds.

Fix $P$ large. Changing the law at one prime $p>P$ costs $O_a(L^{-1}/p^2)$ because the total variation of the local laws is $O(p^{-2})$. Sum over these primes. At the finitely many $p\le P$ the total contribution of outcomes with a hit is $o_{P,a}(L^{-1})$ by the improved bound. With no hits there, the two probabilities differ by precisely the partial product for $\mathfrak S$, with identical remaining laws after the changes above $P$. First take $X\to\infty$ and then $P\to\infty$. This proves (8), hence (6). Taking lower limits in (6) proves (7). ∎

## Sharpness on one integer

The error power in (2) at a single cubic site cannot be improved for these cutoffs. For all small fixed $a$ and sufficiently large $X$,
$$
            \sum_{X<n\le2X}|P_a(n)-\rho(n)|
                         \gg a^{1/3} X L^{-1/3}.                    \tag{9}
$$
Indeed take
$$
 n=qeh,\qquad X^{a/4}<h\le X^{a/2},\quad \rho(h)=1,\qquad
 e\le X^{1/10},\quad p\mid e\Rightarrow X^{3a}<p\le X^{.02},
$$
with $e$ starred and $q$ inert prime in $(X/(eh),2X/(eh)]$. The factorization is unique since $q$ is the largest forbidden prime and $qe$ is the whole forbidden part. We have $qe>X^{1-a}$, and every proper divisor of $qe$ is at most $2X/X^{3a}\le X^{1-2a}$. Hence $P_a(n)=-\mu(qe)$ and the absolute error is one.

The prime theorem gives $\gg X/(ehL)$ choices for $q$. The harmonic mass of $h$ is $\gg(aL)^{2/3}$ by the one-site mean and partial summation. The Euler product for $e$ before the length restriction is $\gg a^{-1/3}$. Under its harmonic probability distribution the expectation of $\log e$ is at most $\sum_{p\le X^{.02}}(\log p)/p\le .021L$ for large $X$. Thus the length restriction keeps a fixed fraction by Markov. This proves (9).

For comparison, take forbidden primes $p\equiv3\bmod4$ outside any fixed finite set. The same proof gives a one-integer lower bound $\gg X L^{-1/2}$ independent of $a$ because the two harmonic factors now have powers $1/2$ and $-1/2$. Here the usual Landau–Selberg–Delange mean for integers supported on the complementary primes gives the $h$ estimate, or apply the [single-integer argument](../../Arithmetic-Records.tex#L649) with prime density $1/2$ and no progression. Thus the density restriction in Theorem 1 has a genuine endpoint obstruction for this family of smooth sums.

The signed sum in (6) retains all three congruences at once. Its indices separately stop below $X^{1-a}$, but their product can be nearly $X^{3-3a}$. Neither the absolute error bound nor the calculation of the main term controls that discrepancy. In particular (9) concerns errors of approximation, not a source of successful triples.

