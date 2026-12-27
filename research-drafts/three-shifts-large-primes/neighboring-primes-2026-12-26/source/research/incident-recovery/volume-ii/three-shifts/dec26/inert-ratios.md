# A single opposite twist at logarithmic multipliers

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Variance on rough rows](rough-rows.md#the-variance) · [Clean pairs on the exact profiles](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root) · [Finite checks](check_inert_ratios.py)

Write $D(n)=\prod_{r\in I} r^{v_r(n)}$ for the inert part, including $D(n)=1$ when $n$ is clean. The completely multiplicative function used here is
$$
                           f_\tau(n)=D(n)^{i\tau}.
$$
A **single fixed real frequency** suffices for the obstruction below. The phase at the two sites is an opposite twist. The multipliers in the affine forms can be taken between two fixed powers of $\log X$. At such multipliers the variance still has a matching upper bound, though the sieve on the remaining integer has to change.

## The test and its scale

Use the same $I,\rho,\rho_Z$ as in the [rough-row test](rough-rows.md#the-variance). Set
$$
 L=\log X,\quad l=\log L,\quad W=L^{12},\quad Z=X^\delta,\quad
 L^3\le B\le L^6
$$
with $\delta>0$ sufficiently small and fixed and $B$ a power of two. For $m$ with no prime divisor through $W$ and $\rho_Z(m)=1$ put
$$
 \mathcal C_m=\{B\le b<2B:\ \rho(b)=1,\ bm\equiv1\pmod{54},\quad
     X<2bm+1\le2X,\quad\rho_Z(2bm-1)\rho_Z(2bm+1)=1\}.
$$
Take the empty set at all other $m$. For $b\in\mathcal C_m$ write $u=2bm-1$, $v=2bm+1$. Define
$$
 \begin{aligned}
 N_B&=\sum_m|\mathcal C_m|,\qquad
 c_B(\tau)=N_B^{-1}\sum_m\sum_{b\in\mathcal C_m} f_\tau(u)\overline{f_\tau(v)},\\
 T_B(\tau)&=\sum_m\left|\sum_{b\in\mathcal C_m}
             \{f_\tau(u)\overline{f_\tau(v)}-c_B(\tau)\}\right|^2,
 \qquad R_B=\frac{XB}{L^{5/3} l^{4/3}}.
 \end{aligned}
$$
Here $b$ is exactly the part of $bm$ supported through $W$. All restrictions on $m$ and $b$ use small primes only.

**Theorem.** Uniformly over the dyads, $N_B\asymp_\delta X/(L l)$ and $T_B(\tau)\ll_\delta R_B$. If the unrestricted lower bound fails along a sequence of heights, take a subsequence on which the clean count is $o(X/L)$. For any fixed bounded interval $J$ of real frequencies, outside a set of $\tau\in J$ of measure $o(1)$, one has
$$
                T_B(\tau)\gg_\delta R_B
                    \qquad\text{for all but }o(l)\text{ dyads}.     \tag{1}
$$
On taking a further subsequence, (1) holds for almost every **fixed** $\tau\in\mathbb R$. Thus an $o(R_B)$ bound on a positive proportion of the dyads for a positive-measure set of fixed frequencies, as $X\to\infty$, would prove the unrestricted lower bound.

In expanding $T_B$ the diagonal costs $O(N_B)=o(R_B)$. At distinct $b,b'$ all four affine values $2bm\pm1,2b'm\pm1$ have disjoint sets of prime factors above $Z$, since a common such prime would divide $2$ or $b\pm b'$.

## Sizes of the populations

Put
$$
  M_B=\sum_m\rho(m)|\mathcal C_m|,\qquad
  A_B=\sum_m\sum_{b\in\mathcal C_m}\rho(u)\rho(v).
$$
We have
$$
            M_B,A_B\gg_\delta X/(L l),\qquad N_B\ll_\delta X/(L l).
                                                                    \tag{2}
$$
For the lower bounds, use the [dyadic profile argument](rough-rows.md#how-often-a-row-and-the-two-neighbors-are-clean), this time fixing the middle part only through $W$. In the exact profile law through $Z$ the probability of the part $b$ through $W$ is $\asymp b^{-1}l^{-2/3}$ on clean $b$ coprime to six in the dyad. The reciprocal sum of these $b$ is $\gg l^{-1/3}$ by the clean mean. Conditional on this prescription, the expected log of the whole profile product through $Z$ is $O(\log W+\delta L)$, since the primes above $W$ retain the unrestricted profile law. The cap $X^\kappa$ in the [profile inequality (2)](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root) therefore retains at least half the mass for small enough $\delta$. Apply that inequality with the middle site in the pair and then outside the pair to get (2)'s two lower bounds. All normalizing factors at two and three are harmless.

Here are details for the upper estimates throughout. Put $h(a)=\prod_{r\mid a,\ r>5}(1+50/r)$ over primes. For every fixed $A>0$,
$$
 \sum_{a\asymp U}\rho(a)h(a)^A\ll_A U(\log(2U))^{-1/3}.            \tag{3}
$$
This follows by the [squarefree expansion and upper sieve](prime-rectangles.md#absolute-bound-at-the-trace-scale) on the cofactor. Thus for $a\le 2X$ with $\log a/L$ in any interval of length $s>0$ the reciprocal version has upper bound $O_A(1+(sL)^{2/3})$, by summing dyads, with the largest bound at the initial interval.

For a fixed $b$ the upper sieve on $m\asymp X/B$ has the zero class at every prime through $W$, still the zero class at inert primes through $Z$, and two extra distinct classes for $u,v$ at inert primes. Omitting primes dividing $6b$ gives at most
$$
                   \ll_\delta \frac{X h(b)}{B L l^{2/3}} .
$$
Use level $X^{.1}$ and the inert prime density $1/3$. Equation (3) yields the upper bound for $N_B$. The same sieve without the two extra classes gives
$$
       \#\{m:\mathcal C_m\ne\varnothing\}
                         \ll_\delta X/(B L^{1/3} l^{2/3}).           \tag{4}
$$

For two distinct $b,b'$ impose four extra classes in place of two. Outside the primes dividing $6bb'(b-b')(b+b')$ they are distinct. The corresponding estimate is
$$
              \ll_\delta
   \frac{X h(bb'(b-b')(b+b'))}{B L^{5/3}l^{2/3}}.
$$
The sum of the $h$ factors over clean $b,b'$ costs $O(B^2 l^{-2/3})$. To see this, expand on squarefree $e\mid bb'(b-b')(b+b')$. The terms $e>B^{1/4}$ cost $B^{-1/4+o(1)}$ per pair. For smaller $e$ there are at most $4^{\omega(e)}e$ residue pairs modulo $e$. At each such pair sieve the two variables separately in their progressions, omitting the primes dividing $e$. This gives $O((B/e)^2 l^{-2/3} h(e)^2)$ by the upper sieve through $B^{1/100}$ at level $B^{1/3}$. The sum with the expansion coefficients converges by comparison with $\sum_e 200^{\omega(e)}h(e)^2/e^2$. We obtain
$$
                       \sum_m |\mathcal C_m|^2\ll_\delta R_B,       \tag{5}
$$
and hence the claimed upper bound on $T_B$.

## No concentration of the nonzero logarithmic ratios

For a pair in these rows put
$$
              x=\log D(u)/L,\qquad y=\log D(v)/L.
$$
For every $\sigma>0$ let $K_B(\sigma)$ be the largest fraction of the $N_B$ pairs satisfying
$$
        (x,y)\ne(0,0),\qquad x-y\in J_0
$$
as $J_0$ varies over real intervals of length $\sigma$. We claim
$$
           \lim_{\sigma\downarrow0}\limsup_{X\to\infty}
                       \sup_B K_B(\sigma)=0.                        \tag{6}
$$

Fix $0<\eta<1/10$. On $x+y\le1-\eta$ prescribe the two inert parts $d_1,d_2$ and $b$. All primes of the $d_j$ exceed $Z$. They are coprime across the two sites, since $u,v$ are odd and differ by two. For each fixed choice $m$ is in one progression modulo $d_1d_2$. The same sieve as for $N_B$, with cutoff $X^{\min(\delta,\eta/100)}$ on the inert primes and level $X^{\eta/3}$, costs
$$
                    \ll_{\eta,\delta}
                      \frac{X h(b)}{B d_1 d_2 L l^{2/3}}.           \tag{7}
$$
The progression length before sieving is $\gg X^\eta/B$, so level errors are absorbed. We do not need to impose exactness of the two parts. The reciprocal sum of possible parts $d\le2X$ is $O_\delta(1)$ by Mertens above $Z$. Restricted to $d>1$ and $\log d/L$ in any interval of length $s$ it is $O_\delta(s)+o_{\delta,s}(1)$, uniformly. Remove one prime divisor and use the harmonic prime bound in the resulting interval above $Z$, then sum the complementary products. This also covers powers. With one nonunit part, or with both nonunit, the interval for $x-y$ restricts a nonunit part once the other is fixed. Thus (7) and (3) cost a fraction $O_{\eta,\delta}(\sigma)+o(1)$.

On $x+y\ge1+\eta$ prescribe instead the two clean cofactors $a=u/D(u)$ and $c=v/D(v)$. They have product $\ll X^{1-\eta}$ and are coprime to each other and to $2b$. Impose the two divisibilities on $m$ and sieve both quotient forms for **roughness** through $X^{\min(\delta,\eta/100)}$. Also sieve $m$ as in (7), without the two former extra classes. Outside $6bac$ the two new roots are distinct and nonzero. This gives
$$
                   \ll_{\eta,\delta}
          \frac{X h(b)h(a)h(c)}{B ac L^{7/3} l^{2/3}} .              \tag{8}
$$
Here $x-y=\log(c/a)/L+O(1/(XL))$. The two reciprocal sums with (3) cost $O(L^{2/3}(1+(\sigma L)^{2/3}))$. Thus (8) costs a fraction $O_{\eta,\delta}(\sigma^{2/3})+o(1)$.

It remains to let $\eta$ decrease at the boundary $|x+y-1|<\eta$. We use the elementary marginal bound that the fraction with $x$ in an arbitrary interval of length $s$ above $1/3$ is at most
$$
            O_\delta(\epsilon^{2/3})+O_{\delta,\epsilon}(s)+o(1)
                             \qquad(0<\epsilon<1/10).              \tag{9}
$$
For $x\le1-\epsilon$ use (7) with just the first prescribed part and $\eta=\epsilon$, retaining both small inert exclusions. For $x>1-\epsilon$ prescribe $a\le 2X^\epsilon$ as in (8), require the first quotient rough and the second site only inert-free through $Z$. This costs
$$
                \ll_\delta \frac{X h(b)h(a)}{B a L^{5/3} l^{2/3}}
$$
with a constant independent of $\epsilon$, since the progression has length $\gg X^{.9}/B$. Now use (3). The same marginal bound holds for $y$. In the boundary strip at least one coordinate exceeds $1/3$, and each lies in an interval of length at most $\eta+\sigma$ once the interval for $x-y$ is specified. First choose $\epsilon$ small in (9), then $\eta$, then $\sigma$ in all three regions. This proves (6).

## Almost every frequency

Given any subset of the $N_B$ pairs, form the subprobability measure $\mu$ on $x-y$ of the members with $(x,y)\ne(0,0)$, each with mass $1/N_B$. By (6), uniformly over the subset and dyad,
$$
 \int_J\left|\int e^{i\tau L r}\,d\mu(r)\right|^2d\tau
          \ll_J K_B(2\sigma)+(L\sigma)^{-1}=o(1)                    \tag{10}
$$
in the successive limits. Indeed expand the square and integrate the exponential exactly off the strip $|r-r'|\le\sigma$. No independence of the two inert parts is needed.

Use (10) first on the entire set, then on the subset with $m$ clean. Since $M_B\asymp N_B$, the two phase means differ in $L^2(J)$ by $o(1)$ from $A_B/N_B$ and $C_B/M_B$, respectively, where $C_B$ counts clean triples in this dyad. Under failure $\sum_B C_B=o(X/L)$ by uniqueness of the part through $W$. Thus $C_B/M_B=o(1)$ uniformly outside $o(l)$ dyads by Markov, whereas $A_B/N_B\gg_\delta1$. Consequently the phase means differ by at least a fixed positive constant outside a set of frequencies of measure $o(1)$ for each remaining dyad, uniformly. Summing the exceptional measures and applying Markov again makes the conclusion simultaneous on all but $o(l)$ dyads outside a single exceptional set of measure $o(1)$.

For such a dyad and frequency the inner sums in (2) of the [rough-row argument](rough-rows.md#the-variance), now with the opposite twist and the sets $\mathcal C_m$, sum over clean $m$ to a number of magnitude $\gg M_B$. Cauchy with (4) gives
$$
               T_B(\tau)\gg_\delta M_B^2 B L^{1/3} l^{2/3}/X
                           \gg_\delta R_B .
$$
This proves (1). A diagonal subsequence with summable exceptional measures on each compact interval proves the fixed-frequency assertion. ∎

The comparison (10) applies to arbitrary subsets specified independently of $\tau$. It does not control the average over the short multipliers at an individual $m$. That missing estimate in (1) is a variance for the single family $D(n)^{i\tau}$ at logarithmic coefficients, with the actual mean subtracted.
