# What survives an opposite multiplicative twist on one row

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The logarithmic rows](inert-ratios.md#the-test-and-its-scale) · [Four distinct affine factors](rough-rows.md#the-variance) · [Pure twists on moving intervals](row-pell.md#pure-twists-on-moving-intervals) · [Finite checks](check_row_projection.py)

There is an unconditional mean-square cancellation theorem on the rows, including **arbitrary subsets of their entries**, after adding a phase at the inert primes. Even a single sign at each inert prime suffices. The only term left is the actual number of clean pairs in each row. Consequently the centered variance of this twist agrees to leading order with the centered variance of those numbers. The proof needs no hypothesis about clean triples.

## Projection onto the clean entries

Let $I$ consist of the inert primes outside six in $\mathbb Q(\sqrt[3]2)$, let $\rho$ test their complete avoidance, and let $\rho_Z$ test avoidance through $Z$. Use
$$
 L=\log X,\qquad l=\log L,\qquad W=L^{12},\qquad Z=X^\delta,
 \qquad L^3\le B\le L^6,\qquad R_B=\frac{XB}{L^{5/3}l^{4/3}},
$$
with $\delta>0$ sufficiently small and fixed and $B$ a power of two. For $m$ having no prime factor through $W$ and satisfying $\rho_Z(m)=1$, take the row
$$
 \mathcal C_m=\{B\le b<2B:\ \rho(b)=1,\quad bm\equiv1\pmod{54},\quad
       X<v\le 2X,\quad \rho_Z(u)\rho_Z(v)=1\},
 \qquad u=2bm-1,\quad v=2bm+1 .
$$
Use the empty row otherwise. Write $K_{bm}=\rho(u)\rho(v)$.

Choose any positive function $g$ with $g(y)\to\infty$ and
$$
        \sup_{\delta\le r\le 2}|g(ry)/g(y)-1|\longrightarrow0 .
$$
For example, $g(\log p)$ can equal $\log\log\log p$ for large $p$. It can tend to infinity arbitrarily slowly. Indeed, given any envelope tending to infinity, choose thresholds $y_j$ with $y_{j+1}/y_j\to\infty$ so that the envelope is at least $j$ beyond $y_j$, and set $g=j$ on $[y_j,y_{j+1})$.

For $a\in\mathbb R$ define the completely multiplicative function
$$
 f_a(p)=
 \begin{cases}
 p^{i(U+Va)}\exp\!\big(i g(\log p)\cos(a\log\log p)\big)&p\in I,\\
 1&p\notin I .
 \end{cases}                                                       \tag{1}
$$
One can take $U=0,V=1$ throughout. More generally the real numbers $U,V$ can depend arbitrarily on the height and dyad. Write $F_a(b,m)=f_a(u)\overline{f_a(v)}$.

**Theorem.** For any fixed bounded interval $J$ of positive length and any coefficients $|z_{bm}|\le1$ independent of $a$,
$$
 \int_J\sum_m\left|\sum_{b\in\mathcal C_m}
              z_{bm}(F_a(b,m)-K_{bm})\right|^2 da=o(R_B),           \tag{2}
$$
uniformly in the coefficients, $B,U,V$. Thus the row mean on the entries with an inert prime cancels in mean square on the scale of the whole row. In particular one may restrict to any population determined by all the actual factorizations.

The same conclusion holds for $f_a(p)=p^{i(U+Va)}\exp(i(\log p)^a)$ on $I$ when $J$ is a compact subinterval of $(0,1)$. In both formulas the same function occurs on the two sides, with opposite twists.

**One sign per prime.** In either formula, write $\phi_p(a)$ for the argument of the extra exponential. One can replace $\exp(i\phi_p(a))$ by $H(\phi_p(a))$ for any fixed Riemann integrable, $2\pi$-periodic, unit-modulus function $H$ of mean zero. In particular one may take
$$
                 H(t)=\operatorname{sgn}(\cos t)
$$
with the value one at zeros. Then $f_a^2(n)=D(n)^{2i(U+Va)}$ exactly, where $D$ denotes the full inert part. The projection also holds for every fixed odd power of this modified twist since the sign is unchanged.

## Separation of individual prime sizes in a row

Consider the $O_\delta(R_B)$ ordered triples $(m,b,b')$ with $b,b'\in\mathcal C_m$ distinct. Consider **all** prime occurrences above $Z$ in the four forms
$$
               2bm-1,\quad 2bm+1,\quad 2b'm-1,\quad 2b'm+1 .
$$
Let $E_B(s)$ count triples for which two occurrences have normalized logarithms $\log p/L$ differing by at most $s$. We prove
$$
               \lim_{s\downarrow0}\limsup_{X\to\infty}
                       \sup_B E_B(s)/R_B=0.                         \tag{3}
$$

Put $\Delta=6bb'|b-b'|(b+b')$ and $h(n)=\prod_{r\mid n,\ r>5}(1+50/r)$ over primes. We use the [row sieve bounds](inert-ratios.md#sizes-of-the-populations). In particular for each fixed $A>0$,
$$
 \sum_{b,b'}h(\Delta)^A\ll_A B^2 l^{-2/3},\qquad
 \sum_{d\asymp D}\rho_Z(d)h(d)^A\ll_{A,\delta} D(\log(2D))^{-1/3}
                      \quad(1\le D\le 2X),                          \tag{4}
$$
where the first sum is over distinct clean $b,b'$ in the dyad. For the first estimate the same squarefree expansion as there uses $O_A(1/r)$ per prime. In the second, expand $h(d)^A$ on squarefree divisors $e$ with coefficients at most $C_A^{\omega(e)}/e$. The terms $e>\sqrt D$ cost $D^{1/2+o(1)}$ in total by counting multiples. On smaller $e$ sieve $d/e$ for inert primes through $\min(Z,D^{1/100})$ at level $D^{1/4}$ and sum the convergent series $\sum_e C_A^{\omega(e)}/e^2$. In particular the reciprocal sum in the second estimate restricted to $\log d/L$ in an interval of length $s$ is $O_{A,\delta}(1+(sL)^{2/3})$ by dyadic summation.

Different forms have no common prime above $Z$, since all their pairwise determinants divide a fixed power of $\Delta$ and $4B<Z$. Repetitions within one form, summed even without sieving, cost
$$
           O\big(B^2\{(X/B)X^{-\delta}+\sqrt X\}\big)=o(R_B)
$$
by counting multiples of prime squares. Assume the two primes $p,q$ are distinct.

Fix $0<\eta<1/20$. Occurrences with $|\log p/L-1/2|\le 2\eta$ cost $O_\delta(\eta)R_B+o_\delta(R_B)$ for fixed $\eta$. Indeed, fixing $p$ and its form puts $m$ in one progression modulo $p$ of length $\asymp X/(Bp)$ before the row restrictions, using an enlarged interval for $m$. Sieve for the zero class of $m$ through $W$, the same class at inert primes through $Z$, and the four other classes at inert primes through $Z$. Outside $\Delta$ the classes are distinct, and level $X^{.1}$ applies uniformly. The cost is
$$
                   \ll_\delta \frac{Xh(\Delta)}{Bp L^{5/3}l^{2/3}} .
$$
Sum by (4) and Mertens. For $0<s<\eta$ we are left with two ranges.

* If both exponents are at most $1/2-\eta$, impose both congruences on $m$, even if the forms coincide. The same estimate holds with $pq$ in place of $p$, with the implied constant now depending on $\eta$. Indeed the length is $\gg X^{2\eta}/B$, so use the inert cutoff $X^{\min(\delta,\eta/100)}$ and level $X^{\eta/3}$. The reciprocal sum over pairs in the band of width $s$ is $O_\delta(s)+o_\delta(1)$ by Mertens above $Z$.

* If both exponents are at least $1/2+\eta$, the forms must differ. Write them as $dp,eq$. Thus $d,e\le2X^{1/2-\eta}$, $\rho_Z(d)\rho_Z(e)=1$ and $|\log(d/e)|/L\le s+O(1/L)$. Their gcd divides $\Delta$, by eliminating $m$ from the two forms. Here each determinant has absolute value $4b,4b'$ or $2|b\pm b'|$, and the first two divide $\Delta$ when $b,b'$ are odd since $b+b'$ is even. One may restrict to odd $b,b'$ throughout by the progression. Fix $d,e$ and impose the two divisibilities. There is at most one class modulo $[d,e]$ since each coefficient is a unit at its own divisor. In this progression sieve the two quotient forms for primality, the two other forms against inert primes, and $m$ as before. Outside $\Delta de$ the original five roots stay distinct. Using the preceding reduced cutoff and level for all five tests except the fixed roughness through $W$ gives
$$
                \ll_{\eta,\delta}
                \frac{X h(\Delta)h(d)h(e)}{B[d,e]L^3l^{2/3}} .       \tag{5}
$$
Indeed the two primes cost $L^{-2}$, the other two forms $L^{-2/3}$ and $m$ costs $L^{-1/3}l^{-2/3}$. The sieve rounding errors are absorbed by the power length. Omit primes through five throughout the upper bounds.

To sum (5), bound $(d,e)$ by $\sum_{k\mid\Delta,\ k\mid d,\ k\mid e} k$. With $d=kd_0,e=ke_0$ the log ratio is unchanged. Use (4) on $d_0,e_0$, restricting the second to the prescribed band after fixing the first. The reciprocal sum including the gcd and the two $h$ weights is
$$
     \ll_\delta L^{2/3}(1+(sL)^{2/3})\sum_{k\mid\Delta}h(k)^2/k
     \ll_\delta L^{2/3}(1+(sL)^{2/3})h(\Delta)^{C}
$$
for an absolute $C$, by the Euler product. Summing over $b,b'$ proves a cost $O_{\eta,\delta}(s^{2/3}+L^{-2/3})R_B$. This completes (3), first sending $s$ to zero and then $\eta$ to zero. ∎

## Oscillation for every separated list

For fixed $s>0$, take a nonempty list $r_j\in[\delta,2]$ with pairwise distances at least $s$, with arbitrary signs $\sigma_j\in\{-1,1\}$ and length at most $8/\delta$. Put $G=g(L)$ and
$$
        P(a)=\sum_j \sigma_j\frac{g(Lr_j)}{G}\exp(ia\log r_j).
$$
Uniformly for all lists and all real $c$,
$$
 \int_J \exp\!\big(i c a+i G\operatorname{Re}(e^{ila}P(a))\big)da
                              =o(1).                                \tag{6}
$$

The exponential polynomials $P$ and their first two derivatives are uniformly bounded. For every sequence of lists and heights tending to infinity a subsequence has a limiting polynomial $\sum_j\sigma_j\exp(ia\log r_j^*)$ on $J$. This is nonzero as an analytic function by the Vandermonde determinant at the distinct frequencies. In particular the measure where $|P|\le 2\epsilon$ tends uniformly to zero in the successive limits $X\to\infty$, $\epsilon\downarrow0$. Otherwise take a convergent subsequence and use that the zero set of the limit has measure zero.

Partition $J$ into intervals of length $2\pi/l$ and a final remainder. Discard the remainder and intervals where $|P|<\epsilon$ at the left endpoint. For large $X$ each discarded full interval lies in $|P|\le2\epsilon$. On each remaining interval freeze $P$ at its left endpoint $a_0$. The second derivative of the phase divided by $Gl^2$ is
$$
                -\operatorname{Re}(e^{ila}P(a_0))+O(1/l)
$$
by the derivative bounds. Discard a fraction $O(\epsilon)$ of the interval where the absolute cosine of $la+\arg P(a_0)$ is less than $\epsilon$. On the boundedly many remaining pieces the absolute second derivative is at least $Gl^2\epsilon^2/2$. The second derivative test of van der Corput, summed over $O_J(l)$ intervals, costs $O_J(1/(\epsilon\sqrt G))$. This proves (6).

For the alternative phase $(\log p)^a$, write $P_0(a)=\sum_j\sigma_j r_j^a$. Along any subsequence with convergent lists the limiting $P_0$ is again nonzero by Vandermonde. Remove intervals of arbitrarily small total length about its finitely many zeros in $J$. On the remainder the second derivative of $ca+L^a P_0(a)$ has magnitude $\gg l^2 L^{\min J}$ along that subsequence. The same test proves uniform cancellation by compactness.

Expand (2). The diagonal costs $O_J(N_B)=o(R_B)$ by [the row counts](inert-ratios.md#sizes-of-the-populations), with $N_B=\sum_m|\mathcal C_m|$. On the off-diagonal the difference at each corner vanishes if that corner is clean, and otherwise equals the twist. List the inert primes in the four forms with the signs from the twist and conjugations. Every such prime exceeds $Z$ and their number is bounded by $8/\delta$. Outside (3)'s exceptional set, $r_j=\log p_j/L$ gives a separated nonempty list. The $U$ term has constant phase in $a$, and the $V$ term gives $c=VL\sum_j\sigma_j r_j$ in (6). The coefficients do not affect this saving. The total number of off-diagonal terms is $O_\delta(R_B)$. Apply (6) then (3) to prove (2). ∎

### Bounded periodic corrections

On the separated lists, under uniform $a\in J$, the vector $(\phi_{p_j}(a)\bmod 2\pi)_j$ is asymptotically uniform on its torus, uniformly over the lists of each given length. Indeed any fixed nonzero integral frequency vector gives (6) or its alternative with $c=0$, omitting the coordinates of frequency zero and using nonzero integer coefficients in place of the signs. The same proof works since the frequencies $\log r_j$ remain distinct. Apply trigonometric polynomial approximation, then upper and lower continuous approximation for Riemann integrable functions.

Take a trigonometric polynomial $Q$ with no constant term and $|Q|\le1$, of arbitrarily small mean absolute distance from $H$ on one period, for instance a Fejér mean. Every product of $Q$ and conjugate $Q$ in the off-diagonal integral expands into a fixed finite sum of terms of (6) or its alternative, now allowing arbitrary $c$. Each term still has a nonzero coefficient at every retained coordinate. The integrated error of replacing all $H$ factors by $Q$ is bounded by summing the individual absolute errors, unaffected by the outside phase $ca$. By the uniform distribution just proved these errors can be made arbitrarily small. This proves (2) for the periodic correction.

## The remaining variance

Write $T_B^F(a)$ for the centered variance in [the original test](inert-ratios.md#the-test-and-its-scale) with $F_a$ in place of the pure twist. Set
$$
 A_m=\sum_{b\in\mathcal C_m}K_{bm},\qquad
 A_B=\sum_m A_m,\qquad
 T_B^K=\sum_m\left|A_m-\frac{A_B}{N_B}|\mathcal C_m|\right|^2 .
$$
Then uniformly over the dyads and $U,V$,
$$
                \int_J |T_B^F(a)-T_B^K|\,da=o(R_B).                 \tag{7}
$$
Indeed, write $e_m$ for the inner sum in (2) with unit coefficients. Centering replaces this vector by $e_m-|\mathcal C_m|\sum_{m'}e_{m'}/N_B$. Its $\ell^2$ norm increases by at most a bounded factor by Cauchy and the bounds
$$
 \sum_m|\mathcal C_m|^2\ll_\delta R_B,\qquad
 \#\{m:\mathcal C_m\ne\varnothing\}\ll_\delta N_B^2/R_B
$$
from the row counts. Both centered row vectors have norm $O_\delta(\sqrt{R_B})$. Cauchy in $a$ and (2) prove (7).

Along a sequence with $o(X/L)$ clean triples, $T_B^K\gg_\delta R_B$ on all but $o(l)$ dyads. Indeed the fraction $A_B/N_B$ is bounded below, while on rows with $m$ clean the clean-pair fraction tends to zero outside $o(l)$ dyads by [uniqueness of the smooth part and the profile lower bounds](inert-ratios.md#almost-every-frequency). Cauchy over these rows gives the assertion. From any sequence of heights one can take a subsequence on which (7)'s normalized difference tends to zero for almost every fixed $a$ on all but $o(l)$ dyads. Apply (7) to the average of the normalized differences over the dyads, take a subsequence with summable integrals and use Markov over the dyads.

Thus all the terms with an inert occurrence can be removed from this row test at its natural scale. The estimate needed for the strict lower bound is still a saving for $T_B^K$ on a positive proportion of dyads, or sufficient control of the row sums on clean $m$. The proof uses the added phase in (1). For the pure twist, separated individual prime sizes can still have nearly equal signed sums.
