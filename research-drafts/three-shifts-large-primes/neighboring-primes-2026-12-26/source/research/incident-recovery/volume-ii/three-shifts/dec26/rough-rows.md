# Two readings of a multiplicative function on one rough row

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Clean pairs on prescribed profiles](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root) · [Four-corner criterion](prime-rectangles.md#the-criterion) · [Finite checks](check_rough_rows.py)

There is a test for the unrestricted lower bound with **no marked prime conditions**. It uses a long rough integer $m$ and two short ordinary integers $b,b'$ at the same $m$. The two tested values of $4b^2m^2-1$ have disjoint sets of prime factors above the sieve limit. No large-prime labels at $m$ enter the test. One may take any fixed arc of frequencies, however short, including an arbitrarily small neighborhood of the inert parity frequency.

## The variance

Let $I$ be the inert primes outside six in $\mathbb Q(\sqrt[3]2)$ and write $\rho_Z(n)$ for the indicator of avoidance through $Z$, $\rho$ for complete avoidance. Put
$$
 L=\log X,\qquad Z=X^\delta,\qquad X^{\delta/4}\le B\le X^{\delta/2},
$$
with $\delta>0$ sufficiently small and fixed and $B$ a power of two. For a positive integer $m$ with **no prime factor through $Z$**, take $\mathcal B_m$ to consist of all integers $b$ satisfying
$$
 B\le b<2B,\quad \rho(b)=1,\quad
 X<2bm+1\le2X,\quad bm\equiv1\pmod{54},\quad
                       \rho_Z(4b^2m^2-1)=1 .                        \tag{1}
$$
Use an empty set at other $m$. Thus $t=2bm+1$ and $b$ is precisely the part of $(t-1)/2$ supported through $Z$. In particular all tests defining the rows use only primes through $Z$.

For a real $\theta$ define the completely multiplicative function
$$
 F_\theta(n)=\exp(i\theta\Omega_I(n)),
 \qquad \Omega_I(n)=\sum_{r\in I}v_r(n).
$$
Use its actual mean on these rows and the associated variance sum
$$
 \begin{aligned}
 D_B&=\sum_m |\mathcal B_m|,\qquad
 c_B(\theta)=\frac1{D_B}\sum_m\sum_{b\in\mathcal B_m}
                          F_\theta(4b^2m^2-1),\\
 V_B(\theta)&=\sum_m\left|\sum_{b\in\mathcal B_m}
           \left(F_\theta(4b^2m^2-1)-c_B(\theta)\right)\right|^2.
 \end{aligned}                                                     \tag{2}
$$

**Theorem.** Fix a closed arc $J$ of positive length at most $2\pi$. Uniformly in the indicated dyads,
$$
         D_B\asymp_\delta X/L^2,\qquad
         V_B(\theta)\ll_\delta X B/L^3 .                            \tag{3}
$$
If the number of clean triples in the interval and progression is $o(X/L)$ along a sequence, then on all but $o(L)$ of these dyads
$$
                    \int_J V_B(\theta)\,d\theta
                                \gg_{\delta,J} X B/L^3.             \tag{4}
$$
The same holds with the integral replaced by the sum at any fixed $1+\lceil 3/\delta\rceil$ frequencies distinct modulo $2\pi$, with a constant depending on them. In particular it would suffice for the unrestricted lower bound to prove $o(XB/L^3)$ for the integral on any fixed positive proportion of the dyads.

In the expansion of (2) the diagonal costs $O_\delta(X/L^2)$, negligible here. For $b\ne b'$ in the same row the two quadratic values cannot have a common prime $r>Z$. Indeed $r\nmid 2m$, so $r$ would divide $b-b'$ or $b+b'$, both nonzero with absolute value $<4B<Z$. Even the four affine factors $2bm\pm1,2b'm\pm1$ have pairwise disjoint prime divisors above $Z$. All four are units at the primes dividing $m$.

## How often a row and the two neighbors are clean

We need the following three counts. The last two are separate lower bounds.
$$
 \begin{aligned}
 D_B&\ll_\delta X/L^2,\\
 E_B:=\sum_m\rho(m)|\mathcal B_m|&\gg_\delta X/L^2,\\
 A_B:=\sum_m\sum_{b\in\mathcal B_m}\rho(4b^2m^2-1)&\gg_\delta X/L^2 .
 \end{aligned}                                                     \tag{5}
$$
First, for a fixed eligible $m$, sieve $b$ on its dyad against the three roots $0,\pm(2m)^{-1}$ at each inert prime through $B^{1/100}$. They are distinct and $m$ is a unit by roughness. An upper sieve at level $B^{1/3}$ gives
$$
                           |\mathcal B_m|\ll_\delta B/L .            \tag{6}
$$
Also $m\asymp X/B$ and there are $O_\delta(X/(B L))$ such rough integers by an ordinary upper sieve. This proves the first bound of (5) and the upper bound on $V_B$.

For the other two use the [quantitative profile inequality (2)](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root) on $(t-i)/(3-i)$, $i=0,1,2$. Choose its $\eta,\kappa$ first and then $\delta$ sufficiently small. Its weight $H$ is $\asymp_\delta X/L$ and its error is smaller than every logarithmic power of $X$ relative to $X$. It gives both clean sites of any prescribed pair, with all three sieved through $Z$, on the exact profiles with product at most $X^\kappa$. We may drop its extra large-prime requirement.

Here is the needed dyadic lower bound on the profile mass. In the [profile law](../sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites), a prime $r>3$ outside $I$ hits the middle site with valuation $a\ge1$ with probability $(1-1/r)r^{-a}$. Thus for any clean $b\in[B,2B)$ coprime to six the probability of exactly this middle part is
$$
      \frac1b\prod_{3<r\le Z,\ r\notin I}(1-1/r)\asymp_\delta b^{-1} L^{-2/3}.
$$
The clean dyad count in the unit classes modulo six is $\gg_\delta B L^{-1/3}$ by the [one-site mean](../../Arithmetic-Records.tex#L649-L680). Conditional on this middle part, the expected log of the product of the other two parts is $O(\delta L)$. Indeed at each prime not dividing $b$ the hit probabilities on the two other sites are inflated by $1/(1-1/r)$, and at primes dividing $b$ they vanish. The bound follows by summing $O((\log r)/r)$. Since $\log b\le\delta L$, Markov retains at least half the mass at product at most $X^\kappa$. Consequently the profiles in this dyad have retained mass $\gg_\delta1/L$.

Use the profile inequality with the middle site in the clean pair to obtain $E_B$, and with the two outer sites as the clean pair to obtain $A_B$. Every counted parameter has a unique representation (1), since $2B<Z$ and $m$ is rough. This proves (5).

## From a missing atom to a whole arc

For each dyad write $s(b,m)=\Omega_I(4b^2m^2-1)$. By (1) it lies between zero and $K=\lceil3/\delta\rceil$ for large $X$. Form the two probability polynomials
$$
   U_B(z)=\frac1{D_B}\sum_m\sum_{b\in\mathcal B_m} z^{s(b,m)},
   \qquad
   W_B(z)=\frac1{E_B}\sum_m\rho(m)\sum_{b\in\mathcal B_m} z^{s(b,m)}.
$$
At zero use the polynomial convention. By (5), $U_B(0)=A_B/D_B\gg_\delta1$. Under failure,
$$
                      \sum_B E_B W_B(0)=o(X/L),
$$
because these parameters are clean triples and the dyads do not overlap. By the lower bound for $E_B$, $W_B(0)=o(1)$ uniformly outside $o(L)$ dyads, by Markov with a threshold tending slowly to zero.

For polynomials $P$ of degree at most $K$, $|P(0)|^2\ll_{K,J}\int_J |P(e^{i\theta})|^2\,d\theta$. Indeed the integral defines a positive definite quadratic form on the coefficients by the finite root bound. The same holds for the discrete version by interpolation. Apply this to $W_B-U_B$. At each frequency Cauchy gives
$$
 E_B^2\left|W_B(e^{i\theta})-U_B(e^{i\theta})\right|^2
           \le \#\{m:\mathcal B_m\ne\varnothing\}\ V_B(\theta)
           \ll_\delta \frac X{B L} V_B(\theta).
$$
Use (5) once more to obtain (4). ∎

In particular the missing estimate concerns concentration over ordinary rough $m$ of the mean of a single multiplicative phase on a quadratic polynomial. It does not involve a full clean condition at $m$, any primality test on $2bm+1$ or an estimate uniform in growing walk lengths. A fixed inert parity frequency alone does not recover the missing atom by interpolation. Disjoint prime factors of the four values give no independence statement for their actual Frobenius labels.
