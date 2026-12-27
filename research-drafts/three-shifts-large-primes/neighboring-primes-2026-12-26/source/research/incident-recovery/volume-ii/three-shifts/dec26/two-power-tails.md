# Complete large-prime tests on two sites after sieving both to fixed powers

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The smooth approximation](smooth-atom.md) · [The pair graph](pair-transfer.md#the-comparison) · [The third graph](third-centers.md#centering-an-arbitrary-test) · [Three subpower sieves](sifted-tails.md) · [Checks](check_power_tails.py)

At two sites impose avoidance of inert primes up to **any fixed powers**, possibly complete avoidance. Even at this density the entire parts above $X^\eta$ on both sites admit arbitrary separate bounded tests of the prime names and their powers. At the third site one can retain all the inert hit indicators through the subpower limit of the third graph. There is also a uniform version conditioning the first test on almost the whole second integer.

## Statement

Let $X<t\le 2X$, $t\equiv3\bmod108$, and let $w,v,u$ be any permutation of $t,t-1,t-2$. Use $I,\rho_z,V_j,L,Y$ from [the two-site theorem](sifted-tails.md#statement), $B=L^D$ with $D$ the fixed exponent from [the third graph](third-centers.md#centering-an-arbitrary-test). Write
$$
  V=V_1,\qquad \mathfrak S=\prod_{p\in I}\frac{1-3/p}{(1-1/p)^3},
  \qquad R_\eta(n)=\prod_{p>X^\eta}p^{v_p(n)}.
$$
Fix $0<\eta<1$. Allow $z_w,z_v\ge X^\eta$ and $B\le Z\le Y$. There is no restriction on the two upper cutoffs, so one may take either to be $3X$. Use the rows
$$
             \mathcal P=\{t:\rho_{z_w}(w)\rho_{z_v}(v)\rho_Z(u)=1\}.
$$
For $s=w,v$ and $|A_s|\le1$ put
$$
 f_s(n)=\rho_{z_s}(n)A_s(R_\eta(n)),\quad
 \bar f_s=X^{-1}\sum_{X<n\le2X}f_s(n),\qquad
 d_s=X^{-1}\sum_{X<n\le2X}\rho_{z_s}(n).
$$
These are ordinary one-integer means with the mask retained. We have $d_s\asymp_\eta V(X)$ by the clean mean below and the upper sieve above. Different exponents for the masks and the large-prime tests are permitted by choosing their minimum as $\eta$.

Let $\mathcal H$ be the vector of inert hits on $u$ in $(Z,Y]$, and let $\mathcal H_0$ have independent hits of probabilities $1/p$ there. For every $|H|\le1$, uniformly over all the cutoffs and tests,
$$
 \sum_{t\in\mathcal P} A_w(R_\eta(w)) A_v(R_\eta(v)) H(\mathcal H)
   =\frac{X}{108}\mathfrak S V(Z)\bar f_w\bar f_v\,\mathbb E H(\mathcal H_0)
                        +o_\eta(X V(X)^2 V(Z)).                     \tag{1}
$$
Here and in error terms $\eta$ is fixed during the height limit. No convergence is assumed of the individual test means.

Delete all occurrences of the candidate primes of both comparison graphs from $v$ to obtain $v_\circ$. There is the stronger conditional assertion
$$
 \mathbb E_{\mathcal P}
    \left|\mathbb E_{\mathcal P}
       [A_w(R_\eta(w)) H(\mathcal H)\mid v_\circ]
                -(\bar f_w/d_w)\,\mathbb E H(\mathcal H_0)\right|
                  =o_\eta(1).                                      \tag{2}
$$
Uniformity permits one pair of tests per height and cutoffs. It does not permit choosing the tests after seeing $v_\circ$. The third site in (1) and (2) still has a subpower cutoff.

## Smooth inversion with arbitrary large-prime coefficients

Write $T=\exp(L^{.1})$ as in [the pair graph](pair-transfer.md#the-comparison). On integers with no inert prime through $T$ write the desired test as a function of the inert primes in $(T,X^\eta]$ and the whole part $R_\eta$. Fold the mask above $X^\eta$ into a bounded function $A$ of that part. For $e$ composed of primes above $X^\eta$ put
$$
           c(e)=\sum_{l\mid e}\mu(e/l)A(l).
$$
Let $d$ vary over squarefree inert products in $(T,X^\eta]$, meaning all their prime factors are in that interval. Both indices include one. With $G_a$ from [the smooth theorem](smooth-atom.md#a-general-approximation-theorem) and $a>0$ sufficiently small compared with $\eta$, define
$$
 P(n)=\rho_T(n)\sum_{de\mid n}
           \mu(d)c(e)G_a(\log(de)/L),\qquad E(n)=|P(n)-f(n)|.
$$
Without $G_a$ this is $f(n)$ by inversion. Its index $de$ is uniquely split and the coefficients cost at most $\tau(de)$. The approximant may include allowed primes above $X^\eta$ by [the extension of the pair comparison](pair-partitions.md#divisor-weights-on-a-clean-integer). Write $m_P$ for its signed reciprocal sum excluding $\rho_T$.

Here are the error estimates needed for multiplying by the other factors. Allow intervals at any fixed comparable height, including endpoints shifted by bounded amounts. In the notation of [the clean-pair proof](pair-asymptotic.md#approximating-the-clean-test), take the nonnegative third upper polynomial $U_b$ at level $B^s$, with fixed sufficiently large $s$. For $Q=1$ or $\rho_T$ or $\rho_{X^\eta}$ at the opposite site, put $v_Q=1,V(T),V(X^\eta)$ respectively. Then
$$
 \begin{split}
 \sum_t E(w)Q(v)U_b(u)&\ll_\eta a^{1/3} X V(X)v_Q V(B),\\
 \sum_n E(n)&\ll_\eta a^{1/3}X V(X),\\
 V(T)m_P&=\bar f+O_\eta(a^{1/3}V(X))+o_{X;a,\eta}(V(X)).
 \end{split}                                                       \tag{3}
$$
Use sufficiently large $X$ depending on $a,\eta,s$. The constants in the first estimate may be taken uniform for fixed sufficiently large $s$ in this order of limits. The same estimates hold with the first two sites interchanged.

**Proof.** Work where $\rho_T=1$. Group the difference $P-f$ using $G_a-1$ and the first $r$ distinct inert prime factors through $X^a$, as in [the finite differences](smooth-atom.md#only-a-short-interval-of-primes-can-still-branch). Use the size parameters $s_1,v_1$ there, with missing entries capped at $a$, now allowing the *entire* list of small inert primes to be empty. For each fixed $e$ the finite difference acts only on $d$. A nonzero group forces $de>X^{1-2a}$ for at least one selection. Hence no allowed prime in $(X^{3a},X^\eta]$ can divide $n$, and all the inert primes in this interval are forced into that selection outside the differencing variables. The sum of the absolute coefficients over $e\mid R_\eta(n)$ is $O_\eta(1)$. Consequently
$$
           E(n)\ll_{\eta,r} (s_1/a)(v_1/a)^{r-1}
                       2^{\#\{q\in I:q\mid n,\ X^{v_1}<q\le X^{3a}\}}.
$$
There is no inert factor through $X^{s_1}$. If no difference is taken, $G_a-1$ itself vanishes on the initial interval, as required.

Apply [the positive short divisor bound and upper sieve](smooth-atom.md#paying-for-all-sites-at-once) at this error site. Take the fixed upper exponent $c$ there smaller than $\eta$, and $3a<c$. On the neighbor impose the exclusions of $Q$ up to the smaller of its own limit and $X^c$, a loss of at most a fixed factor relative to $v_Q$. At the third site include $U_b$, as follows. For a prescribed short divisor $l$ from that positive bound, all its primes exceed $T$ if one restricts the count of branching primes to the actual inert factors above $T$. In particular $(l,\prod_{p\le B}p)=1$. First enforce all exclusions at $w,v$ through $B$ exactly. Take an upper sieve at the remaining primes, with the nonnegative $U_b$ left in place. Expand the upper sieve and $U_b$ for counting, retaining the signs in the length terms. The exact small mask through $B$ can be expanded by Bonferroni to arbitrary log accuracy, with support $B^{O_A(\log L)}=X^{o(1)}$. For each fixed progression after the other two expansions, either it violates the small mask or the remaining small exclusions are on coprime moduli. In the latter case the factorial bound is uniform there. The absolute reciprocal sum of the other expansions costs only log powers and the combined rounding per $l$ is at most $X^{1/4+o(1)}$ using upper sieve level $X^{1/4}$. The short positive index can be kept below $X^{1/4}$ by choosing the integer in (4) of the smooth proof greater than eight. Thus all rounding errors are absorbed.

At each inert prime through $B$ with $j$ endpoint exclusions, the extra root at $u$ has conditional probability $1/(p-j)$. The upper polynomial has mean $\ll V(B)$ under this product law by the same bandwise factorial estimate as [in the pair proof](pair-asymptotic.md#approximating-the-clean-test), since $0\le j\le2$. The other local products are exactly those bounded in (5) of the smooth proof, with the additional factor $O_\eta(v_Q)$. The same geometric sums give the first inequality of (3). Omitting both other sites proves the second. Finally expand the subpower mask at $T$ to arbitrary log accuracy and count each polynomial index through $X^{1-a}$ by CRT. Its primes exceed $T$, so this gives $V(T)m_P$ up to $O_{A,a,\eta}(L^{-A})$ in the ordinary average. The Bonferroni remainder against a divisor power is bounded by Cauchy and the next factorial moment as in [the profile truncation](joint-remainder.md#reducing-profiles-to-congruences). Subtract the second estimate to conclude. ∎


## Transferring the two endpoints

First set $Z=B$ and omit $H$. Use a fixed smooth compactly supported weight as in [the proof with the pair coin](pair-asymptotic.md#reversing-the-comparison-on-the-error), writing $\mathcal S$ for the weighted progression sum including that coin. Replace the third mask by $U_b$. The error before replacing either endpoint is bounded by the sum of $U_b-L_b$ against $\rho_{X^\eta}(w)\rho_{X^\eta}(v)$, since the original readings are bounded. This costs
$$
                 O_\eta(e^{-c s}X V(X)^2 V(B))+o(X V(X)^2 V(B)).
$$
Indeed the same argument with an upper sieve on the endpoints as in (3) applies, now with the nonnegative difference $U_b-L_b$ and no error divisor. At the primes through $B$ there are two endpoint exclusions, and the reciprocal mean of the difference at density $1/(p-2)$ has the stated exponential saving by [the two bounding polynomials](pair-asymptotic.md#approximating-the-clean-test).

For an arbitrary $|g|\le1$ invariant under the pair candidate primes use first $f_w(w)$ and $\rho_{z_v}(v)g(v)$. By (3) we may replace $f_w$ by $P_w$ with error $O_\eta(a^{1/3}XV(X)^2 V(B))$. The [pair comparison (1)–(2)](pair-transfer.md#the-comparison) now replaces $P_w$ by $m_{P_w}\rho_T$ with arbitrary log saving. Its short third modulus bound applies since $s,D$ are fixed. The fixed progression can go inside the opposite invariant test. This gives
$$
 \mathcal S(f_w(w)\rho_{z_v}(v)g(v)U_b(u))
 = m_{P_w}\mathcal S(\rho_T(w)\rho_{z_v}(v)g(v)U_b(u))
          +O_\eta(a^{1/3}XV(X)^2V(B))+O_A(XL^{-A}).                \tag{4}
$$
The constants in arbitrary-log errors may depend on the fixed parameters and the smooth weight. Apply the same formula to $A_w=1$. By (3) the difference of the two multipliers after multiplying the latter by $\bar f_w/d_w$ is $O_\eta(a^{1/3}V(X)/V(T))+o_{X;a,\eta}(V(X)/V(T))$. The remaining absolute sum is $\ll_\eta XV(T)V(X)V(B)$ by the nonnegative upper sieve used in (3). This proves conditional centering before coin removal.

For the product mean take $g=A_v(R_\eta(v))$. After (4) apply (3) with the opposite mask $\rho_T$ and use the comparison in reverse to replace $f_v$ by $m_{P_v}\rho_T$. Indeed $|m_{P_w}|\ll_\eta V(X)/V(T)$ pays for the larger allowed error. The [small-mask main term](pair-asymptotic.md#main-term) for the two $\rho_T$ and $U_b$, divided by $XV(T)^2V(B)/108$, is
$$
           \bigl(\mathfrak S+O(e^{-c s})+o(1)\bigr)\int\Psi .
$$
Use (3) for the two multipliers.

The coin can be dropped on the original population since imposing both endpoint inert exclusions just through $X^{\min(\eta,.01)}$ and the third through $B$ gives the same upper bound for lost rows as [the clean-pair coin calculation](pair-transfer.md#the-cost-of-the-coins), up to a constant depending on $\eta$. To see this directly, outside a negligible factorial tail prescribe the candidate hits of total product at most $X^{.01}$, exclude both endpoint roots at the other candidate primes, and use the bounded-dimension upper sieve at level $X^{1/3}$ including the stated masks. One may reduce $.01$ to a smaller absolute constant for the fixed dimension. The resulting bound is $O_\eta(XV(X)^2V(B))$ times the independent probability of those candidate hits. The independent mean of the lost coin tends to zero. Boundary intervals of fixed relative length $\epsilon$ cost $O_\eta(\epsilon XV(X)^2 V(B))$ in upper limit by the same sieve without candidate prescriptions. Thus smooth approximation works for all the original signed tests. Take the height limit first, then $a\downarrow0$, $s\to\infty$ and finally the boundary width to zero. This proves (1) at $B$ without $H$ and the following additional estimate,
$$
 \sum_{t\in\mathcal P(B)}
     (A_w(R_\eta(w))-\bar f_w/d_w)\,g(v)=o_\eta(XV(X)^2V(B)).       \tag{5}
$$

## Restoring the actual third mask

Use [the centered third graph (3)](third-centers.md#centering-an-arbitrary-test) with the two endpoint readings including their masks, and at $u$ use $H$ times the no-hit flag on $(B,Z]$. The independent third mean is $V(Z)\mathbb E H(\mathcal H_0)/V(B)$. The graph error $O(XL^{-4})$ is negligible at the required scale. The third coin may be removed with error $o_\eta(XV(X)^2 V(Z))$ on the original population and the analogous bound at $B$ before multiplying by $V(Z)/V(B)$. Indeed the same [third-coin calculation](third-centers.md#the-sharp-cutoff-and-the-joint-laws) works with the endpoint masks truncated at $X^{\min(\eta,c)}$ for sufficiently small absolute $c>0$, as above. All endpoint readings are invariant at the graph primes.

Substitution of the product mean at $B$ proves (1). For (2) take $g(v)$ to be any test of $v_\circ$, which is invariant under both sets of candidates. Apply the third graph separately with $A_w,H$ and with both equal to one, retaining $g$ in both cases. Use (5) at $B$ and divide by the positive asymptotic for $|\mathcal P|$ in (1). Taking the supremum over $g$ gives (2). ∎

## What this measures on the integers

At fixed $0<h<1$ take $z_w=z_v=X^h$, and test the two entire inert lists above $h$. The one-integer calculation in [the projection theorem](inert-projection.md#the-one-site-conditional-expectation) and (1) give independent copies of the normalized laws $\nu_h$ in the limit. In particular each of the pair capacities used in [the packing problem](inert-packing.md#the-minimum-is-a-packing-problem) has an actual two-site counterpart with the third site sieved through $Y$. The assertion even allows prime names and powers at the first two sites, in the separate-test sense of (1). It gives no simultaneous disintegration given both large parts.

More explicitly, put $r_X=C_* V(X)/V(Y)$ as in [the centered atom](joint-remainder.md#the-exact-atom). Under the actual law on $\mathcal A_Y$, at a site record $O$ if it is clean and otherwise the logarithmic size of its least inert prime. For a fixed interval $J\subset[h,1]$ or the singleton $\{O\}$ let $m(J)$ be respectively the mass from (3) of [the packing note](inert-packing.md#a-positive-certificate-at-115) or one. Then on any two distinct sites
$$
             \Pr_{\mathcal A_Y}(J_1,J_2)
                    =(m(J_1)m(J_2)+o_h(1))r_X^2 .                   \tag{6}
$$
Indeed these tests automatically impose the endpoint masks up to $X^h$ apart from a possible equality at the fixed lower endpoint, whose prime has negligible density. Under the single-integer law the mass of $O$ is $(C_*+o(1))V(X)$, and all the indicated interval masses are in the ratios $m(J)$ to that mass by (1) of [the list law](inert-localization.md#the-experiment-and-the-theorem). The probability of a least inert prime beyond $X$ in the ordinary interval is $O(1/L)$, negligible on the one-site scale. Equation (1) divided by $|\mathcal A_Y|$ now gives (6).

The two power cutoffs here may both go all the way to complete avoidance. A third power cutoff or a third simultaneous arbitrary large-prime reading is still missing.
