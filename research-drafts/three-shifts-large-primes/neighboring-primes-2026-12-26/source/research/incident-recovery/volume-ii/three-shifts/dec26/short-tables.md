# One unrestricted tail against two short divisor tests

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

An arbitrary complete large-prime part can be read together with two divisor prescriptions on the other sites. Their **combined** product may reach $X^{1/2-\epsilon}$. The [stronger form](#joint-inert-profiles-arbitrary-short-tables-and-absolute-variation) allows the two prescriptions to be selected jointly after seeing every small inert hit at all three sites.

Use $\mathcal A_y,w,v,u,L,Y$ from [the two-site theorem](sifted-tails.md#statement), and write $v=w+k,u=w+c$ with $k,c,c-k$ nonzero of absolute value at most two. Fix $\eta,\epsilon>0$. Choose $D,E\ge1$ with $DE\le X^{1/2-\epsilon}$, and let
$$
 P(v)=\sum_{d\mid v,\ d\le D} c_d,\qquad Q(u)=\sum_{e\mid u,\ e\le E} b_e,
 \qquad m_P=\sum_d c_d/d,\quad m_Q=\sum_e b_e/e.
$$
The coefficients are bounded by a fixed divisor power and vanish unless every prime factor of their index is greater than $X^\eta$. Allow the index one. Write $w=t-i$. Let $\mathcal M$ consist of the split primes $a\equiv1\bmod108$ with $\exp(L^{.1})<a\le\exp(L^{.2})$. Suppose $|F|\le1$ and $F(am)=F(m)$ for primes $a\in\mathcal M$. Then uniformly for $1\le y\le Y$ and these weights,
$$
     \mathbb E_y F(w)P(v)Q(u)=\mathbb E_y F(w)\,m_Pm_Q+o(1).        \tag{1}
$$
An arbitrary bounded test of the whole part of $w$ above $X^\eta$ is allowed as $F$. With (1) of [the two-site theorem](sifted-tails.md#statement), its factor in (1) can be replaced by the ordinary mean.

## Deleting one prime

By counting prime multiplicities greater than $X^\eta$, both divisor polynomials and their reciprocal sums are bounded in terms of $\eta$ and the coefficient exponent. The reciprocal bound follows from $\prod_{X^\eta<p\le 2X}(1-1/p)^{-1}\ll_\eta1$. The common divisor $(d,e)>1$ is impossible in an actual prescription since $v-u=k-c$ is small. Define
$$
   M_0=\sum_{(d,e)=1}c_db_e/(de),\qquad
   K_a(m)=P(am+k)Q(am+c)-M_0.
$$
The difference between $M_0$ and $m_Pm_Q$ is $O(X^{-\eta})$ with a constant depending on the fixed parameters. Indeed the weighted reciprocal mass of indices divisible by any one prime $q>X^\eta$ is $O(1/q)$, by dividing off one occurrence of $q$, and $\sum_{q>X^\eta}q^{-2}\ll X^{-\eta}$.

The no-hit event for $\mathcal M$ has relative measure $o(1)$ on $\mathcal A_y$. The joint upper sieve at level $X^{1/3}$, keeping all three inert masks and adding the one extra root at each split candidate, bounds its count by
$$
   \ll X V_3(y)\prod_{a\in\mathcal M}(1-1/a)=o(XV_3(y)).
$$
Here all sieve primes are subpower and the candidate reciprocal sum tends to infinity by the prime theorem in the fixed splitting field with $\zeta_{108}$ adjoined. Rows with some squared candidate divisor cost $O(X/\min\mathcal M+\sqrt X)=o(X/L)$. These estimates permit deleting one candidate with reciprocal multiplicity. On writing $w=am$, the marked sum for the centered product is exactly
$$
 \sum_{a\in\mathcal M}\sum_{m:\,am\in I_w}
    \frac{F(m)\rho_y(m)\mathbf1_{m\equiv w_0\bmod108}}{1+\omega_{\mathcal M}(m)}
    \rho_y(am+k)\rho_y(am+c)K_a(m),                              \tag{1a}
$$
up to $o(XV_3(y))$, where $I_w=(X-i,2X-i]$ and $w_0=3-i$. The failure at repeated marks costs only their count since both the original and the marked weights are bounded and $\sum_{a\mid w,a\in\mathcal M}(1+\omega_{\mathcal M}(w/a))^{-1}\le1$. The inert mask on $w$, the progression, and $F$ all remain unchanged after removing a candidate prime.

## Squaring and retaining the two short levels

Split $a$ into dyads of size $N$ and put $T=X/N$. The coefficient preceding the two neighbor masks in (1a) is a bounded function of $m$ alone. Apply Cauchy in $m\in[T/3,3T]$. The diagonal sum for a dyad is $O(NT)$, since both $K_a(m)$ and the masks are bounded.

For any distinct candidate primes $a,a'$ in the dyad consider the product of the four neighbor masks after squaring. At each inert prime $p\le y$ the forbidden residues of $m$ form a union of at most four classes. Approximate their joint exclusion by Bonferroni through $J=\lceil C_A\log L\rceil$ hits. The next factorial moment bounds the absolute error summed over the intersected intervals in $m$ by $O_A(TL^{-A})$. The reciprocal main term of this moment is at most $T(O(\log L))^{J+1}/(J+1)!$. The total CRT rounding cost is at most $(4Y)^{J+1}=X^{o(1)}$ since $(\log L)\log Y=o(L)$. Increasing $C_A$ proves the assertion, also after multiplying by the bounded product of the two centered polynomials. Every modulus $B$ in the approximation is coprime to every long divisor. Its root assignments have total absolute reciprocal weight bounded by $\prod_{p\le y}(1+4/p)\ll L^4$. Their total number is $X^{o(1)}$.

For fixed $B$, root assignment, and admissible tuples $(d,e),(d',e')$, expand the product of the centered prescriptions in $K_a(m)\overline{K_{a'}(m)}$. Each tuple has modulus $de$ or $d'e'$, respectively, and fixes one class. If $(de,d'e')=1$, the four CRT length terms cancel exactly. If a prime $q$ divides both moduli, simultaneous prescriptions would force
$$
                   a' h-a h'\equiv0\pmod q,
                   \qquad h,h'\in\{k,c\}.
$$
The left side is a nonzero integer of size $X^{o(1)}$, since $a,a'$ are distinct primes greater than two and $|h|,|h'|\le2$. It is smaller than $q$. Thus the double hit is impossible. The three remaining length terms have absolute total at most $3T/(B de d'e')$. Their total after summing over shared rough primes is $O(T L^4 X^{-\eta})$, by the same reciprocal bound as for $M_0$.

For the rounding errors, each term costs at most one per residue class. The number of divisor pairs and their weights cost at most $(DE)^2 X^{o(1)}$ across both tuples. Including the small-mask expansion gives at most $X^{1-2\epsilon+o(1)}$ rounding cost, which is $O_A(TL^{-A})$ because $T=X^{1-o(1)}$. Thus each off-diagonal term in the square is $O_A(TL^{-A})$. The dyadic contribution to (1a) is at most
$$
                 O_A\big(X(N^{-1/2}+L^{-A/2})\big).
$$
There are $O(L)$ dyads and $N\gg\exp(L^{.1})$, so (1a) is smaller than an arbitrary fixed log power times $X$. Its deletion error is relative $o(1)$. Dividing by $|\mathcal A_y|\asymp XV_3(y)$ proves (1).

## Band consequence

Write $k$ now for the band parameter, independently of the earlier shift notation. In [the band test](band-survival.md#the-two-intervals) let $b=(1-\delta/4)/k$ be the upper exponent of an individual mark. In the range $y\le Z_*=X^{\exp(-C\sqrt{\log L})}$, a uniform product asymptotic for the band moment follows when $(r_{(1)}+r_{(2)})b<1/2$. Choose the largest moment as $F$, and take the two smaller moments as the divisor polynomials. Their cutoffs are $X^{r_{(1)}b}$ and $X^{r_{(2)}b}$, while the largest is unrestricted by the comparison. On an individual site the full moment has the ordinary limiting mean (and the actual one-site masked mean) by CRT as in [the two-site theorem](sifted-tails.md#statement).

For even $k$, this includes equality $r_{(1)}+r_{(2)}=k/2$, since then $(r_{(1)}+r_{(2)})b=1/2-\delta/8$. For example $k=4$ and $(r_0,r_1,r_2)=(4,1,1)$ falls beyond ordinary CRT for the three divisor prescriptions and is outside the strict second range of [the mixed estimate](band-mixed.md#two-counts-at-one-sieve-step). This proves the uniform moment comparison at every lower cutoff and hence its signed interval version. Absolute variation takes a further argument, given next.

## Joint inert profiles, arbitrary short tables, and absolute variation

Keep $Y$ as in [the two-site theorem](sifted-tails.md#statement). In this section $Y$ denotes that subpower bound, including in the band application unless a fixed power of $X$ is explicitly indicated. Let $\mathcal T(t)$ record the three hit indicators at each inert prime through $Y$, and let $\mathcal D$ be any set of coprime pairs $(d,e)$ with $de\le X^{1/2-\epsilon}$ and every prime factor greater than $X^\eta$. Set $Z_{d,e}(t)=\mathbf1_{d\mid v,e\mid u}-(de)^{-1}$. The preceding deletion admits the stronger uniform conclusion
$$
 \frac{1}{|\mathcal A_y|}\sum_{t\in\mathcal A_y}F(w)
   \sum_{(d,e)\in\mathcal D}B_{d,e}(\mathcal T(t))Z_{d,e}(t)=o(1)      \tag{2}
$$
for every bounded table $|B_{d,e}(T)|\le1$. By choosing the phase separately for each $(d,e),T$, this says that the sum of the absolute discrepancies
$$
 \left|\mathbb E_y F(w)\mathbf1_{\mathcal T=T}\mathbf1_{d\mid v,e\mid u}
       -\frac1{de}\mathbb E_y F(w)\mathbf1_{\mathcal T=T}\right|
$$
is $o(1)$. No bound on the number of possible profile values is needed. Tables can also carry a fixed divisor-power bound because the indices are rough.

Write $D_X=X/108$ and $H_{d,e}(y)=\sum_{t\in\mathcal A_y}F(w)Z_{d,e}(t)/(D_XV_3(y))$. Then
$$
  \sum_{p\le Y,\,p\in I}\sum_{(d,e)\in\mathcal D}
          |H_{d,e}(p-)-H_{d,e}(p)|=o(1).                           \tag{3}
$$
Here $F$ is kept fixed across the sieve steps. In particular the comparison uses signed phases that may depend on the sieve step and both divisor indices.

### The marked estimate for arbitrary tables

First allow $|B_{d,e}(T)|\le L^{C_1}$ and put no masks outside the table. Delete a prime $a\in\mathcal M$ from $w$ as above. The inert record of $w=am$ equals that of $m$ because $a$ is split. After deletion the inner function at $a,m$ is the table sum over $(d,e)$ of the corresponding centered prescriptions, with profile at $m,am+k,am+c$. The reciprocal multiplicity, progression and $F(m)$ depend on $m$ alone and are bounded. For each $t$, even before imposing any mask,
$$
                  \sum_{(d,e)\in\mathcal D}|Z_{d,e}(t)|\ll_\eta1.  \tag{4}
$$
This follows from the bounded number of actual rough divisors and the bounded reciprocal Euler product, as above. The diagonal in the squared sum on a dyad $a\asymp N$, $m\asymp T_0=X/N$, is therefore $O(NT_0L^{2C_1})$.

Fix two distinct primes $a,a'$ on this dyad. The squared term is a function of the inert readings at the five forms $m,am+k,am+c,a'm+k,a'm+c$. At each inert prime there are at most five residue classes with some nonzero reading, and a class fixes the full vector there. For a fixed $m$, view the squared term as a function of an abstract profile, with all actual long-divisor indicators kept fixed. It is bounded by $O_\eta(L^{2C_1})$ for every profile by (4). Expand it by subset Möbius inversion on the set of primes with nonzero vectors. Extend the table by zero on any unspecified profile. A coefficient for a chosen set of primes is the alternating sum over subsets of that set, setting all other readings to zero. Truncate after $J=\lceil C_A\log L\rceil$ selected primes. This is exact if the actual number $H$ of nonzero prime vectors is at most $J$. Otherwise the pointwise error is bounded by
$$
 O_\eta(L^{2C_1})\left(1+\sum_{j=0}^J2^j\binom Hj\right)
       \le O_\eta(L^{2C_1})(1+3^{J+1})\binom H{J+1}.
$$
For the inequality, first choose $J+1$ hits and then the smaller subset of hits. CRT and at most five assigned classes per prime bound the sum of the last factorial moment by
$$
 T_0\frac{(O(\log L))^{J+1}}{(J+1)!}+(5Y)^{J+1}.
$$
The first term absorbs the prefactor and gives arbitrary log saving on taking $C_A$ large. The rounding term is $X^{o(1)}$ since $(\log L)\log Y=o(L)$, whereas $T_0=X^{1-o(1)}$. Thus the approximation error is $O_A(T_0L^{-A})$. Taking the profile expansion before summing the long-index rounding errors is essential here, since the boundedness (4) controls the *whole* squared term.

Expand the long-index sums in the truncated expression. At a fixed choice of small prime vectors, the alternating table coefficient depends only on those vectors and the two long tuples. Its magnitude is at most $O_\eta(2^J L^{2C_1})$. The small data prescribe a class modulo an inert squarefree $B$, coprime to the rough indices. There are $X^{o(1)}$ such data, and their sum of reciprocal moduli with root assignments is at most $\prod_{p\le Y}(1+5/p)\ll L^5$ before the coefficient. For $(de,d'e')=1$ the four length terms of the centered expansion cancel by CRT. If a rough prime is shared, the double divisibility is impossible since it would require $q\mid a'h-ah'$ for nonzero $h,h'\in\{k,c\}$, and this integer is nonzero of size $X^{o(1)}<q$. The other length terms contribute at most $3T_0/(Bde d'e')$. Their summed reciprocal weight over overlapping tuples costs $O_\eta(\sum_{q>X^\eta}q^{-2})\ll_\eta X^{-\eta}$ by dividing off one occurrence of the specified rough prime in each tuple, as in the basic proof. Each tuple count is $X^{1/2-\epsilon+o(1)}$, by grouping by $de$. Hence including the small data the total CRT rounding cost is $X^{1-2\epsilon+o(1)}$. Both costs are $O_A(T_0L^{-A})$ for fixed $A$. Cauchy and summation over the dyads now give a marked sum $O_A(XL^{-A})$ for all $A$, even with the log-power table bound.

### Removing the mark and deriving (3)

For (2) include the no-hit-through-$y$ flag in the table. The upper sieve with the candidate root added bounds rows with no candidate divisor by $O(XV_3(y)W_{\mathcal M})$, where $W_{\mathcal M}=\prod_{a\in\mathcal M}(1-1/a)\ll L^{-c_0}$ for some $c_0>0$. All sieve primes are subpower, the inert primes are disjoint from candidates, and the survival factor bound follows from the fixed-field prime theorem in the candidate band. Squared marks are negligible as in the basic proof. This proves (2) after division by $|\mathcal A_y|$.

For (3), let $|\sigma_{p,d,e}|\le1$ be arbitrary phases and use the exact jump identity
$$
 H_{d,e}(p-)-H_{d,e}(p)=\frac{1}{D_XV_3(p)}\sum_t F(w)Z_{d,e}(t)
      \mathbf1_{\text{no inert hit before }p}
                   (\mathbf1_{\text{hit at }p}-3/p).
$$
Sum the multipliers on the right against $\sigma_{p,d,e}$ over $p$ to form the table at $(d,e)$, omitting the common $D_X^{-1}$. At most one first hit contributes to its hit term, and $\sum_{p\le Y,p\in I}3/(pV_3(p))=V_3(Y)^{-1}-1$, so the table is $O(L)$. The marked estimate applies, and the squared-mark exceptional count is still negligible after multiplication by $O(L)$.

For the absent mark error, take the absolute values of the contributions from each prime separately. With the prior-avoidance mask the upper sieve gives $O(XV_3(p-)W_{\mathcal M})$ rows. With the new hit imposed, apply the same upper sieve on the three progressions at $p$. The bound is $O(XV_3(p-)W_{\mathcal M}/p)$. All the progressions have spacing $X^{o(1)}$, uniformly in $p\le Y$. Now use (4). The total omitted cost before dividing by $D_X$ is
$$
 O\left(X W_{\mathcal M}\sum_{p\le Y,p\in I}1/p\right)=o(X).
$$
Taking the supremum over the phases proves (3).

For the band moments, take the largest as $F$ divided by its fixed bound, and the other two as long-index prescriptions. Restore the omitted cross-site coincidences in the reciprocal sum at cost $O_k(X^{-a})$, by summing squared prime reciprocals in the band. Even after summing jumps with absolute values this cost is negligible since upper sieves bound the variation of the heavy moment by at most a log power. Thus (3) compares the mixed moment in absolute variation through $Y$ to the product of the short reciprocal means times the heavy moment on the joint sieve. To compare with the measured one-site product, use [the mixed estimate](band-mixed.md#two-counts-at-one-sieve-step) with the other two indices zero for the difference of the heavy joint and heavy single-site moments. Restrict its error sum to the subpower range, where the fundamental-lemma term $\exp(-c_k L/\log p)$ sums to $o(1)$. For the two shorter one-site moments the single-site short-moment argument gives $o(1)$ uniform discrepancy from the reciprocal means and $o(1)$ absolute variation. The heavy single-site moment has bounded variation as there. Hence the mixed discrepancy $B_{\mathbf r}$ has absolute variation $o(1)$ through $Y$ whenever $(r_{(1)}+r_{(2)})b<1/2$.

### Equality boundary through a shorter fixed-power cutoff

Suppose $k$ is even and $r_{(1)}+r_{(2)}=k/2$. In [the mixed estimate](band-mixed.md#two-counts-at-one-sieve-step), restrict $p,h\le X^{\delta^2}$ in (3)–(6) and use the neighbor sieve level $X^{\delta/32}$. For $\delta<1/128$ the analog of (5) is
$$
 X^{1/2-\delta/8+\delta/32+\delta^2}
                 \le (X/h)^{1/2-\delta/16}\qquad(h\le X^{\delta^2}),
$$
using the exact upper band exponent for the two smaller moments. Thus the marked distribution input (4) still has fixed slack. The first-hit decomposition (6), the unit restriction at the new hit and its $1/(p-1)$ density, and the divisor-power costs remain valid. The fundamental-lemma error becomes $\exp(-c_k\delta L/\log p)$. Its reciprocal sum through $X^{\delta^2}$ is $O_k(\exp(-c_k/\delta))$ by the same bands in $\log p$, and it sums to $o(1)$ through $Y$. The heavy one-site variation bound and the shorter one-site estimates continue to apply. This gives the absolute variation bound of [the mixed estimate](band-mixed.md#two-counts-at-one-sieve-step) at equality through $X^{\delta^2}$. It does not cover equality between $X^{\delta^2}$ and $X^\delta$.
