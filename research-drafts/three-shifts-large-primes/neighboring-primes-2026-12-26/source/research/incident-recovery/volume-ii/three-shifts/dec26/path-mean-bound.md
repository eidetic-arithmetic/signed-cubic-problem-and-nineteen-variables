# A bound for the frequency mean of the growing signed moments

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The unsieved frequency test](path-frequencies.md) · [The alternating changes](free-paths.md) · [Checks](check_path_mean_bound.py)

We give an **upper bound** for the growing signed moments on paths with no repeated large prime. At length $2s$, $s=\lfloor(\log X)^{1/4}\rfloor$, the $2s$-th root of the frequency mean is
$$
                       O\left(\frac{\log s}{\log X}\right).
$$
The paths can start on the unsieved progression. With an initial exclusion only through $s$, failure would force a lower bound of this same order, up to fixed constants. The estimates concern the mean of the signed product over a long frequency interval. They do not give the fixed-frequency upper bound or the little-oh saving needed for the strict count.

There are two changes. A pivot exchanges **the entire part through a threshold**, chosen to be smaller than the threshold itself. In each fiber the available new labels then run over a full ordinary interval in a progression, with no divisor-count weights. After frequency averaging a prime in the recorded range cannot hit exactly one row. We enforce this restriction even for primes too small to be covered by the path deletions.

## Parameters and statement

Use $X<t\le 2X$, $t\equiv3\pmod {108}$, $n_i(t)=(t-i)/(3-i)$ for $i=0,1,2$. Write $I$ for the inert primes outside six in $\mathbb Q(\sqrt[3]2)$, $D(n)$ for the part supported on $I$, and $R_i=\mathbf1_{D(n_i)=1}$. A part includes all powers. Use
$$
 L=\log X,\qquad s=\lfloor L^{1/4}\rfloor,\qquad
 Z=X^\zeta,\qquad P=Z^{1/2},\qquad U=P^{1/1000},
$$
where $\zeta>0$ is sufficiently small and fixed. For $1\le y\le s$ let $\Omega_y$ consist of the rows avoiding $I$ through $y$ at all three sites. Write $\ell_y=\log(2y)$. Then $\#\Omega_y\asymp X/\ell_y$ uniformly by CRT and Mertens, since the product of primes through $s$ is $X^{o(1)}$.

Fix a permutation $A,B,C$ of the sites. At $i=A,B$ split $n_i=mg$ uniquely with $g$ the entire part supported on primes at most $P$. Let $E_i(t)$ be the indicator of
$$
              P^{1/5}\le M=\frac{X}{(3-i)m}\le P^{3/5}.              \tag{1}
$$
If this fails at the requested pivot, stop with integrand zero. Otherwise keep $m$ and draw a uniform integer $g'$ giving $t'=i+(3-i)mg'\in\Omega_y$. All such integers satisfy $g'\le 2M<P$, so $m$ is again the same entire part above $P$. For $y=1$ these are **every** integer in the height interval for $g'$ in its progression modulo $108/(3-i)$. No prime conditions are applied to the draw.

For a real frequency $u$ put $f(n)=D(n)^{iu}$ and $f_i(t)=f(n_i(t))$. Use [the exactly centered reading (14)](path-frequencies.md#an-exactly-centered-reading-at-the-interior-site)
$$
 H(t)=\tfrac12\left(f_C(t)-\mathbb E_1[f_C\mid D_{\le Z}(n_C)]\!(t)\right).
$$
Here $D_{\le Z}$ means the inert part through $Z$. The mean is always on the **full progression** $\Omega_1$, also when the starting population is restricted. At each step put
$$
     W_i(g,g')=\begin{cases}f(g')/f(g)&i=A,\\ f(g)/f(g')&i=B.\end{cases}
$$
Start uniformly on $\Omega_y$ and change at $B,A,\ldots,B$ in that order for $2r-1$ steps. Write $i_j,g_j,g'_j$ for the pivot and labels from $t_{j-1}$ to $t_j$. Put
$$
 V_r(u)=\mathbb E\left[
 E_A(t_0)E_A(t_{2r-1}) f_A(t_0)\overline{f_A(t_{2r-1})}
 \prod_{j=0}^{r-1} H(t_{2j})\overline{H(t_{2j+1})}
 \prod_{j=1}^{2r-1} W_{i_j}(g_j,g'_j)\right].                         \tag{2}
$$
For $V_r^*(u)$ keep only paths on which no prime above $Q=L^{40s}$ occurs in two of the three-site rows, with the sole exception of the common pivot cofactor across one step. Thus above $Q$ all $2r+2$ tested integers and all $4r-2$ changing labels have pairwise disjoint supports.

**Theorem.** Uniformly for $1\le y\le s$, $1\le r\le s$ and any real interval $J$ of length at least $(2X)^{10s}$,
$$
 \frac1{|J|}\int_J |V_r^*(u)|\,du
       \le \left(\frac{C\log(2\max(y,r))}{L}\right)^{2r}.           \tag{3}
$$
This holds also for $V_r$. Both versions hold as well for the limiting mean as $|J|\to\infty$. If the strict clean count is $o(X/L)$ along a sequence of heights, then on this sequence, uniformly over the same parameters,
$$
 \frac1{|J|}\int_J \operatorname{Re}V_r^*(u)\,du
                      \ge (c\ell_y/L)^{2r}.                         \tag{4}
$$
This also holds for $V_r$. In fact (4) holds on every interval of length at least one. Here $c,C>0$ are fixed constants depending only on the fixed choices in the construction. In particular at $r=s$, $y=s$ the two bounds match in order after taking roots. At $y=1$ they match in powers of $L$.

At $y=s$ it would suffice to save a factor tending to zero in the **root** in (3). It would also suffice to attain a bound strictly below $c$ in the same units. Merely taking a longer frequency average does not give either improvement by the proof below.

## Positivity and the lower bound under failure

The unsigned operator at $i$ is a direct sum of uniform conditional expectations given $m$ on eligible fibers, extended by zero. It is an orthogonal projection fixing $E_i$. As in [the two conjugate changes of factor](path-frequencies.md#the-two-conjugate-changes-of-factor), conjugate at $A$ by multiplication by $\overline{f_A}$ and at $B$ by $f_B$. The factors in their kernels are exactly $W_i$. The positive square root calculation therefore gives
$$
       0\le |p_y(u)|^{2r}\le V_r(u),\qquad
       p_y(u)=\mathbb E_{\Omega_y}[E_A E_B f_A f_B H].              \tag{5}
$$

We verify a uniform lower bound $\gg X/L$ for the number of eligible rows clean at $A,B$ and clean through $Z$ at $C$. Use [the profile estimate (2)](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root). Under its independent prime law $\nu$ it suffices to impose that at each of $A,B$ the entire part through $P$ lies between $P^{1/4}$ and $P^{1/2}$. This implies (1) for large $X$. Fix a small $\theta>0$. On the allowed primes in $(P^\theta,P]$ require one first power at each of the two sites in $(P^{1/4},P^{1/3}]$, and no other hits at these two sites in $(P^\theta,P]$. This has probability bounded below uniformly in $X$ by Mertens. Indeed the probability of neither hit is $1-2/p$ at each prime, and two disjoint fixed exponent subintervals of $(1/4,1/3]$ each have reciprocal mass bounded below on allowed primes, with first-power probabilities $(1-1/p)/p$. Independently the expected logarithm of the product of the parts through $P^\theta$ is $O(\theta\log P)$, giving probability at least $1/2$ that it is below $(\log P)/8$ for small enough $\theta$. Thus the two size conditions have probability at least a fixed $c_0>0$. Choose $\zeta$ small enough in terms of $c_0$ and the profile exponent $\kappa$ of the cited estimate that its product restriction costs at most $c_0/2$, by the mean log bound $O(\zeta L)$. The asserted count follows.

Apply [the frequency estimate (3) with (14)–(15)](path-frequencies.md#an-exactly-centered-reading-at-the-interior-site) on $\Omega_1$ with weight $\mathbf1_{\Omega_y}E_A E_B$. Its subtracted mass is $\gg1/L$ uniformly by the count just proved, since those rows lie in $\Omega_y$. The conditional clean mean at $D_{\le Z}(n_C)=1$ is bounded below by a fixed positive constant as in that estimate. The strict mass is $o(1/L)$ under failure. After dividing by $\Pr_1(\Omega_y)$ this gives the mean of $|p_y|$ at least $c'\ell_y/L$ on every interval of length one, for some $c'>0$. Jensen and (5) prove (4) for the undeleted version, using disjoint unit intervals covering at least half the length for longer intervals.

## Which products can have a frequency mean?

For an eligible fiber the available interval has length $M$ and a single unit progression modulo $108/(3-i)$. At primes $p\le y$ in $I$, the multiplier $(3-i)m$ is a unit and there are three distinct excluded residues. CRT therefore gives $\asymp M/\ell_y$ available labels, uniformly in the history, since the modulus is $X^{o(1)}$. A specified residue modulo a prime $q>Q$ thus costs at most $O(\ell_y(q^{-1}+P^{-1/5}))$ in conditional probability. For an earlier prime divisor above $Q$, a hit by $g'$ or by a new nonpivot is either impossible or a single residue, as in [the original deletions](free-paths.md#which-changes-can-repeat-a-prime). All such deletions together cost
$$
 O\big(s^2 L\ell_y(Q^{-1}+P^{-1/5})\big)\ll L^{-30s}.              \tag{6}
$$
Indeed the only other persistence of an old prime would be through the pivot cofactor, and the pivots alternate. This proves the deleted lower bound and $|V_r^*-V_r|\ll L^{-30s}$ pointwise. The estimate also justifies the disjointness assertion, since short labels at a pivot are coprime to its cofactor.

Expand the $H$ readings by independently choosing between the actual integer and a redraw from $\Omega_1$ conditional on the same $D_{\le Z}(n_C)$, with a minus sign for the redraw. The two choices have probability $1/2$ each. The product of endpoint and label phases in (2) is precisely
$$
               \prod_{j=0}^{2r-1}
                   (f_A(t_j) f_B(t_j))^{(-1)^j}.
$$
For $B$ this pairs rows $0,1$ then $2,3$ and so on. For $A$ it pairs $1,2$ then $3,4$ and so on, with the two extra readings at the ends. This identity uses only the common cofactor. Thus the frequency is $\log(D_+/D_-)$ where $D_+,D_-$ are products of $3r$ inert parts each, on the even and odd rows with the chosen $C$ copies.

For $D_+\ne D_-$ the absolute frequency is at least $(2X)^{-3r}$, giving total cost $O((2X)^{-7s})$ in the mean in (3) before taking absolute values. For equality, each prime in $I$ up to $U$ that hits the original rows must hit **at least two row indices**. Indeed $U<Z$, so the conditional copies preserve all these valuations. A prime above three divides at most one of the three numbers on any original row. The argument also works if the path visits the same row twice. Hence only paths with this last property need to be counted, with the integrand replaced by one. The uncut $V_r$ is nonnegative by (5). Thus an upper bound for its mean also controls the mean of $|V_r^*|$ by (6). The limiting means exist by the finite exponential expansions for $V_r$ and uniform trigonometric approximation of the absolute value for $V_r^*$.

## Counting the paths with no single hit

Set $N=2r$, $R=L^{10}$. At each row retain just the hit set on $p\in I$ with $y<p\le R$. Denote its independent reference law by $\pi$, with probabilities $3/p$ and independence between primes. We compare with **independent copies across the rows** only as an upper bound. The remaining primes $R<p\le U$ in $I$ will be treated by distinguishing rows with a hit there, called marked rows.

First discard rows with more than $k=\lceil100s\log L\rceil$ hits in the smaller range. Conditional on previous rows, or at the starting draw, their probability is at most
$$
           O\left(\ell_y\frac{(3\sum_{p\le R}1/p)^k}{k!}\right)
                                 \ll L^{-40s}.                       \tag{7}
$$
In fact any $k$ specified hits have modulus at most $R^k=X^{o(1)}$. Count all $3^k$ root assignments in the full interval and divide by the allowed size. At an intermediate step the pivot cofactor is prime to every modulus used here. If the path has stopped the event has zero contribution. The same argument with the original height interval handles the starting row.

For a row with a specified smaller hit set $S$ of size at most $k$ we use the following two conditional bounds. Fix any history. For the second bound also specify $j\le N$ distinct primes from $(R,Q]$ among the remaining inert primes, each required to hit that row.
$$
 \begin{array}{ll}
 \text{unmarked row, exact } S:& C_1\,\pi(S)\,\log(2R)/L,\\[2pt]
 \text{marked row, exact } S,\ j\text{ specified hits}:&
                      C_1\,\pi(S)\,(3/R)^j .
 \end{array}                                                        \tag{8}
$$
Here $C_1$ is fixed and $j=0$ is allowed. Indeed the product of the specified moduli is at most $R^k Q^N=X^{o(1)}$. Work in each assigned class with the progression included. Apply the ordinary upper-bound sieve excluding all other inert hits through $U$ on an unmarked row, or through $R$ on a marked row. There are three distinct roots at each such prime, the interval after division by the modulus has length at least $P^{1/6}$, and one may use level $P^{1/20}$ since $U=P^{1/1000}$. For uniformity take the Selberg square with divisors through $z=P^{1/40}$. In the full squarefree sum with weights $\prod_{p\mid d}3/(p-3)$ on the primes being excluded, normalize by the reciprocal survival product. Then $\mathbb E\log d\le\sum_{p\le U,\ p\in I}3\log p/p=(1+o(1))\log U$. Since $\log z=25\log U$, Markov leaves a fixed proportion through $z$, uniformly even when prescribed primes are removed. The least common multiples have size at most $z^2=P^{1/20}$. The usual rounding errors are bounded by the sum of a fixed divisor power over that level and are negligible even relative to the survival product. Dividing by the available label count cancels the survival factor through $y$ up to a fixed constant. The factors through $R$ give exactly $\pi(S)$, the additional exclusions on an unmarked row cost $O(\log(2R)/L)$ by Mertens, and each prescribed larger prime costs at most $3/R$. This gives (8) also for the starting draw.

### Charging a hit to a later row

In the upper bound we may work on paths surviving (6). The sole cofactor exception there uses primes above $P$, whereas $U<P$. Hence every prime from $(R,U]$ with a hit lies in $(R,Q]$ if it is to hit two rows. Suppose exactly $b$ rows are marked. For each such row select one of its hits in $(R,Q]$. If this prime has already appeared, record the current row and the prime. Otherwise record a later row having this prime, and the prime. Keep distinct records. Each record accounts for at most two choices, since only the very first occurrence can nominate a later one, and that later occurrence can nominate itself. The number $j_*$ of records therefore satisfies
$$
                         b/2\le j_*\le b.
$$
At a row with $j$ records, their primes can be selected **from the past**, among $O(NL)$ distinct primes of the earlier rows. For fixed marks, counts of records per row and smaller hit sets, apply (8) successively, at each recorded row summing over at most $(C_2 NL)^j$ choices. This union bound needs no information on the future. The number of allocations of record counts, summing to at most $N$, is at most $\binom{2N}{N}$. Including choices of marked rows costs at most $8^N$ possibilities.

Since $C_3 NL/R\ll L^{-8}$, after summing over these choices the cost for the larger primes is bounded by
$$
       C_4^N\max_{0\le b\le N}
       \left(\frac{\log(2R)}L\right)^{N-b}
             (C_3 NL/R)^{b/2}
           \le \left(C_5\frac{\log(2R)}L\right)^N .                \tag{9}
$$
The product of the smaller hit set probabilities remains in this bound.

### Summing the smaller hit sets

Sum the latter product subject to no prime hitting exactly one row, now without the cutoff $k$. This is bounded by
$$
 \prod_{y<p\le R,\ p\in I}\left(1-\frac{3N}{p}(1-3/p)^{N-1}\right)
        \le \left(C_6\frac{\log(2\max(y,r))}{\log(2R)}\right)^N .   \tag{10}
$$
Drop primes through $\max(y,6N)$. At larger primes the logarithm of the factor is at most $-3N/p+O(N^2/p^2)$. The errors sum to $O(N)$ and Mertens with density $1/3$ gives (10). Multiplying (9) and (10) and adding (6), (7) and the unequal-frequency error proves (3). $\square$

The proof uses only a necessary condition for equality of the two products, through $U$. It takes absolute values on this event. At $y=s$, further cancellation would have to use additional information, for instance the alternating signs of the independent conditional copies at $C$ or the restrictions at primes above $U$.
