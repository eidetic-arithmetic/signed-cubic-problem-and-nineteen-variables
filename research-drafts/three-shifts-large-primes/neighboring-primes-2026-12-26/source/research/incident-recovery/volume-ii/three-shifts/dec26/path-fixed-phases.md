# A fixed period and almost every fixed multiplicative function

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Long frequency means](path-mean-bound.md) · [Checking the isolated coefficient](path-frequencies.md) · [Checks](check_path_fixed_phases.py)

For the growing paths one can replace the long frequency interval by **one fixed circle**. There is also an almost-everywhere statement for a single fixed completely multiplicative function. At all sufficiently large real heights its complex one-row discrepancy differs from the strict clean coefficient by little-oh of the natural scale. The bound uses a higher moment in which every row must have a hit and no prime can hit just once. It gives a power saving in that comparison, without a bound for the strict coefficient itself.

## The choice of phase

Use the [parameters and entire-part changes of factor](path-mean-bound.md#parameters-and-statement), including $s=\lfloor L^{1/4}\rfloor$, $L=\log X$, with initial sieve $y=s$. Thus $\Omega_s$ is the progression $X<t\le 2X$, $t\equiv3\pmod {108}$ with none of $n_i=(t-i)/(3-i)$ divisible by an inert prime through $s$. The inert primes $I$ are outside six in $\mathbb Q(\sqrt[3]2)$. At $A,B$ the eligibility indicators $E_i$ are those of [condition (1)](path-mean-bound.md#parameters-and-statement). Keep the original centers at $C$, computed on the **whole progression**, including its rows outside $\Omega_s$.

For $u\in\mathbb R/\mathbb Z$, with Haar probability measure, change only the completely multiplicative function, now
$$
        f(n)=\exp\left(2\pi i u\sum_{p\in I}2^{p^2}v_p(n)\right).
$$
The resulting function at a given $u$ does not depend on $X$. As before, let $f_i=f(n_i)$, $R_i$ indicate complete inert avoidance, $D_{\le Z}$ be the inert part through $Z=X^\zeta$, and put
$$
 \begin{aligned}
 H&=\tfrac12(f_C-\mathbb E_1[f_C\mid D_{\le Z}(n_C)]),\\
 p_X(u)&=\mathbb E_{\Omega_s}[E_A E_B f_A f_B H],\\
 b_X&=\tfrac12\mathbb E_{\Omega_s}
       [E_A E_B R_A R_B(R_C-\mathbb E_1[R_C\mid D_{\le Z}(n_C)])].
 \end{aligned}
$$
The expectation with subscript 1 uses the unsieved progression. Write $V_r,V_r^*$ for [the moments (2)](path-mean-bound.md#parameters-and-statement) with this new $f$, without and with the deletions. Put $d_X=\log(2s)/L$.

**Theorem.** Uniformly for $1\le r\le s$,
$$
      \int_0^1 |V_r^*(u)|\,du\le (C d_X)^{2r},\qquad
      \int_0^1 V_r(u)\,du\le (C d_X)^{2r}.                           \tag{1}
$$
For every even $2\le N\le s$,
$$
         \left(\int_0^1|p_X(u)-b_X|^N\,du\right)^{1/N}
                       \le C d_X\sqrt{N/s}.                          \tag{2}
$$
Consequently for almost every fixed $u$, as $X$ tends to infinity through **all real heights**,
$$
                         p_X(u)=b_X+O(d_X s^{-1/4}).                 \tag{3}
$$
In particular, suppose the strict count is $o(X/L)$ on a sequence. Then for almost every fixed $u$ on the circle, eventually on this sequence,
$$
     \operatorname{Re} p_X(u)\le -c d_X,\qquad
     \operatorname{Re}V_r^*(u)\ge(c d_X)^{2r}
                       \quad(1\le r\le s) .                         \tag{4}
$$
These conclusions apply simultaneously to the six orders of the sites. For the strict lower bound it would suffice to prove $\operatorname{Re}p_X(u)\ge-o(d_X)$ on a set of fixed frequencies of positive measure, or $|V_s^*(u)|^{1/(2s)}=o(d_X)$ on such a set. Here the constants can be decreased or increased by fixed amounts in the respective lower or upper estimates.

## Exact orthogonality

Expand a conditional mean by drawing an independent copy at $C$ with the prescribed small inert part. In every term the three integers at a row, including a possible $C$ copy, have no inert primes through $s$. The resulting circle integral gives equality of **all** signed prime multiplicities, for large $X$. Indeed if
$$
                  \sum_{p>s} a_p 2^{p^2}=0,
       \qquad a_p\in\mathbb Z,\qquad \sum_p |a_p|\le 30sL,
$$
then the largest index $p$ with a nonzero coefficient would imply $2^{2p-1}\le 30sL$, impossible for $p>s$. The multiplicity bound follows from the number of integers, each $\le 2X$, in the expansions here. For $V_r$ first combine the label and endpoint factors into the alternating products on both pivot sites as in [the frequency calculation](path-mean-bound.md#which-products-can-have-a-frequency-mean).

In particular $b_X=\int_0^1 p_X(u)\,du$, since the one-row terms have nonnegative multiplicities. For $V_r$ equality implies no single hit through $U=P^{1/1000}$, since a copy preserves the inert part through $Z>P$. Apply [the count of these paths](path-mean-bound.md#counting-the-paths-with-no-single-hit) with $y=s$. It applies without a frequency error here. The same conjugation proof gives $V_r(u)\ge |p_X(u)|^{2r}$ and the pointwise difference $|V_r^*-V_r|\ll L^{-30s}$ by the same deletions. This proves (1).

## When every row must have a hit

In an individual term for $p_X-b_X$, subtracting the constant term simply discards the case where all three inert parts are empty, for either choice of the copy. In expanding its $N$-th absolute moment, half the rows have a conjugated reading. Take absolute values **after** circle integration. We have $N$ independent rows of $\Omega_s$ with independent choices at $C$. We can drop the eligibility conditions. Each row has at least one inert prime in the three chosen integers, and every such prime is present in another row by exact orthogonality. The latter holds because all contributions in a single row have the same sign of multiplicity.

Set $Q=L^{40s}$, $R=L^{10}$. The probability that any prime above $Q$ occurs in two different rows, counting the copies, is $O(N^2\log^2(2s)/Q)$. For one site an individual prime costs $O(\log(2s)/p)$ by counting multiples on the full progression and comparing densities. The same bound holds for the copy because the conditional draw on the full progression preserves its uniform distribution before restriction to $\Omega_s$. Sum the squared bounds using independence between rows. The loss is $O(L^{-30s})$. On what remains, **every row has a hit in $(s,Q]$** and these are hits of the original rows since $Q<Z$.

Use the [smaller hit sets and marked-row estimates (7)–(9)](path-mean-bound.md#counting-the-paths-with-no-single-hit), with the starting draw bound at each row. Here a row is marked when it has a hit in $(R,U]$. If $b$ rows are marked, their larger hit costs and the exclusions on the other rows together are bounded, after summing the choices, by
$$
       C_1^N\left(\frac{\log(2R)}L\right)^{N-b}
             (C_2 NL/R)^{b/2}.                                      \tag{5}
$$
This precedes integration against the independent reference law $\pi$ for the smaller hit sets on $p\in I$, $s<p\le R$, with probabilities $3/p$. The omitted large sets in the cited truncation cost $O(L^{-30s})$.

At least $N-b$ rows have a smaller hit, and no smaller prime hits just one row. Put $a=\sqrt{s/N}\ge1$. Under the independent reference law the probability of these requirements is at most
$$
 a^{-(N-b)}
 \prod_{s<p\le R,\ p\in I}
    (1-3/p)^N\left(1+\sum_{j=2}^N\binom Nj
                                     (3a/(p-3))^j\right).           \tag{6}
$$
Indeed place a factor $a$ on each hit and omit the singleton at each prime. Here $Na=\sqrt{Ns}\le s$, so the sum from two onwards is $O(N^2a^2/p^2)$ by the exponential series, uniformly over these primes. Its contribution to the logarithm is $O(N^2a^2/s)=O(N)$. The first factors in (6) give at most $(C_3\log(2s)/\log(2R))^N$ by Mertens. Since
$$
             (C_2 NL/R)^{1/2}\ll \frac{\log(2R)}{a L},
$$
multiplying (5) by (6) and summing over $b$ gives (2). The previously discarded probabilities are negligible even at $N=s$.

## Passing to all real heights

For integer $k$ large, on $k\le\log X<k+1$ the value $s=\lfloor k^{1/4}\rfloor$ is constant. Put a mesh of spacing $k^{-4}$ on this half-open interval. At each mesh point take $N=2\lfloor\sqrt s/2\rfloor$ in (2). With $C_4$ sufficiently large, the measure of the exception to
$$
                  |p_X(u)-b_X|\le C_4 d_X s^{-1/4}
$$
is at most $2^{-N}$. The sum over all mesh points and all $k$ converges. Borel–Cantelli gives the assertion on the mesh for almost every $u$.

Here are the variation estimates for the extension from the mesh. Write $\delta=k^{-4}$ and take two heights in the same mesh cell. The raw progression changes on $O(\delta X+1)$ rows at the endpoints. Each of $Z$ and $P$ varies by a factor $1+O(\delta)$. The number of rows having a site divisible by a prime in either changing interval is $O(\delta X+X^{1-c_0})$ for some fixed $c_0>0$, by summing the multiple count over all integers in those intervals. Outside this set the small parts at $Z,P$ do not change. For (1) of [the path definition](path-mean-bound.md#parameters-and-statement), eligibility can still change when $m$ is in a relative $O(\delta)$ interval about either of $X/((3-i)P^{1/5})$, $X/((3-i)P^{3/5})$. These scales lie strictly between two fixed powers $X^{c_1}$ and $X^{1-c_1}$. Summing the multiple count over all such integers $m$ gives the same error with a possibly smaller positive power saving.

For the conditional mean at $C$, remove the exceptional rows on both progressions to leave common rows with exactly the same cell assignments. For any cell let $n$ be the number of common rows and $e,e'$ the two numbers removed from it. For values of modulus at most one the two means differ, after multiplication by $n$, by at most $2(e+e')$, by comparing each to the common mean when $n>0$. This bound also holds on summing only over the common rows belonging to $\Omega_s$. Thus the total change in each of $p_X(u),b_X$ is $O(\log(2s)(\delta+X^{-c_0}))$, uniformly in $u$, including the effect of the normalization by $\#\Omega_s$. It is $o(d_X s^{-1/4})$. This proves (3).

Finally, under failure the [eligible clean pair count](path-mean-bound.md#positivity-and-the-lower-bound-under-failure) and the positive conditional clean mean force $b_X\le -2c d_X$ for some fixed $c>0$. Apply (3), then the pointwise lower and deletion estimates, to prove (4). $\square$

The comparison (3) gives cancellation at almost every fixed frequency for the entire contribution **outside** the strict coefficient. It leaves the sign of that coefficient open. In particular the result does not supply a positive-measure set satisfying either of the two sufficient upper estimates.
