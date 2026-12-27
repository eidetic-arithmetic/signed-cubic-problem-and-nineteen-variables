# A test for inert primes using only smaller primes

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Single exceptions](../../Three-Consecutive-Cubic-Norms.tex#L2934) · [Prime tables at fixed profiles](../sign-menus.md) · [Finite checks](check_prime_forecast.py)

Suppose the lower bound for three clean shifts fails. Then on many dyadic intervals one can select a positive fraction of the primes congruent to one modulo three, with a vanishing proportion of split primes among the selected ones. The rule uses the factorizations of shifted multiples. **Every cubic label read by the rule lies below the interval by a fixed power of the height.** On each multiple only one label above the fourth root of the height can be read.

The key count is unconditional. In addition to the small sieve, leave at most two large primes of **either** positive-sign Frobenius class on all three integers combined. A prime at which the answer is already prescribed by its class modulo three does not use one of the two places.

## Two primes to decide on three integers

Write $L=\log X$, $y=X^{1/4}$ and use $X<t\le 2X$, $t\equiv 3\bmod 108$. For $i=0,1,2$ put $w_i=t-i$, $n_i=w_i/(3-i)$. Let $I$ and $S$ be the inert and totally split primes outside six in $\mathbb Q(\sqrt[3]2)$. Their union consists of the primes $p>3$ congruent to one modulo three. A clean integer has no divisor in $I$. The factors $3-i$ do not affect any of these tests. Set
$$
 H=\frac{X}{108}\prod_{p\le y,\ p\in I}(1-3/p)\asymp X/L,
 \qquad
 \mathcal A=\{t:p\nmid w_0w_1w_2\text{ for every }p\in I,\ p\le y\}.
$$
For a parameter in $\mathcal A$ list all the distinct primes in $I\cup S$ above $y$ dividing $w_0w_1w_2$. Write $R(t)$ for their number. Each belongs to a unique site.

**Theorem 1.** For some fixed $\gamma>0$ and every sufficiently large $X$, at least $.08H$ parameters in $\mathcal A$ have all the following properties.

* $R(t)\le 2$.
* Every listed prime is simple and belongs to $[X^{1/4+\gamma},X^{1-\gamma}]$.
* If there are two listed primes their ratio, larger over smaller, is at least $X^\gamma$.

Call the set defined by these requirements $\mathcal B$. The list and membership in $\mathcal B$ can be determined from the ordinary prime factors and the cubic labels through $y$. The empty list gives a clean triple. A nonempty list gives a clean triple if and only if all its entries are in $S$.

### Counting both positive-sign classes

The linear lower sieve gives $|\mathcal A|\ge (.978+o(1))H$ by the [factor at four](../../Three-Consecutive-Cubic-Norms.tex#L2972). We claim
$$
 \limsup_{X\to\infty}\frac{1}{H}\sum_{t\in\mathcal A}R(t)
 \le 3\cdot1.206\cdot\frac32\sum_{j=1}^3 j B_j(4)< 2.662.             \tag{1}
$$
Here $B_j$ is the [one-site mass](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L94) for exactly $j$ inert factors above $y$ and none below or at $y$, in units of
$$
 \frac{X}{108}\prod_{p\le y,\ p\in I}(1-1/p).
$$
The [integer bounds](../../Three-Consecutive-Cubic-Norms.tex#L6879) are $.382712,.052427,.000949$ for $j=1,2,3$. Only the first moment is needed. The class $S$ contributes half the one-site moment for $I$ before applying the upper sieve on the other sites.

Here are the details for the extra class. On the single normalized site $n_i$ mark a prime $p\in I$ or $p\in S$ in $(y,X^{1-\eta}]$ for fixed small $\eta>0$. Write $n_i=ap$ with $a$ avoiding the small inert primes. For fixed $a$ the prime lies in an interval, in a prescribed unit class modulo $108/(3-i)$. On classes congruent to one modulo three, the split prime count is half the inert prime count up to $O_N((X/a)L^{-N})$ for any fixed $N$, by fixed-field Chebotarev. Indeed the abelian intersection of the splitting field with the cyclotomic field is precisely $\mathbb Q(\sqrt{-3})$. On the other classes both counts vanish. The interval endpoints can be arbitrary here since $p>y$. The error summed over $a$ saves arbitrary logarithmic powers.

For the two neighboring sieves use [the bilinear estimate (4)](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L123) on these marked sums. Its proof applies with coefficient one on either prime class and the same bounded coefficient on $a$. Both variables have fixed positive power length, both are units at the modulus primes, and the required small-conductor estimate holds on both prime classes by [the fixed-field calculation](../../Arithmetic-Records.tex#L623). Each parameter is counted with bounded multiplicity. The upper factor at limiting level $X^{1/2}$ is less than $1.206$ by [the alternating sieve](../../Three-Consecutive-Cubic-Norms.tex#L2972). Its local factors are $1-2/(p-1)$ at inert $p\le y$, restoring the normalization $H$.

For either prime class the omitted range $p>X^{1-\eta}$ costs $O(\eta^{2/3}H)+o_\eta(H)$ after the two neighboring tests. In fact $a\ll X^\eta$ is then clean for $\eta<1/4$. In the variable $p$, an upper sieve for primality and the two other roots at small inert primes gives $O(X/(aL^{5/3}))$ per $a$, as in the [boundary estimate](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L160). Sum by the clean reciprocal bound $\ll(\log(2X^\eta))^{2/3}$. Squares above $y$ occur on $O(X/y+\sqrt X)$ inputs and cost $o(H)$. The same one-site square bound allows the use of the first moment $\sum jB_j(4)$ with simple primes, with the fourth and higher terms negligible by the cited one-site calculation. Sending $\eta$ down to zero proves (1).

It follows already that
$$
 \liminf_{X\to\infty}\frac{\#\{t\in\mathcal A:R(t)\le2\}}{H}
 \ge .978-\frac{3\cdot1.206\cdot(3/2)}{3}
            (.382712+2\cdot.052427+3\cdot.000949)>.0908.             \tag{2}
$$

### Separating the two primes

We prove that the extra deletions needed in Theorem 1 cost arbitrarily little on the scale $H$. For any $p>y$ through $X^{1-\eta}$ the number of $t\in\mathcal A$ with $p\mid w_i$ is
$$
                          \ll_\eta H/p.                               \tag{3}
$$
Indeed on the progression of multiples use the upper sieve through $X^{\eta/100}$ at level $X^{\eta/3}$, with three distinct forbidden classes at each inert prime. The estimate includes the rounding errors. By the harmonic prime bound we can therefore delete primes of exponent $\log p/L$ within $\delta$ of $1/4$ or $1/2$ at cost $O_\eta(\delta H)+o_{\eta,\delta}(H)$ for any fixed small $\delta>0$. Use first the terminal estimate in the proof of (1), then this deletion, taking $\delta$ small after $\eta$.

Let $0<\sigma<\delta$. If two surviving primes have $|\log(p/q)|\le\sigma L$, both have exponent below $1/2-\delta$ or both above $1/2+\delta$. In the first case, imposing the two divisibilities costs one progression of modulus $108pq$, also when they occur at one site. The proof of (3) now gives $O_\delta(H/(pq))$ since $pq\le X^{1-2\delta}$. Summation over the indicated band gives $O_\delta(\sigma H)+o_{\delta,\sigma}(H)$.

In the second case the sites are different. Write
$$
             t-i=ap,\quad t-j=bq,\qquad
 X^\eta/2\le a,b\le 2X^{1/2-\delta}.
$$
The gcd of $a,b$ divides $i-j$. When compatible, the two divisibilities by $a,b$ put $t$ on one progression with step $[a,b]\asymp ab$. We may drop the modulus 108 here. The two quotients and the remaining shift are affine forms on that progression. Upper sieve the first two for primality, and the third against the inert primes. At $r>3$ not dividing $ab$ there are $2+\mathbf1_{r\in I}$ distinct roots. At the primes dividing $ab$ simply omit all tests. Take the sieve primes through $X^{\delta/100}$ and level $X^{\delta/3}$. With $h(a)=\prod_{r\mid a,\ r>3}(1+10/r)$ the resulting count for fixed $a,b$ is
$$
                 \ll_\delta \frac{X}{ab L^{7/3}}h(a)h(b).          \tag{4}
$$
Indeed removing a local factor costs at most $(1-3/r)^{-1}\le 1+10/r$ for $r\ge5$. The level errors are absorbed since $X/(ab)\gg X^{2\delta}$.

Both $a,b$ avoid inert primes through $y$. On every dyad $A\le a<2A$ in the displayed range,
$$
        \sum_{A\le a<2A,\ a\text{ avoids }I\text{ through }y}
                         \frac{h(a)}a\ll_\eta L^{-1/3}.              \tag{5}
$$
Expand $h$ over squarefree divisors $d$ of $a$ with coefficient at most $10^{\omega(d)}/d$. For $d\le\sqrt A$ use the upper sieve on $a/d$ through $X^{\eta/200}$, gaining $O_\eta(L^{-1/3})$ over the trivial count. The other terms cost $O(\sum_{d>\sqrt A}10^{\omega(d)}/d^2)$, negligible on these dyads. This proves (5).

There are $O(L)$ choices of the dyad of $a$ and $O(1+\sigma L)$ choices for $b$ at each, since $|\log(a/b)|\le\sigma L+O(1)$. Equations (4) and (5) give a total of
$$
      O_{\eta,\delta}\big(X L^{-3}L(1+\sigma L)\big)
                      =O_{\eta,\delta}((\sigma+1/L)H).
$$
Choosing $\sigma$ last and decreasing $\gamma$ below $\eta,\delta,\sigma$ now proves Theorem 1. ∎

## A one-sided test on prime names

For $p>y$ congruent to one modulo three define two integer scores from $\mathcal B$.

1. $U(p)$ counts rows with $p$ the largest entry and all smaller entries split. This includes one-entry rows.
2. $V(p)$ counts two-entry rows with $p$ the smaller entry, regardless of the two labels.

In a two-entry row for $U$, the only extra label read is the smaller prime $q\le p X^{-\gamma}$. In $V$ there is no extra label. Neither rule looks up the label of $p$. Each score is bounded by $C H/p$ for some fixed $C$ by (3). In particular, a large score $pU(p)/H$ or $pV(p)/H$ counts many different parameters per prime.

**Theorem 2.** Suppose the number of clean triples is $o(X/L)$ along some sequence. On a subsequence there are a fixed choice $W=U$ or $V$ and fixed $c,c'>0$ such that the set
$$
    \mathcal D=\left\{p\equiv1\bmod3:
        X^{1/4+\gamma}\le p\le X^{1-\gamma},\
                              W(p)\ge cH/p\right\}                  \tag{6}
$$
of primes satisfies
$$
    \sum_{p\in\mathcal D}\frac1p\ge c',\qquad
    \sum_{p\in\mathcal D\cap S}\frac1p=o(1).                         \tag{7}
$$
In fact at least $c'L$ distinct dyads $[P,2P)$, $P$ a power of two, each have $\gg P/\log P$ selected primes and $o(P/\log P)$ selected split primes, uniformly, after decreasing $c'$.

**Proof.** Let $N_0$ count empty lists in $\mathcal B$, and $C_X$ all clean triples in the original progression. The following two inequalities are exact:
$$
     N_0+\sum_{p\in S,\ p>y}U(p)\le C_X,\qquad
     \sum_{p\in S,\ p>y}V(p)\le\sum_p U(p).                          \tag{8}
$$
For the second, each row with a smaller split prime contributes at the larger prime in $U$, whatever its label. Moreover
$$
                  N_0+\sum_p(U(p)+V(p))\ge|\mathcal B|.
$$
Pass to a subsequence where $\sum_p U(p)/H$ converges, possible by (3) and Mertens. If the limit is positive use $U$. If zero use $V$. Equations (8) and Theorem 1 give $\sum_p W(p)\gg H$ and $\sum_{p\in S} W(p)=o(H)$ in either case. A small enough fixed threshold in (6) discards less than half the former mass by the bounded reciprocal sum. The upper bound (3) and the threshold now give (7).

Each dyad has reciprocal mass $O(1/L)$ by the prime theorem. Of the $O(L)$ possible dyads, $\gg L$ have selected mass at least a small constant times $1/L$. By (7) all but $o(L)$ of these have selected split mass $o(1/L)$ uniformly, using the square root of the total selected split mass as a Markov threshold after multiplying dyad masses by $L$. Converting the weights to counts proves the claim. ∎

The logic in (8) also gives a sufficient condition without subsequences. If for both tests $\sum_{p\in S}W(p)\ge b\sum_p W(p)-o(H)$ with some fixed $0<b\le1$, then $C_X\gg_b H$. Indeed (8) bounds $\sum U$ by $C_X/b+o(H)$ and $\sum V$ by $C_X/b^2+o(H)$. No asymptotic distribution of the labels on the two-entry rows is required for this implication.

## The amount of information read

For a dyad in Theorem 2, set $M_P=\#\{P\le p<2P:p\equiv1\bmod3,\ p\text{ prime}\}$. The threshold test on that dyad uses only the table through $2P X^{-\gamma}$, consisting of $o(M_P)$ bits uniformly. Indeed $y\le 2P X^{-\gamma}$ on any contributing dyad. The procedure can enumerate ordinary prime factors, use the classes modulo three and query the binary table for the relevant primes. Its input may include $X$, the choice of score and the threshold. Even the threshold can be encoded with $O(L)$ bits by using the integer $\lceil cH\rceil$ in the comparison $pW(p)\ge\lceil cH\rceil$.

Consequently, with the prime names and the integer factorizations fixed, there are at most $\exp(o(M_P))$ possible output sets on this dyad as the entire table below the cutoff, the score choice and the integer threshold vary. The spacing restrictions defining $\mathcal B$ can be fixed using rational exponents. For a uniform choice of $\lfloor M_P/3\rfloor$ split names on this dyad, the probability that **any** such output of size $\gg M_P$ contains $o(M_P)$ split names is $\exp(-\Omega(M_P))$. Indeed a specified subset of size $s$ misses a uniform $k$-set with probability at most $(1-s/M_P)^k$. Allowing $o(M_P)$ exceptions costs $\exp(o(M_P))$ choices for their locations, and the output family costs the same order of factor by the preceding count.

This is an implication of failure on the actual integers. The probability assertion concerns a separate random choice of labels. It does not give a distribution estimate for the cubic labels against either score. The remaining step is to preclude both alternatives of Theorem 2 for those labels. In particular the second score reads no cubic labels above $X^{1/4}$, although its ordinary factorization tests there still involve two shifts in addition to the marked one.
