# One sampled multiple per prime suffices

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Two remaining prime labels](prime-forecast.md#two-primes-to-decide-on-three-integers) · [The two scores](prime-forecast.md#a-one-sided-test-on-prime-names) · [Finite checks](check_one_multiple.py)

Use the notation and the fixed rational $\gamma>0$ of the [two-prime theorem](prime-forecast.md). Under failure one can select the primes in its inverse conclusion by a single test per prime. Even the number of cubic labels needed above an arbitrarily small fixed power of the height is bounded. The names queried can be specified together before seeing any of those labels.

## A test using one row

Fix any sufficiently small rational $0<\epsilon<1/4$ and set $Z=X^\epsilon$. The input consists of the ordinary integer factorizations, the list of split and inert labels through $Z$, one of the two rules below and one common integer seed $s\in[0,\lceil X^3\rceil)$. For every prime $p\equiv1\bmod3$ in $[X^{1/4+\gamma},X^{1-\gamma}]$, form the increasing list of all $t$ with
$$
     X<t\le 2X,\quad t\equiv3\bmod108,\quad p\mid t(t-1)(t-2),
     \qquad r\nmid t(t-1)(t-2)\quad (r\in I,\ r\le Z).
$$
Write $M(p)$ for its length. Use **just** the row of index
$$
                   1+\left\lfloor sM(p)/\lceil X^3\rceil\right\rfloor .
$$
An empty list gives no selection. Impose the size, simplicity and separation conditions of $\mathcal B$ on the positive-sign primes above $y=X^{1/4}$ in this row. These conditions involve no further cubic tests. Apply one of the following rules, the same at every $p$.

* In rule $U$ require $p$ to be the largest listed prime above $y$. Include the smaller one, if present, among the queries.
* In rule $V$ require exactly two listed primes above $y$, with $p$ the smaller. Query neither of the two.

In both rules also query all distinct primes $q\equiv1\bmod3$ dividing $t(t-1)(t-2)$ in $(Z,y]$. A prime passing the ordinary restrictions is selected precisely when **all** queries return split. Thus at most $\lceil4/\epsilon\rceil$ binary answers are needed for large $X$, at most one of them above $y$, and every queried prime is at most $pX^{-\gamma}$.

**Theorem.** If the number of clean triples is $o(X/L)$ along some sequence, there is a subsequence and a fixed choice of rule such that for every sufficiently small fixed $\epsilon$ as above a positive proportion of the seeds have the following property. On $\gg_\epsilon L$ dyads $[P,2P)$ each, they select $\gg_\epsilon P/\log P$ primes and only $o_\epsilon(P/\log P)$ split primes, uniformly. The constants may depend also on the subsequence. The very same seed works on all these dyads.

**Proof.** Take the subsequence and rule $W$ in the [proof of Theorem 2](prime-forecast.md#a-one-sided-test-on-prime-names), so
$$
              \sum_p W(p)\gg H,\qquad \sum_{p\in S} W(p)=o(H).       \tag{1}
$$
For the upper bound $M(p)\ll_{\epsilon,\gamma} H/p$ use the [sieve of (3)](prime-forecast.md#separating-the-two-primes) on each of the three progressions, with cutoff $X^{\min(\epsilon,\gamma/100)}$.

For a matching lower bound, choose a fixed sufficiently small $\epsilon_0>0$ depending on $\gamma$. If $\epsilon\le\epsilon_0$, the fundamental lemma at level $X^{\gamma/3}$ gives $M(p)\gg_{\epsilon,\gamma} H/p$ uniformly. Indeed there are three distinct roots at every inert prime through $Z$, and $p$ is coprime to that sieve. The progression has length $\asymp X/p\gg X^\gamma$, giving a power saving over the level errors. It suffices to prove the theorem with this small $\epsilon$ convention. For larger requested cutoffs one can ignore the labels between $X^{\epsilon_0}$ and $X^\epsilon$ in the preliminary sieve, then use those supplied answers on the sampled row.

With a uniform seed the probability of selecting $p$ is $W(p)/M(p)+O(M(p)/X^3)$, since each row occurs for a fraction $1/M(p)+O(X^{-3})$ of the seeds. The expected selected reciprocal mass is $\gg_{\epsilon,\gamma}1$ by (1), and the expected selected split reciprocal mass is $o_{\epsilon,\gamma}(1)$. Indeed $\sum 1/p=O(1)$ in the stated range and $M(p)\le 2X$. The first mass is bounded above by an absolute constant. A positive proportion of seeds give at least half the lower bound for its mean. All but a vanishing proportion have split mass tending uniformly to zero by Markov's inequality. Intersect the two sets of seeds, then apply the dyad argument of [Theorem 2](prime-forecast.md#a-one-sided-test-on-prime-names) to each. This proves the theorem. ∎

## Separating even the queried primes

For each fixed sufficiently small $\epsilon$ the same conclusion holds after these extra requirements, for suitable choices fixed on a further subsequence.

* The number of queries is fixed. Each queried prime divides a specified one of the three shifts.
* The tested prime and the successive queries in decreasing order of size lie in prescribed intervals of logarithmic exponents. All these intervals have pairwise distances bounded below by a positive constant.

To verify this, first work with the total successful row count $\sum W(p)$ in (1). Each row can contribute at most once. The only possible near coincidences left are between two query primes in $(Z,y]$. For two distinct such primes $q,r$ the number of contributing rows is $O(H/(qr))$ by the same upper sieve on one progression used [below the square root](prime-forecast.md#separating-the-two-primes), with at most nine assignments and $qr\le X^{1/2}$. Thus the cost of $|\log(q/r)|\le \alpha L$ for any such pair is $O_\epsilon(\alpha H)+o_{\epsilon,\alpha}(H)$ by Mertens. Choose $\alpha<\gamma$ sufficiently small and fixed. All contributions with no close pair still have mass $\gg H$. Partition the exponent range into fixed intervals of length at most $\alpha/4$. There are only finitely many assignments of the query count, sites and intervals, so one retains $\gg H$ on a subsequence. Its split cost can only decrease. Use the proof of the theorem with this restriction on the sampled row, keeping the list of $M(p)$ preliminary rows unchanged.

The eligible primes and the tuple of smaller primes attached to each of them can therefore be drawn up from the preliminary table and the seed, with no further use of the splitting field. On a positive fraction of a dyad, a prescribed bounded tuple consists entirely of split primes while its larger partner is inert, with negligible contamination by partners splitting as well. Excluding this behavior for the actual Frobenius labels is still required. An arbitrary tuple of small primes could encode information about its partner. The restricted arithmetic form of the tuple assignment matters here.
