# Simple cycles on both cofactor sets, with all prime repetitions removed above a log power

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The signed trace and its two projections](path-cycles.md) · [Checks](check_cycle_cofactors.py)

In the [closed path test](path-cycles.md#statement) one can include **the retained cofactors themselves** in the disjointness condition. The same argument reduces the cutoff for repeated primes to a fixed power of the logarithm. In particular the cycle is simple on the bipartite graph of cofactors. No proper segment of its affine maps can carry one of the three sites to another, except a single step fixing its own pivot.

A cofactor can have a prime with conditional probability one at its pivot. We put the random multiplier for a cofactor on its **edge** and estimate the centered change between two successive copies of the original operator. This exposes each marked cofactor from the opposite pivot. For short labels and the interior reading we use a stronger count of the number of primes that must repeat, including several primes assigned to the same later row.

## The additional deletions

Keep all notation of [the signed trace](path-cycles.md#statement), with $n=4\lfloor dL/2\rfloor$ for any fixed $d>0$. In particular $N$ is the number of rows, $L=\log X$, $P=X^{\zeta/2}$, $n_i=m_i g_i$ at each pivot with $g_i$ the whole part through $P$, $S=K_A M_F K_B$ and
$$
                T_n=N^{-1}\operatorname{Tr}((SS^{\mathsf T})^{n/2}).
$$
Here $\mathsf T$ denotes plain transpose and $S$ is real. Let $Q=L^B$ with a sufficiently large fixed $B$. Define $T_n^\#$ as the signed average in [equation (2)](path-cycles.md#statement) with the following restrictions.

* At each row each of $n_A,n_B,n_C$ has part through $Q$ at most $P^{1/10}$, and the number of primes above $Q$ in $g_Ag_Bn_C$ is at most $D=\lceil K\log L\rceil$.
* The following $4n$ integers have pairwise disjoint sets of primes above $Q$:
  the three $g_A(t_j),g_B(t_j),n_C(t_j)$ at each row $0\le j<n$, and the common cofactor of the pivot at each of the $n$ edges including the closing edge.

Here $K$ is a sufficiently large fixed constant chosen before $B$. Equivalently for the second restriction, over all three sites at all rows the only repetitions above $Q$ are the necessary ones in a common pivot cofactor on a single edge.

**Theorem.** With $\tau=T_n^{1/n}$,
$$
               |T_n^\#-T_n|\le L^{-10}\max(\tau,L^{-2})^n .         \tag{1}
$$
Thus if the strict count is $o(X/L)$ on a sequence then there $T_n^\#=(1+o(1))T_n$ and $c/L\le\tau\le C/L$. In particular $|T_n^\#|^{1/n}=o(1/L)$ suffices for the strict lower bound.

On every retained contributing cycle each visited $A$ cofactor and each visited $B$ cofactor occurs on just one edge. In the bipartite graph these are the vertices, and the rows join their two cofactor vertices. There is no repeated vertex before closure in this description. Each move in the row description is a homothety
$$
                        t'=i+(g'_i/g_i)(t-i).
$$
Its reduced numerator and denominator exceed $P^{1/11}$. On a segment of length $1$ through $n$ there is no affine incidence taking a site $a\in\{0,1,2\}$ to a site $b\in\{0,1,2\}$ except for length one with $a=b$ the pivot.

## Truncation and labels at a row

Write $\|A\|_{p,N}=(N^{-1}\operatorname{Tr}|A|^p)^{1/p}$, with $\|\cdot\|_{\infty,N}$ the operator norm. Set $F^\flat=F$ on rows satisfying the first restriction, zero elsewhere. Then
$$
                 \|K_A M_{F-F^\flat}K_B\|_{\infty,N}\le L^{-110}.
                                                                    \tag{2}
$$
For the parts through $Q$ the [small-part estimate (7)](path-cycles.md#controlling-the-parts-through-the-deletion-threshold) gives $O(\log Q)\exp(-(\log P)/(10\log Q))$ in either fiber. For the number of prime factors choose a small fixed $\delta>0$ with $X^\delta<P^{1/10}$. If the cutoff $D$ fails then one of the three indicated labels has at least $D/3$ distinct prime factors. The product of its smallest $k=\lfloor\delta D/10\rfloor$ such primes is at most $X^\delta$ by comparing the mean of their logs with that of all its prime factors. For a pivot label in its own fiber a prescribed product $b$ costs $O(1/b)$ by divisibility of the free integer. At a nonpivot the same holds by the single residue, or the event is impossible if $b$ shares a prime with the pivot cofactor. All these primes exceed $Q$. Thus the cost in either fiber is
$$
        \ll \frac{(\sum_{p\le 2X}1/p)^k}{k!}\le L^{-120}
$$
for $K$ sufficiently large. The Schur bound gives (2).

Use the independent variables $z_q=2e^{i\theta_q}$ with angle density $(1+\cos\theta)/(2\pi)$ of [the trace deletion](path-cycles.md#deleting-all-the-repeated-primes-from-the-trace) for $Q<q\le2X$ prime. Write $J(t)$ for the set of such primes in $g_Ag_Bn_C$ if $F^\flat(t)\ne0$, and the empty set otherwise. Form
$$
      W(t)=\prod_{q\in J(t)}z_q,\qquad
      U_z=K_A M_{F^\flat W} K_B .
$$
We claim
$$
             (\mathbb E_z\|U_z-S\|_{n,N}^n)^{1/n}\le L^{-100}.        \tag{3}
$$

We need the following uniform conditional estimate in either fiber for $j$ distinct primes above $Q$, $1\le j\le D$. The probability that all $j$ lie in $J(t)$ is at most $(C/Q)^j$. If one prime exceeds $Q^j$, apply just its one-residue bound $O(Q^{-j}+P^{-1/5})$, allowing the three choices of site. Otherwise the product of the primes is at most $Q^{j^2}=X^{o(1)}$. For each of the at most $3^j$ assignments, CRT gives one residue of the free label or an impossible event. In particular, a prime of the pivot cofactor cannot be in $J(t)$ because that cofactor is coprime to the pivot label and its primes cannot hit another site. The product is at least $Q^j$ and the interval length is at least $P^{1/5}$, proving the bound. The initial uniform row satisfies the same estimates.

By (2) it suffices to estimate the centered matrix $U_z-K_A M_{F^\flat}K_B$. As in [the adjoint expansion (10)](path-cycles.md#deleting-all-the-repeated-primes-from-the-trace), in the $n$-th Schatten moment of this matrix every row has to share a prime from its $J$ with another row. The absolute weight costs at most $(1+2^D)^n$. Record all pairs consisting of a row and one of its primes already seen earlier. There must be at least $n/2$ records. Indeed each row with no record can assign one of its primes to its first later occurrence. These assignments give distinct records, while the number of rows with a record is at most the number of records.

There are at most $(D+1)^n$ possible lists of record counts per row. Given the past, $j$ records at the current row can be witnessed by at most $(nD)^j$ choices of primes, with total conditional cost at most $(CnD/Q)^j$. Discard closure in taking this upper bound. The normalized moment to the power $1/n$ is therefore at most
$$
                  (1+2^D)(D+1)(CnD/Q)^{1/2}\le L^{-110}
$$
for $B$ sufficiently large in terms of $K$. This proves (3).

## Marking a retained cofactor once per edge

Let $D_{i,z}$ be diagonal with entry $\prod_{q\mid m_i} z_q$ over distinct primes, $i=A,B$. For large $X$ every such prime is above $P>Q$, and $m_i$ has at most a fixed $D_0=\lceil4/\zeta\rceil$ distinct primes. Write $G_i=D_{i,z}-1$. These diagonal matrices commute with $K_i$ because their entries are constant on its fibers. We have $\|G_i\|_{\infty,N}\le 1+2^{D_0}$. By plain transpose and $\mathbb E z_q^j=\mathbf1_{j=1}$ for integers $j\ge1$,
$$
 T_n^\#=N^{-1}\mathbb E_z\operatorname{Tr}
                ((U_z D_{B,z} U_z^{\mathsf T} D_{A,z})^{n/2}).      \tag{4}
$$
Indeed $K_i D_{i,z}K_i=D_{i,z}K_i$, so the mark occurs once on a whole edge. All appearances of a prime, whether in a short divisor, a $C$ reading or a pivot cofactor, use the same variable.

For a centered edge mark the following stronger estimate holds, with $p=n/2$ even:
$$
  (\mathbb E_z\|S^{\mathsf T}G_A S\|_{p,N}^{p})^{1/p}
       +(\mathbb E_z\|S G_B S^{\mathsf T}\|_{p,N}^{p})^{1/p}
                 \le e^{-c_0 L}.                                    \tag{5}
$$
We prove the first term. Expand the adjoint moment by the same projections. It is a sum around the original $n$-step cycle, with $F$ at each row and a centered mark or its conjugate on every $A$ edge. There are $p$ such edges. Each of their common cofactors must share a prime with another marked cofactor. Otherwise the corresponding centered expectation vanishes, since $F$ is deterministic. The absolute product of the marks costs at most $(1+2^{D_0})^p$.

Begin the exposure immediately before the first $A$ step and read each $A$ cofactor on its departing row. Every later reading is obtained after a step at $B$. Given the history before that $B$ step, a specified prime $q>P$ in the new $A$ cofactor costs $O(P^{-1/5})$: it requires one residue of the free $B$ label or is impossible. Thus the chance to meet any earlier marked cofactor is $O(pD_0 P^{-1/5})$. As in the [first collision count](path-cycles.md#deleting-all-the-repeated-primes-from-the-trace), at least $p/(D_0+1)$ of the marked cofactors must meet an earlier one, by assigning each fresh cofactor to a later occurrence of one of its primes. Ignoring closure and summing over choices, the normalized $p$-th root costs at most
$$
                 2(1+2^{D_0})(CpD_0 P^{-1/5})^{1/(D_0+1)}.
$$
This proves the asserted exponential gain. Reverse the two pivots for the other term.

## Combining changes on adjacent edges

In (4) expand every $U_z$ around $S$, every transposed copy around $S^{\mathsf T}$ and every diagonal around the identity. In a term let $e$ be the number of changed matrix factors among the $n$ copies of $S,S^{\mathsf T}$, and $v$ the number of centered diagonals among the $n$ intervening positions.

At least $v-2e$ centered diagonals have unchanged neighbors on both sides. Among them choose $j$ pairwise nonadjacent positions with $3j\ge v-2e$, by taking a position and deleting it and its two neighbors until none remain. Their triples of factors are disjoint and have the form in (5). Other diagonals cost at most $C_1=1+2^{D_0}$. By normalized Schatten Hölder, then ordinary Hölder for the expectation, the term has absolute value at most
$$
       C_1^v \tau^{n-e-2j} L^{-100e}\exp(-c_0 Lj).
$$
The exponents in Hölder are $n$ for single matrix factors, $n/2$ for the chosen triples and infinity for the remaining diagonals. Independence between the changes is unnecessary.

With $a=\max(\tau,L^{-2})$, the last display divided by $a^n$ is at most
$$
         C_1^v L^{-98e}(L^4 e^{-c_0 L})^j
                         \le L^{-20(e+v)}
$$
for large $X$, since $e+v\le3(e+j)$. Summing all terms except the original one costs at most $a^n((1+L^{-20})^{2n}-1)$, proving (1). The dimension bounds and the strict implication follow from [the closed trace theorem](path-cycles.md#statement), whose proof applies unchanged with $n/L\to2d$.

## Affine incidences

Every retained cofactor is larger than one and has all its primes above $P$, so two distinct edges cannot have the same cofactor. Each moving divisor has part above $Q$ exceeding $P^{1/11}$, as in the [closed trace proof](path-cycles.md#deleting-all-the-repeated-primes-from-the-trace). This proves the reduced-ratio assertion. Both pivot labels on every row contain primes above $Q$, so repeating a row at two indices before closure would also violate disjointness.

If a segment from $t_j$ to $t_l$ carries site $a$ to site $b$, then
$$
                     D'(t_l-b)=D''(t_j-a),
$$
where $D',D''$ are products of the departing and arriving labels. For $a=A$ or $B$ any prime of $m_a(t_j)$ is above $P$ and cannot divide $D'$. For $a=C$, any prime above $Q$ of $n_C(t_j)$ is likewise absent from $D'$ by the disjointness of row labels. Such a prime exists by the small-part cutoff. Thus a prime above $Q$ must occur at both indicated sites. On a proper segment this is possible only across the common edge of that pivot, including the possibility of going the long way round the cycle between the two incident rows.

For this last possibility, the short label $g_a(t_j)$ has a prime above $Q$. It cannot divide $D'$ because the only edge that uses that label is the omitted edge, and all other labels are disjoint from it above $Q$. It also cannot divide $t_l-b$ because the two pivot labels are disjoint there and the pivot cofactor has primes above $P$. This excludes the long way round. On the full cycle both sites must be the same by the disjointness within a row. The composite already fixes the starting integer and has slope different from one by the disjoint large prime supports of all ratios. Thus it fixes no site. This proves all the incidence assertions. $\square$

The cofactor tests in this proof are used to remove repetitions. The signed weight on the resulting simple cycles is still precisely (1) of [the closed trace](path-cycles.md#statement). Establishing cancellation at that one interior site remains open.
