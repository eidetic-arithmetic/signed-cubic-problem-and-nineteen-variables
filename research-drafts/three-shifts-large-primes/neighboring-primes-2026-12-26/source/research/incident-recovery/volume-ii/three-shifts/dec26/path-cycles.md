# Closed paths with no endpoint readings and no repeated large primes

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Entire-part changes](path-mean-bound.md) · [Open paths](free-paths.md) · [Checks](check_path_cycles.py)

A trace removes **both endpoint readings**. The only test beyond a fixed small power of the height is at the same site $C$ at every step. The path closes at the starting integer and has length comparable to $\log X$. All tested integers and all changing divisors have pairwise disjoint supports above $\exp((\log X)^{3/4})$. Every step is nontrivial.

The issue with a trace is the cost of a collision relative to a signed sum. We give a relative bound for deleting all collisions. Multiply the entries by independent complex variables of first moment one and all higher analytic moments zero. Averaging a product deletes its repeated primes exactly. In the high Schatten moment of the **change** of matrix, on the other hand, every row must share a prime with another row. This much stronger restriction pays for the trace dimension.

## Statement

Use the parameters of [the entire-part construction](path-mean-bound.md#parameters-and-statement) with **no initial sieve**. For clarity $X<t\le2X$, $t\equiv3\pmod {108}$, $n_i=(t-i)/(3-i)$ for $i=0,1,2$, $L=\log X$. Let $N$ be the number of rows. Put $Z=X^\zeta$, $P=Z^{1/2}$ for a sufficiently small fixed $\zeta>0$. Write $\rho$ for complete avoidance of inert primes outside six in $\mathbb Q(\sqrt[3]2)$, and $\rho_Z$ for avoidance through $Z$. Fix a permutation $A,B,C$ of the sites and set
$$
       n_i=m_i g_i\quad (i=A,B)
$$
with $g_i$ the entire part through $P$ on **all** primes. Call a row eligible at $i$ when
$$
           P^{1/5}\le M_i=X/((3-i)m_i)\le P^{3/5}.
$$
Write $E_i$ for that indicator. At $i$ kill an ineligible row, and on an eligible row draw uniformly among rows having the same $m_i$. This is an unrestricted integer in the full interval for $g'_i$ in its unit class modulo $108/(3-i)$, since the interval has length $M_i$ and lies below $P$. Write $K_i$ for the matrix of the step. These are symmetric orthogonal projections for counting measure. Every eligible fiber contains $\asymp M_i$ rows.

Put
$$
 \begin{aligned}
   a_C&=\frac{\sum_t \rho(n_C)}{\sum_t\rho_Z(n_C)},\\
   F(t)&=E_A E_B\rho(g_A)\rho(g_B)
                   (\rho(n_C)-a_C\rho_Z(n_C)),\\
   S&=K_A M_F K_B ,
 \end{aligned}                                                       \tag{1}
$$
where $M_F$ denotes multiplication. All sums for $a_C$ use the unconditioned progression. We have $0<a_C\le1$ for large $X$.

Take $n=2\lfloor L\rfloor$ steps. Start uniformly on the progression and change at $B,A,\ldots,B,A$ in that order. Write $t_0,\ldots,t_n$ for the rows. Stopped paths have zero weight. Form the signed average
$$
        T_n=\mathbb E\left[\mathbf1_{t_n=t_0}
                             \prod_{j=0}^{n-1} F(t_j)\right].
                                                                    \tag{2}
$$
There is no renormalization upon closure. For $T_n^*$ impose both of these further requirements, writing $Q=\exp(L^{3/4})$.

* At every row the part through $Q$ of each of $n_A,n_B,n_C$ is at most $P^{1/10}$.
* The $3n$ integers $g_A(t_j),g_B(t_j),n_C(t_j)$ for $0\le j<n$ have pairwise disjoint sets of prime factors above $Q$.

**Theorem.** Unconditionally $T_n\ge0$ and for fixed positive constants $c_0,C_0$,
$$
  T_n^{1/n}\le C_0/L,\qquad
  |T_n^*-T_n|\le
       \left(T_n^{1/n}+e^{-c_0 L^{1/4}}\right)^n-T_n.                \tag{3}
$$
If the strict clean count is $o(X/L)$ along a sequence, then for a fixed $c>0$ on that sequence
$$
                 T_n^{1/n}\ge c/L,\qquad T_n^*=(1+o(1))T_n .         \tag{4}
$$
In particular the signed sum surviving these deletions is positive under failure. A bound $|T_n^*|^{1/n}=o(1/L)$ would suffice for the strict lower bound. The estimates hold with $n=2\lfloor d L\rfloor$ for any fixed $d>0$, with constants allowed to depend on $d$.

On the retained contributing cycles the $n$ rows before closure are all distinct. Each move is the homothety $t'=i+(g'_i/g_i)(t-i)$ with numerator and denominator of the reduced ratio exceeding $P^{1/11}$. The full composite has slope different from one. It has the starting integer as its unique fixed point. Closure here does not ask for the identity affine map.

## The operator and the clean atom

The expansion by matrix entries gives
$$
        N T_n=\operatorname{Tr}((SS^*)^{n/2})=\|S\|_{S^n}^n.        \tag{5}
$$
Here $\|S\|_{S^n}$ is the Schatten norm, the $\ell^n$ norm of its singular values. Indeed $K_i^2=K_i$ and cyclicity reduce the trace to the product of alternating $M_F K_B$ and $M_F K_A$. In particular the signs of the readings have been kept.

For an upper bound, $F\ne0$ requires simultaneous avoidance at all three sites through $P^{1/1000}$. In a fiber of either pivot $i$, all the primes up to this limit outside six are coprime to $m_i$. Each inert prime excludes three distinct residues of the free integer. The ordinary upper sieve at level $P^{1/20}$ on this interval of length at least $P^{1/5}$ gives probability $O(1/L)$ by Mertens, as in [the fiber sieve](path-mean-bound.md#counting-the-paths-with-no-single-hit). Thus $K_i|F|\le C/L$ at every row. Both the absolute row and column sums of $S$ are at most $C/L$. The Schur bound and (5) prove the upper bound.

For a lower bound take $v_i=E_i\rho(m_i)$ for $i=A,B$. Each is fixed by the corresponding $K_i$, with norm at most $\sqrt N$. Thus
$$
 \frac1N\langle v_A,Sv_B\rangle
    =\mathbb E\left[E_A E_B\rho(n_A)\rho(n_B)
                         (\rho(n_C)-a_C\rho_Z(n_C))\right].          \tag{6}
$$
The [eligible clean-pair bound](path-mean-bound.md#positivity-and-the-lower-bound-under-failure) gives $\gg X/L$ rows in the subtracted count before the multiplier, and $a_C\gg1$ by the one-site clean count and the multiplicative upper bound. Under failure the positive term is $o(1/L)$. Consequently $\|S\|_{\rm op}\gg1/L$. Equation (5) gives $T_n^{1/n}\ge N^{-1/n}\|S\|_{\rm op}\gg_d 1/L$. The logarithmic length is what makes this dimension cost bounded.

## Controlling the parts through the deletion threshold

First put $F'=F$ on the rows passing the first deletion, zero elsewhere. Write $S'=K_A M_{F'} K_B$. We show
$$
                     \|S'-S\|_{\rm op}\le e^{-c_2 L^{1/4}}.         \tag{7}
$$
In a fiber at either pivot, if any site has part through $Q$ above $P^{1/10}$, it has a divisor $b$ supported through $Q$ in $(P^{1/10},P^{1/10}Q]$ by multiplying one prime at a time. For that site the condition fixes one residue of the available label modulo $b$, or is impossible. The fixed factors at two and three are harmless since every $n_i$ is a unit there, and $m_i$ has no prime through $P$. Since $b<M_i$ for large $X$, this costs $O(1/b)$. For $\gamma=1/\log Q$ the sum of the costs is at most
$$
            O\left(P^{-\gamma/10}
                     \prod_{p\le Q}(1-p^{\gamma-1})^{-1}\right)
                              \le e^{-c_2 L^{1/4}}
$$
after adjusting $c_2$. Indeed the product is $O(\log Q)$ by Mertens and $\sum_{p\le Q}\log p/p\ll\log Q$. This gives the row and column bounds for (7). In particular $N^{-1/n}\|S'-S\|_{S^n}$ has the same bound.

## Deleting all the repeated primes from the trace

For each row $t$ let $J(t)$ consist of primes above $Q$ in $g_A(t)g_B(t)n_C(t)$. No prime there occurs in two of these factors. We have $|J(t)|\le D=\lceil 5L^{1/4}\rceil$ by size. The following estimate holds in **either** fiber, also at the initial uniform row.
$$
         \Pr(q\in J(t))\ll Q^{-1}+P^{-1/5}\qquad(q>Q).             \tag{8}
$$
For the pivot factor $g_i$ this is divisibility of the free integer. For a nonpivot factor it imposes at most one residue of that integer, or is impossible if $q\mid m_i$. A nonpivot cannot hit in that case since the sites differ by one or two.

For each prime above $Q$ through $2X$, choose independently $z_q=2e^{i\theta_q}$ with angle density $(1+\cos\theta)/(2\pi)$ on the circle. Thus $\mathbb E z_q=1$ and $\mathbb E z_q^k=0$ for every integer $k\ge2$. Set
$$
 W(t)=\prod_{q\in J(t)}z_q,\qquad
 S_z=K_A M_{F' W} K_B,\qquad B_z=S_z-S'.
$$
Writing $\mathsf T$ for transpose **without conjugation**, expansion as in (5) now gives exactly
$$
           N T_n^*=\mathbb E_z\operatorname{Tr}
                           ((S_z S_z^{\mathsf T})^{n/2}).            \tag{9}
$$
A prime appearing at two or more rows gives zero. Those appearing once give one.

To bound the change, use the **adjoint** in
$$
  N^{-1}\mathbb E_z\|B_z\|_{S^n}^n
            =N^{-1}\mathbb E_z\operatorname{Tr}((B_z B_z^*)^{n/2}).
$$
In the expansion every row carries $F'(t)(W(t)-1)$ or its conjugate. A row whose $J(t)$ meets no other $J$ gives zero by independence and centering. Thus every row must share a prime with another row. The absolute product is bounded by $(1+2^D)^n$.

Expose the rows in their path order. Call a row charged when its set meets the union of all **earlier** sets. At least $n/(D+1)$ rows must be charged. Indeed each uncharged row contains a prime that occurs later. Choose one such prime and assign this row to its first later occurrence. The later row is charged. All the assigned primes from uncharged rows are distinct since none could already have appeared. Each charged row receives at most $D$ assignments.

Given any history, (8) bounds the probability of a charge by $C n D(Q^{-1}+P^{-1/5})$. Ignore closure and sum over the choices of charged rows. Consequently
$$
 \begin{aligned}
 \left(N^{-1}\mathbb E_z\|B_z\|_{S^n}^n\right)^{1/n}
 &\le 2(1+2^D)
         \big(C n D(Q^{-1}+P^{-1/5})\big)^{1/(D+1)}\\
 &\le \exp(-c_3 L^{1/2}) .                                         \tag{10}
 \end{aligned}
$$
Only the difference matrix required cancellation in this estimate. The signed trace in (5) has been kept intact.

By (7), (10) and the triangle inequality,
$$
     \left(N^{-1}\mathbb E_z\|S_z-S\|_{S^n}^n\right)^{1/n}
                          \le e^{-c_0 L^{1/4}}=:\epsilon_X .
$$
Expand (9) around $S$ and its transpose, and remove the unchanged term (5). For a term with $j$ changes, Schatten Hölder for the $n$ factors and ordinary Hölder for the expectation give absolute value after division by $N$ at most
$$
                  (T_n^{1/n})^{n-j}\epsilon_X^j.
$$
Transposition preserves singular values. The binomial sum proves (3), and $nL\epsilon_X=o(1)$ gives the relative assertion in (4).

Finally the first deletion and (1) ensure that the part above $Q$ of each moving label exceeds $P^{1/11}$, since the label is at least $P^{1/5}-1$. These parts are disjoint among all the changing labels on the cycle. In fact each $g_A(t_j)$ and each $g_B(t_j)$ is used once, on the incident edge of its pivot. This proves the reduced-size assertion and prevents cancellation of all primes above $Q$ from the product of the step ratios. A repeated row would repeat its large primes, so the rows are distinct as claimed. $\square$

This leaves a signed correlation around actual cycles. The only reading beyond $Z$ in their weights is $\rho(n_C)$ at the single interior site, with the exact center in (1). The moment estimate (10) removes the entire contribution of collisions up to the relative error in (4). It does not control the sign on the cycles that remain.
