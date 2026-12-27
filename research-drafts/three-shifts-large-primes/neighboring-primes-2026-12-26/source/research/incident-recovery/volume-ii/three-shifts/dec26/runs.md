# Arbitrarily long runs of single-prime repairs in a finite family

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Fixed-depth repairs](refresh.md#histories-with-changes-of-sign) · [Permanent block repairs](core.md#statement)

Fix a positive integer $d$. If the triple lower bound fails, one can make **$d$ consecutive single-prime repairs, one block repair, then repeat indefinitely at that same $X$**. Every single-prime step permits any inert prime present, including one below the square root. At the block step any failed site may be chosen, and there are several choices of an actual large factor to retain there. The proof allows $d$ to be as large as desired before choosing the small powers and taking $X$ large.

The key to repetition is to bound the cost of losing *every* possible retained factor by a square. A linear propagation of exceptional sets suffices for any preassigned finite depth, but can amplify the loss after repeated use.

## The theorem

Use the [profile and prime notation](core.md#statement), $z=X^{2/5}$, and put $M_{\mathbf m}=H\nu(\mathbf m)$. Fix integers $d,k\ge1$, $B>0$ and $0<\rho<1/100$ sufficiently small in terms of $k$. Let $\eta>0$ be sufficiently small, then $\kappa$, then $\delta$, and write $\mathcal B=T\cap(X^\eta,X^\rho]$. Use $Y=X^\delta$ and $h=L^{-B}$.

**Theorem.** Suppose the count of strictly clean triples is $o(H)$. Outside a set of $\nu$-mass $o(1)$ among profiles with $D\le X^{\kappa/2}$, there are $\gg M_{\mathbf m}$ starting parameters with this exact profile on which the following procedure works. At every stage the parameter belongs to the given interval and progression, the complete profile stays unchanged, there is at least one inert factor and all such factors exceed $z$.

1. Make $d$ single-prime moves. At each one choose **any** inert prime $p$ at any site $i$. Keep $n_i/p$ fixed and replace $p$ by one split prime $q$ in its logarithmic interval of length between $h$ and $2h$, in the same class modulo $Q_i$. There are $\gg W_J\pi_{m_i}((m_j)_{j\ne i})$ choices as in [Theorem 2](refresh.md#a-change-of-the-two-neighboring-parts).
2. Choose **any** failed site $i$. At least $k$ distinct primes $a\in\mathcal B$ dividing $n_i$ are available. For each, keep $m_i a$ and replace the remainder by a clean product $bq$, where $b\le X^{1/10}$ is $Y$-rough and $q>X^{4/5}$ is an allowed prime. There are $\gg M_{\mathbf m}/a$ distinct resulting parameters.

Repeat these two steps. Every counted choice permits all remaining steps, even if future marks and sites are chosen adaptively. In particular the finite graph on parameters with a phase modulo $d+1$ has a closed directed walk with at least $X^{1-\rho-\kappa/2-o(1)}$ distinct parameters **at phase zero**. The constants in the theorem may depend on all fixed parameters.

## Counting the block repairs

Fix a profile and write $M=M_{\mathbf m}$. For site $i$ and $a\in\mathcal B$ define its row to consist of the parameters of the prescribed shape $n_i=m_i a b q$ in step 2, passing through $z$ at all sites, with this profile. Include clean parameters for now. Restrict $b$ to allowed prime factors, and require at most $R=C_0(1+\log(\rho/\eta))$ prime factors of $b$ from $\mathcal B$, counted with multiplicity. Use an integer ceiling and a sufficiently large absolute $C_0$. Write $N_i(a)$ for the resulting row count.

For an absolute $c>0$, independently of the small parameters,
$$
   \sum_{\mathbf m}\sum_{i,a} (c M/a-N_i(a))_+\ll_A XL^{-A}         \tag{1}
$$
for every $A$. Each destination is counted in at most $3(R+1)$ rows.

Indeed apply the [one-prime estimate](refresh.md#counts-after-deleting-one-prime) as in [the row calculation](core.md#counting-a-row), with exposed $u=a b$. The deleted prime is in the class fixed by $(m_i a b)^{-1}\bmod Q_i$, using the allowed type of that sign. The prime is automatically above $X^{4/5}$ by the height window. Each $u$ is used at most $R+1$ times for each site. The lower main term before summing $b$ is $\gg\delta^{2/3}M/(ab)$. We have
$$
                        \sum_b 1/b\gg\delta^{-2/3} .
$$
To see this take independent geometric exponents at allowed primes in $(Y,X^\lambda]$ with probabilities $(1-1/p)p^{-j}$ for $j\ge0$, where $\lambda>0$ is an absolute small constant. The expected logarithm of the product is $O(\lambda L)$, while the expected total multiplicity in $\mathcal B$ is at most $1+\log(\rho/\eta)$ for large $X$. By Markov both bounds on $b$ hold together with probability at least $1/2$ for the stated choices. The reciprocal product is $\asymp(\lambda/\delta)^{2/3}$ by Chebotarev–Mertens. This proves (1). Each destination determines $q$ and leaves at most $R+1$ choices for $a$ at each site, proving the multiplicity bound.

## Counting losses in the same profile

Let $U$ consist of all parameters of the exact profile passing the three tests through $z$. Constants below can depend on $d,k,B,\rho$ but are independent of the successive small parameters $\eta,\kappa,\delta$. There is an absolute $c_1>0$ with
$$
                          c_1 M\le |U|\ll M .                        \tag{2}
$$
Start on the progression of modulus $108D$. The exactness tests cost the usual survival product $D\nu(\mathbf m)$. Use the fundamental lemma through $Y$ at level $X^\kappa$ on those allowed-prime tests and the linear sieve at level $X^{1-3\kappa}$ on the inert tests. Its lower parameter tends to $5/2$, where the linear lower function is positive. Combine the bounds by the two-sieve inequality in the [profile proof](../sign-profile.md#proof-of-the-profile-inequality). The inert survival product is comparable to the one at $X^{1/4}$. The CRT errors $O(X^{1-2\kappa+o(1)})$ are negligible even at the smallest retained $M$, which is $\gg X^{1-\kappa/2}/L^3$.

Write $J_0=1+\log(\rho/\eta)$. At any one site $i$ in $U$ the following bounds hold:
$$
 \begin{aligned}
 \#\{t:\#\{a\in\mathcal B:a\mid n_i\}< k+1\}
       &\ll_k M J_0^k(\eta/\rho)^{1/2},\\
 \#\{t:a a'\mid n_i\}&\ll M/(a a')\quad(a\ne a'\text{ in }\mathcal B).
 \end{aligned}                                                        \tag{3}
$$
For the first fix the at most $k$ distinct primes present, of product $e$. Take $(k+1)\rho<1/10$ and $\rho$ sufficiently small for the upper sieve below. On the resulting progression of length comparable to $X/(De)$ sieve the exact allowed tests and the inert tests to a small fixed power beyond $Y$, and forbid every other prime of $\mathcal B$ at $i$. At each of the chosen primes there is no additional test. The cost for the last exclusions by Mertens is $O((\eta/\rho)^{1/2})$ uniformly after omitting at most $k$ primes. The upper sieve at level $X^{1/3}$ gives $O(M(\eta/\rho)^{1/2}/e)$ since its dimension is bounded by three. Sum over the products $e$ by the harmonic prime bound. The second estimate uses $e=aa'$ and drops the additional exclusions. This same argument with no $e$ on boundary strips of total length $O(hX)$ gives $O(hM)$.

There is a further useful consequence of the [single-prime comparison](refresh.md#a-change-of-the-two-neighboring-parts). Partition $(z,X^{1-2\eta}]$ into the intervals of the theorem. For any set $F\subseteq U$, all but at most
$$
                  C_1 |F| + E_{\mathbf m}                             \tag{4}
$$
parameters of $U$ admit the indicated number of moves outside $F$ at **each** inert mark within the partition satisfying the whole-interval height restriction. Here $C_1$ is absolute and $\sum_{\mathbf m} E_{\mathbf m}\ll_A XL^{-A}$ for any $A$. The same $E_{\mathbf m}$ works for every $F$. Indeed the unchanged-pair proof of Theorem 2 uses just the two positive-deficit sums in (1) of that note, and each deleted destination occurs in at most nine relevant rows. Separate these deficits by the exact profile before summing. For the omitted upper tail we have
$$
        \#\{t\in U:\exists\, p>X^{1-2\eta},\ p\mid n_i\}
                     \ll M\eta^{2/3}.                                \tag{5}
$$
Indeed write $n_i=m_i b p$, with $b\ll X^{2\eta}$ $Y$-rough and clean. For each $b$ the prime-variable upper sieve of [the row bound](core.md#contamination-from-a-different-site), without any extra neighbor divisor, gives $\ll\delta^{2/3}M/b$. The proof needs only that $b$ be $Y$-rough and free of small inert factors, and that $X/(Db)$ leave a fixed power for sieving. Sum by the product over allowed primes in $(Y,3X^{2\eta}]$, which is $O((\eta/\delta)^{2/3})$.

## Returning to the first phase

Discard profiles of total $\nu$-mass $o(1)$ so that the initial clean count in $U$, the quantity $E_{\mathbf m}$ and the row deficits from (1) at this profile are all $o(M)$. This follows by Markov and the assumed failure. Let $F_*$ be the union of the clean parameters in $U$, the two strips of width $4hX$ at the endpoints and the upper tails in (5). Thus $|F_*|/M\ll\eta^{2/3}+o(1)$.

For a set $F$ forbidden at phase zero, call $(i,a)$ lost if fewer than $cM/(2a)$ members of that row lie outside $F$. By (1) and the multiplicity bound,
$$
              \sum_{(i,a)\ \mathrm{lost}}\frac1a
                    \ll J_0 |F|/M +o(1).
$$
At the block phase forbid $F_*$ and any parameter having fewer than $k$ usable primes at a failed site. By (3), except at cost $O_k(MJ_0^k(\eta/\rho)^{1/2})$, that site has at least $k+1$ distinct primes in the band. Hence at least two distinct lost primes must divide it. Summing the second line of (3) over lost pairs costs
$$
                         \ll M (J_0 |F|/M+o(1))^2 .
$$
This is the quadratic dependence needed for repetition.

Work backwards through $d$ single-prime steps, forbidding $F_*$ and the parameters failing the move count outside the next forbidden set, using (4). The new forbidden set at phase zero, denoted $\Phi(F)$, satisfies
$$
 \frac{|\Phi(F)|}M\le C_{d,k,\rho}
 \left(\eta^{2/3}+J_0^k(\eta/\rho)^{1/2}
                    +J_0^2(|F|/M)^2\right)+o(1).                     \tag{6}
$$
The error is independent of $F$. For sufficiently small $\eta$ the right side is below $\eta^{1/4}$ whenever $|F|/M\le\eta^{1/4}$, for all sufficiently large $X$. The map is increasing under inclusion. Iterating it from the empty set gives an increasing sequence bounded at every stage by (6). It stabilizes since $U$ is finite. Its complement has size $\gg M$ by (2). Using the intervening phase sets in the construction proves the theorem.

For the closed walk, join two phase-zero parameters if a whole round connects them. From each source choose any allowed first $d$ moves. The final block alone has at least $X^{1-\rho-\kappa/2-o(1)}$ different destinations. A longest simple directed path in the phase-zero graph gives a simple directed cycle there. Lifting its edges through the intervening phases gives the asserted closed walk. ∎

The proof pays its linear losses in (4) a fixed number of times before using the square. It gives no uniform estimate as $d$ grows at fixed small powers. Removing the block step or proving that the resulting failure dynamics are impossible remains open.
