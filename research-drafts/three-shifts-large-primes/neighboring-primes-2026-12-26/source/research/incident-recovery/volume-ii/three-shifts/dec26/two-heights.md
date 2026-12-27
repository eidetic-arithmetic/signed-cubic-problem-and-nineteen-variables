# Cycles made entirely of individual prime replacements

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The earlier block step](runs.md#the-theorem) · [The one-prime estimate](refresh.md#counts-after-deleting-one-prime) · [The two-cofactor upper sieve](core.md#contamination-from-a-different-site) · [Exponent and local checks](check_two_heights.py)

Suppose the strictly clean triples have negligible mass along a sequence of dyadic intervals. In a finite family one can then continue **replacing one inert prime by one completely split prime forever**. Every step keeps the entire cofactor of that prime. The three small factorizations stay fixed. The cost is an excursion to a second height. We only assume failure at the original height.

The reason for changing height is the product of the two retained cofactors. At the original height they can both be as large as $2X^{.6}$. To return from the lower interval we arrange a cofactor below $2X^{.398}$. There is now room to count all the rows forbidden at the next step on a single progression per cofactor pair.

## The theorem

Use $L=\log X$, $g_i=3-i$, $n_i=(t-i)/g_i$ and $Q_i=108/g_i$ for $i=0,1,2$, with $t\equiv3\bmod108$ throughout. Use the inert, split and transposition primes $I,S,T$ outside 6 of $\mathbb Q(\sqrt[3]2)$, $G=S\cup T$. Write
$$
    Z=X^{.602},\qquad z_X=X^{.4},\qquad z_Z=X^{.075},\qquad
    \mathcal R=I\cap(X^{.204},X^{.205}].
$$
For $B>0$ fixed, let $h=1/\lceil L^B\rceil$ and partition $(1,2]$ into intervals $J$ of length $h$. At height $V=X,Z$ require $t/V\in J$. We use **the same** $J$ at every step.

Fix a sufficiently small $\rho>0$, then $\eta,\kappa,\delta>0$ sufficiently small in succession. Write $Y=X^\delta$, $\mathcal B=T\cap(X^\eta,X^\rho]$. Use the [profile notation](core.md#statement) with $m_i$ the entire part of $n_i$ through $Y$, $D=\prod m_i\le X^\kappa$, all $m_i$ pairwise coprime and supported on $G$ through $Y$. Put
$$
 \begin{aligned}
 H&=\frac X{108}\prod_{l\in I,\ l\le X^{1/4}}(1-3/l),\\
 \nu(\mathbf m)&=D^{-1}\prod_{l\in G,\ l\le Y,\ l\nmid D}(1-3/l)
                   \prod_{l\mid D}(1-1/l),\\
 M_V&=h(V/X)H\nu(\mathbf m),\qquad K_V=\delta^{2/3}M_V .
 \end{aligned}
$$

**Theorem.** Suppose the number of strictly clean parameters in $(X,2X]$ is $o(H)$ along a sequence. There is an integer $d_X\to\infty$ on this sequence with the following property. Except for pairs $(J,\mathbf m)$ of total $h\nu(\mathbf m)$ mass $o(1)$ in the stated range, there are $\gg M_X$ distinct starting parameters at height $X$ allowing the following procedure.

* Choose any number from $0$ through $d_X$ of ordinary steps. At each step choose **any** inert prime at any site and replace it at height $X$.
* Choose **any** inert prime at any site $i$ and either other site $j$. Replace the chosen prime, descending from height $X$ to $Z$. The new parameter comes with a designated $r\in\mathcal R$ at $j$.
* Keep this occurrence of $r$. Replace any other inert factors of $n_j$ one at a time in any order at height $Z$. There are at most five. Finally replace $r$ itself, returning to height $X$ in the starting family. Site $j$ is now completely clean.

Repeat indefinitely with all choices allowed anew. Each replacement, at its specified site $l$, sends
$$
       t=g_l m_l a p+l\quad\longmapsto\quad t'=g_l m_l a q+l,
       \qquad p\in I,\quad q\in S,\quad q\equiv p\pmod{Q_l}.
$$
There are $\gg K_{V'}/a$ distinct destinations when the new height is $V'$, each continuing to allow the stated choices. A destination at the descent can be supplied with one choice of $r$. All parameters have exact profile $\mathbf m$, have at least one inert factor and have none through $z_V$ at their current height $V$. In particular $q/p=(V'/V)(1+O(h))$.

The excursion uses at most seven replacements, all of them individual. One can insist on $d_X$ ordinary steps per round, so the proportion of time spent away from the original height can tend to zero. Separately, with immediate descents, there is a closed walk visiting $\gg M_X$ distinct parameters at returns, a positive fraction of the high population in the chosen profile and interval. The assertion does not give a cycle confined to the upper interval.

## Estimates on rows at the two heights

Fix $J,\mathbf m$ for the definitions. A row at site $l$ with retained factor $a$ counts parameters $t=g_l m_l a q+l$ at the specified height, with exact profile and all sites free of inert factors through $z_V$. Require $a$ to be $Y$-rough, free of inert factors through $z_V$, and $m_l a$ a unit of positive sign modulo $Q_l$ (positive sign means $1\bmod3$). The prime $q$ belongs to the unit class $(m_l a)^{-1}\bmod Q_l$.

We use the following rows, with $N$ denoting their counts.

1. At $X$, take $X^\eta\le a\le 2X^{.6}$ and $q\in S$ or $q\in I$ with $q>z_X$ in the inert case.
2. At $Z$, take $X^\eta\le a\le 2X^{.527}$ and $q\in S$ or $q\in I$ with $q>z_Z$ in the inert case.
3. For a descent from $i$ to a designation at $j\ne i$, take $l=i$, $X^\eta\le a\le 2X^{.6}$ as in row 1, at height $Z$ with $q\in S$. Additionally require some $r\in\mathcal R$ dividing $n_j$.

For each split row we have the first estimate below, and for each inert row the second, with the sums over all $J,\mathbf m,l,a$ and choices of designated site where applicable. For every fixed $A$,
$$
 \sum (cK_V/a-N)_+\ll_A V L^{-A},\qquad
 \sum (N-CK_V/a)_+\ll_A V L^{-A}.                              \tag{1}
$$
Here $c>0$ is absolute for sufficiently small fixed powers. We allow $C$ and the error constants to depend on the powers and on $B$.

**Proof.** Use the [table proof of the one-prime estimate](refresh.md#proof-of-the-distribution-estimate) with exposed integer $u=a$ and prime of size comparable to $V/(m_l a)$. In the descent this prime is $\gg X^{.002-\kappa}$, so even there both lengths exceed fixed powers. In rows 1 and 2 the corresponding lower exponents are $.4-\kappa$ and $.075-\kappa$. Only the split case needs a lower bound. Cover the prime ranges by a common geometric grid of logarithmic mesh $L^{-B-2}$. For a lower estimate use all whole cells contained in the required interval. For an upper estimate include the end cells and, for an inert cutoff crossing a cell, impose the cutoff on the prime sum. Each row's interval before this last restriction has logarithmic length comparable to $h$. Edge cells are negligible for the lower main term. The row table at each cell can depend arbitrarily on $a$ and the two other profile entries, so the cells can be chosen separately in each row.

For precision about the distribution level, take $\kappa$ sufficiently small compared with $.001$ and $\eta$. The total varying modulus can reach $V^{1/2}X^{-6\kappa}$, including the two neighbor prescriptions and the sieve for exactness on $G$ at level $X^\kappa$. The inert sieve can use levels
$$
 X^{.5-8\kappa},\qquad X^{.301-8\kappa},\qquad
 X^{.096-8\kappa}
$$
in the three cases. In the last case sum over $r\in\mathcal R$ as an additional modulus factor before taking the distribution error. This prime is above $z_Z$ and coprime to $a$, since the retained part comes from a row free of inert factors through $z_X$. It imposes a unit class on $a q$, disjoint from the primes of the remaining sieve modulus. The prime $q$ itself need only be a unit at $r$, which is automatic since $q\in S$. At a given combined modulus the choice of $r$ costs at most a divisor factor. There is **no** independent table on $r$.

Thus the [three conductor ranges](refresh.md#proof-of-the-distribution-estimate) apply unchanged. In their notation put $U\asymp a$, $P\asymp V/(m_l U)$, $U P\asymp V/m_l$ on each block. For conductors up to $X^{4\kappa}$ use the same small-conductor prime saving and then ordinary orthogonality on the changing table, since $U,P\gg X^{8\kappa}$. At larger conductors $R$ the primitive large sieve costs
$$
 X^{o(1)}\left(UP/R+UP/\sqrt U+UP/\sqrt P+\sqrt{UP}\,R\right).
$$
Even after the $X^{\kappa+o(1)}$ possible neighboring prescriptions this saves a power relative to $V/m_l$. Summing the fixed $m_l$ costs only harmonic weight and all the partitions cost fixed logarithmic powers.

The inert sieve parameters have limits $1.25$, $.301/.075$ and $.096/.075=1.28$ as $\kappa$ decreases. The [strict lower margin at $5/4$](../../Three-Consecutive-Cubic-Norms.tex#L3240) therefore suffices throughout. In cases 2 and 3 one may decrease the inert level to parameter $5/4$. The exactness sieve on $G$ has arbitrarily small relative error for sufficiently small $\delta/\kappa$. For row 3 the extra principal factor is
$$
             \sum_{r\in\mathcal R}1/(r-1)
                    \longrightarrow \tfrac13\log(.205/.204)>0.
$$
Counting with a designation costs at most two occurrences at a parameter since $3\cdot.204>.602$. All remaining main terms are those of [the row count](core.md#counting-a-row), with prime length $\asymp h V/(m_l a)$ and inert survival $\asymp L^{-2/3}$. In particular the normalization is $K_V/a$ at both heights. Selecting the deficit and excess tables gives (1). ∎

### Upper bounds for two cofactors

In a split row 1 at $l$, imposing $b\mid n_k$ at $k\ne l$, for a $Y$-rough $b$ free of inert primes through $z_X$, costs at most
$$
                       C_1 K_X/(ab)                                 \tag{2}
$$
provided $ab\le 4X^{.998}$. In the same row with no $b$ prescription, requiring that $n_k$ have no prime from $\mathcal B$ costs at most
$$
                  C_1(K_X/a)(\eta/\rho)^{1/2}.                      \tag{3}
$$
Here $C_1$ may depend on $\rho$ and is independent of the subsequent small powers. Indeed the [two-site upper sieve](core.md#contamination-from-a-different-site) needs only the length of the progression after imposing the product. A common factor of $a,b$ is impossible. Otherwise the length is comparable to $hX/(Dab)\gg hX^{.002-\kappa}$. Use upper sieve level $X^{.001}$ and take $\rho$ sufficiently small. The same local factors at $G$ and $I$ give (2) and (3), with the same negligible omission of primes dividing $a,b$ above $Y$. This also proves (3) when $a$ alone is as large as $2X^{.6}$. Choose $\eta$ so that twice the loss in (3) is at most $c K_X/(8a)$.

## Removing the rows that cannot return

For each $J,\mathbf m$, at either height call an error negligible if it is $o(M_V)$. All the arguments below first take a fixed maximum number $d$ of ordinary steps per round. By (1) and $\sum_{\mathbf m}\nu(\mathbf m)\le1$, outside a set of pairs of total $h\nu$ mass $o(1)$ all sums of row errors are negligible at their respective heights. Indeed $\sum_{J,\mathbf m} M_V\ll V/L$ and dividing by $M_V$ then averaging with $h\nu$ costs $\asymp L/V$. By the failure assumption the count of strictly clean parameters at height $X$ is also negligible there. We may take these bounds uniform on the retained pairs by Markov's inequality. Fix such a pair.

Write $U$ for high parameters with the specified profile and sieve, having at least one inert factor and having a prime from $\mathcal B$ on **every failed site**. In $U$ every inert mark specifies a row 1 with $a\ge X^\eta$ by the companion prime from $\mathcal B$. Call a row deficient when a stated required count of destinations is not reached. We measure a collection of rows by $\sum 1/a$, including their site indices. We will only discard collections with this sum $o(1)$.

For a return from the bottom at site $j$, consider row 1 with $a=b$ **completely clean** and
$$
                        X^\eta\le b\le2X^{.398}.
$$
Discard rows with fewer than $cK_X/(2b)$ split destinations in $U$. Their reciprocal sum is $o(1)$. In fact (1) controls the initial deficits, (3) pays for absence of companion primes on the other sites, and each excluded clean parameter contributes to at most three rows, since the returning split prime exceeds $X^{.602-\kappa}/7$. The repaired site itself is clean. These estimates prove the assertion by charging at least a fixed multiple of $K_X/b$ to the deficits and excluded clean parameters on each discarded row.

At the bottom use pointed parameters $(t,j,r)$ with the given sieve and profile and $r\in\mathcal R$ dividing $n_j$. Count the number $s$ of inert prime factors with multiplicity in $n_j/r$. We have $s\le5$ since $.204+6(.075)>.602$. When $s=0$ the returning cofactor
$$
                   b=n_j/(m_j r)
$$
is clean and lies between $X^\eta$ and $2X^{.398}$ since $Z=X^{.602}$ and $r\le X^{.205}$. Exclude points on discarded return rows. The number excluded is $o(M_Z)$ by the inert upper estimate in (1) at height $Z$ and the reciprocal sum just proved.

Proceed by induction from $s-1$ to $s$ for $1\le s\le5$. Mark any inert occurrence $p$ other than the reserved occurrence of $r$ at $j$. The retained $a=n_j/(m_j p)$ is divisible by $r$, so belongs to row 2. Use the split lower count in (1) and exclude destinations whose pointed parameter $(t',j,r)$ was lost at $s-1$. The set of rows $(j,a,r)$ with fewer than $cK_Z/(2a)$ choices left has reciprocal sum $o(1)$. Indeed each $a$ has at most two possible reserved primes, and each lost destination with its designation can occur in at most a bounded number of rows, by choosing the new split prime $q\gg X^{.075}$ at $j$. The inert upper count in (1) now excludes only $o(M_Z)$ sources with **some** defective mark. The same argument covers repeated $r$ because only one occurrence is reserved. This proves the induction. A move at $j$ keeps all other factors there and decreases $s$ by one, irrespective of what occurs at the neighbors.

In row 3 require the designated bottom parameter to survive this induction. Exclude rows $(i,a,j)$ with fewer than $cK_Z/(2a)$ distinct destinations remaining. Their reciprocal sum is $o(1)$ by (1) and the bottom loss just proved. Here a lost destination has only boundedly many possible incoming rows since $q\gg X^{.002-\kappa}$. If both designations are possible it is enough to keep one surviving choice.

## Closing the family

Let $F_0\subset U$ be the high parameters having some inert mark and some choice of $j$ leading to an excluded descent row. By the inert upper bound in (1) at height $X$, $|F_0|=o(M_X)$.

For $u=1,\ldots,d$, exclude ordinary rows $(l,a)$ arising at inert marks in $U$ if they have fewer than $c K_X/(2a)$ split destinations in $U\setminus F_{u-1}$. Include all the previous excluded ordinary and descent rows in the running list. Define $F_u$ to be the members of $U$ meeting this list at some inert mark. At each fixed step the reciprocal sum of the list is $o(1)$ and $|F_u|=o(M_X)$. To see this apply (1) and (3) as for the return. If the repaired site still fails, its companion is unchanged since only an inert prime was removed. Clean destinations and $F_{u-1}$ together have negligible count. Each such destination determines its ordinary row up to bounded multiplicity by choosing the site and the new split prime $q\gg X^{.4}$. This proves the reciprocal estimate and the inert upper bound in (1) gives the count. This argument incurs no fixed upper-tail loss at any step.

Take $U\setminus F_d$ as the starting family. A retained return row $(j,b)$ originally offered at least $cK_X/(2b)$ members of $U$. Any destination lying in $F_d$ has an excluded row $(i,a)$ at a **different** site, because $j$ is now clean. For all such rows
$$
                        ab\le 4X^{.398+.6}.
$$
Consequently (2) summed over the whole running list costs $o(K_X/b)$ **in every retained return row**. Each still has at least $cK_X/(4b)$ members of the starting family. This is the step allowing indefinite repetition without another loss. The ordinary-step rules and the option to descend at any earlier time follow from the nested exclusions.

Finally the high parameters with this profile and sieve before excluding clean parameters and missing companions have count $\gg M_X$ by the [linear lower sieve at parameter $5/2$](runs.md#counting-losses-in-the-same-profile). The progression length here is shortened by $h$ and all remainder estimates there still save a fixed power for $D\le X^\kappa$ at the displayed levels. The missing-companion bound (3) of that note with zero primes allowed, equivalently the same upper sieve on the original progression, costs $O(M_X(\eta/\rho)^{1/2})$ per site. Decrease $\eta$ at the outset if needed. This proves the size claim. The retained profile mass is bounded below by a positive constant since the local law has expected $\log D=O(\delta L)$.

None of the powers depended on $d$. Choose increasing cutoffs for $X$ along the sequence so that for $d=1,2,\ldots$ in turn the excluded mass and the running reciprocal sum tend to zero and all stated lower bounds hold. This gives $d_X\to\infty$ with the same powers. This proves all the replacement assertions.

## A positive fraction on one closed walk

From **any** starting parameter fix all moves of one round up to the last replacement at $j$. Write $b$ for the returning cofactor. There are $\gg K_X/b$ choices for this first return. From each of them descend immediately, taking any permitted mark and designated site. Collect the distinct descent rows $(i,a,j')$ thus selected. We have
$$
                       \sum_{(i,a,j')}1/a\gg1 .
$$
Indeed, $i\ne j$ since the first return cleared site $j$. By (2) each selected row can arise from at most $C_1 K_X/(ab)$ choices for the first return. This is where we use the two-cofactor upper bound a second time.

Each distinct row gives $\gg K_Z/a$ destinations. A destination determines its row up to bounded multiplicity, by the lower bound on the new prime at descent. Thus $\gg K_Z$ distinct pointed bottom parameters are reached. Keep a subset of this order with the same number $s$ of extra inert factors. If $s>0$, select one of these marks in each. The corresponding rows $(j',a',r)$ have $\sum 1/a'\gg1$ by the inert upper bound in (1), since the aggregate error is $o(M_Z)=o(K_Z)$ for the fixed powers. Every such row permits $\gg K_Z/a'$ destinations. Bounded multiplicity again gives $\gg K_Z$ pointed parameters at $s-1$. Iterate at most five times. At $s=0$ the identical upper bound at $Z$ gives a reciprocal sum $\gg1$ of final return rows, and their lower bounds at $X$ give $\gg K_X$ distinct starting parameters reached at this second return. All choices counted here respect the earlier exclusions.

Form the finite directed graph on starting parameters joining a source to each possible second return of this kind. Its minimum outdegree is $\gg K_X\gg_\delta M_X$. A longest simple directed path closes to a cycle at least this long. Lifting its edges gives the asserted closed walk. An ordinary upper sieve at the high profile and interval gives $O(M_X)$ total parameters passing through $z_X$, as in the lower-count argument above. ∎

The new inert prime on the way down is imposed deliberately. On returning, failure at a different site can still persist. These walks give neither clean triples at the upper height nor a reason why such a finite family would be impossible.
