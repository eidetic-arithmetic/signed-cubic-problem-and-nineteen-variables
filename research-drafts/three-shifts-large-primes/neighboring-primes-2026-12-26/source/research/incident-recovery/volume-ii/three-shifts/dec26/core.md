# A finite family closed under repeated repairs

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[One-prime estimates](refresh.md#counts-after-deleting-one-prime) · [The earlier fixed-depth trees](../../Iterating-Prime-Replacement.md#1-the-state-that-survives)

Suppose strict successes have negligible mass. The following result gives a set of integers in a **single finite interval** in which repairs can continue forever. One can keep a chosen divisor of size below the square root at the site being repaired. The repair replaces the whole remaining rough part there by one prime. When the inert prime exceeds the square root by a fixed power one can replace just that prime, keeping everything else at its site.

The two small parts on the other sites are kept exactly. This allows us to compare the costs at the same profile. An estimate for one row permits a small exceptional set of rows. To prevent its repeated enlargement, we use the fact that the next failure is tested on a *different* site whenever the retained divisor is clean.

## Statement

Use the [notation for profiles](../sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites), $L=\log X$, $z=X^{2/5}$ and $Y=X^\delta$. Thus $X<t\le2X$, $t\equiv3\pmod{108}$, $n_i=(t-i)/(3-i)$, $m_i$ is its full part through $Y$, $D=\prod_i m_i$, and
$$
 H=\frac X{108}\prod_{l\in I,\ l\le X^{1/4}}(1-3/l),\qquad
 \nu(\mathbf m)=\frac1D
 \prod_{l\in G,\ l\le Y,\ l\nmid D}(1-3/l)
 \prod_{l\mid D}(1-1/l).
$$
Use pairwise coprime $m_i$ supported on allowed primes $G$ through $Y$. As before $I,S,T$ denote inert, completely split and transposition primes outside 6. Fix $0<\epsilon<1/10$. Choose $\rho>0$ sufficiently small depending on $\epsilon$, then $\eta$, then $\kappa$, then $\delta$ sufficiently small in sequence. Write $\mathcal B=T\cap(X^\eta,X^\rho]$.

**Theorem.** Along a sequence on which the strict clean count is $o(H)$, for all profiles with $D\le X^\kappa$ outside a set of $\nu$-mass $o(1)$, there exists a family $\mathcal C_{\mathbf m}$ of $\gg H\nu(\mathbf m)$ distinct parameters with this exact profile satisfying the following rules. Constants may depend on the fixed parameters.

* Every member has at least one inert factor, all inert factors exceed $z$, and every failed site contains a prime from $\mathcal B$.
* Choose **any failed site** $i$ and any divisor $a\mid n_i/m_i$ with $X^\eta\le a\le X^{1/2-\epsilon}$. If $a$ contains an inert factor, require that it also contain a prime from $\mathcal B$. There are
$$
                       \gg H\nu(\mathbf m)/a                           \tag{1}
$$
distinct destinations **in the same family**, of the form
$$
                   t'=(3-i)m_i a q+i,
$$
where $q$ is one allowed prime. Its type is determined by the sign of $m_i a$ modulo three, split for positive sign and transposition for negative. The other two sites keep their exact $m_j$ and avoid inert primes through $z$.

In particular, take $a$ to be a prime from $\mathcal B$ to clear the entire site. If $p>X^{1/2+\epsilon}$ is an inert factor at that site one can instead take $a=n_i/(m_i p)$, which includes the required transposition. This replaces $p$ alone by a split prime. In both cases the chosen move can use all the previous decisions.

Every destination has $q\gg X^{1/2+\epsilon-\kappa}$. Each permitted choice has at least $X^{1/2+\epsilon-\kappa-o(1)}$ destinations, since $\nu(\mathbf m)\gg 1/(DL^2)$. Taking only moves with $a$ a single prime from $\mathcal B$ clears the whole site and gives a directed cycle of length at least $X^{1-\rho-\kappa-o(1)}$. Indeed each such choice has this many destinations. The last vertex on a longest simple directed path has all its outgoing neighbors on that path. The first such neighbor closes the required cycle. This last assertion uses the finite family at the given $X$.

## Counting a row

Fix $\mathbf m$ and abbreviate $K=\delta^{2/3} H\nu(\mathbf m)$. For position $i$ take all $Y$-rough $a$ in the displayed range, free of inert factors through $z$, and satisfying the transposition rule in the statement. Call these divisors eligible, without requiring them to divide a particular integer yet. A row $(i,a)$ consists of all $t'=(3-i)m_i a q+i$ of the specified prime type, with the exact profile and both other sites free of inert factors through $z$. Write $N_i(a)$ for its size.

For some absolute $c>0$, and each $A>0$,
$$
 \sum_{\mathbf m:D\le X^\kappa}\sum_{i,a}
                  (c K/a-N_i(a))_+\ll_A XL^{-A}.                     \tag{2}
$$
To see this, apply [Theorem 1](refresh.md#counts-after-deleting-one-prime) with exposed integer $u=a$, summing intervals of logarithmic length $L^{-1}$ lying wholly in the prime range determined by $X<t'\le2X$. Use a common partition, retaining all whole intervals for each row. The omitted two end intervals do not affect the lower constant. The resulting lower term is
$$
 \gg \frac{X}{m_i a L^{5/3}}\pi_{m_i}((m_j)_{j\ne i}).
$$
Indeed all primes in these intervals have exponent above $.5$. By direct multiplication,
$$
 \nu(\mathbf m)=\frac{V_G(Y)}{m_i}\pi_{m_i}((m_j)_{j\ne i}),\qquad
 V_G(Y)=\prod_{l\in G,\ l\le Y}(1-1/l)\asymp (\delta L)^{-2/3}.
$$
This proves (2). A parameter of fixed profile belongs to at most three rows, one per site, because the prime $q$ above the square root is unique.

### Contamination from a different site

For $j\ne i$ and any eligible $b$, uniformly over rows,
$$
 \#\{t'\text{ in row }(i,a): b\mid n_j(t')\}
                        \ll_\epsilon K/(ab).                          \tag{3}
$$
Also
$$
 \#\{t'\text{ in row }(i,a): n_j(t')\text{ has no prime from }\mathcal B\}
                        \ll_\epsilon K a^{-1}(\eta/\rho)^{1/2}.       \tag{4}
$$
The constants here are independent of the successive small parameters.

**Proof.** For (3) assume $(a,b)=1$, since a common prime would divide a shift difference. Put $R=D/m_i$. In the prime variable $q$ impose its fixed unit progression modulo $Q_i=108/(3-i)$, both neighboring prescriptions $m_l\mid n_l(t')$ and $b\mid n_j(t')$. Together these are one unit progression of modulus $Q_i R b$. Its length is comparable to $X/(Dab)\gg X^{2\epsilon-\kappa}$. For (4) start with $b=1$.

Sieve this progression through $X^\rho$ for primality of $q$ and for inert divisibility on both neighbors. Include all exact allowed-prime tests through $Y$. For (4) also exclude the specified site at transpositions in $\mathcal B$. Each prime costs at most three classes. At a prime dividing $R$ the extra lift is one class in the progression variable. A fixed-dimensional upper sieve at level $X^\epsilon$ applies once $\rho$ is sufficiently small. Its remainder, even summed with fixed divisor weights, is $O(X^{\epsilon+o(1)})$, negligible relative to the progression length times any fixed negative power of $L$.

Here are the local comparisons. Use the prime survival product $\prod_{3<l\le X^\rho}(1-1/l)$, the two extra inert factors combined as $1-2/(l-1)$ at each inert prime through $X^\rho$, and the conditional small-part product $R\pi_{m_i}$. At $l\mid R$ the factor $1-1/l$ is exactly the cost of the extra lift. At $l\mid m_i$ only primality is sieved. At the remaining allowed primes through $Y$ the three disjoint exclusions give $(1-1/l)(1-2/(l-1))$. At inert primes through $X^\rho$ neither $a$ nor $b$ has a divisor so again there are three distinct roots. Primes of $b$ above $Y$ can remove a primality exclusion, at cost $\prod_{l\mid b}(1-1/l)^{-1}=1+o(1)$. For (4) each $l\in\mathcal B$ adds the factor $1-1/(l-1)$ except for primes dividing $a$, whose deletion costs $1+o(1)$ as well. The last product is $\asymp(\eta/\rho)^{1/2}$ by Chebotarev–Mertens. The other two sieve products give $\ll_\epsilon L^{-5/3}$. The formulas for $K$ and $\nu$ now give (3) and (4). ∎

## Removing bad rows once

Call a row bad if it contains fewer than $cK/(2a)$ nonclean parameters. By (2), and because clean parameters are counted at most three times,
$$
 \sum_{\mathbf m:D\le X^\kappa} K
             \sum_{(i,a)\ \rm bad}\frac1a=o(H).
$$
Hence outside a set of $\nu$-mass $o(1)$ the sum of reciprocals of the bad rows is $o(1)$. From now on fix any remaining profile.

Call a row safe if neither $a$ nor any eligible divisor of $a$ is bad at its site. The reciprocal mass of unsafe rows is still $o(1)$. In fact the possible remaining factors $d$ of $a$ after removing a bad divisor are $Y$-rough, with
$$
       \sum_{d\le X,\ d\ Y\text{-rough}}\frac1d
       \le\prod_{Y<l\le X}(1-1/l)^{-1}\ll_\delta 1.
$$
The products here and throughout are over primes.

Take as family the nonclean parameters of this profile passing through $z$ whose failed sites each have a prime from $\mathcal B$, and for which **every** eligible divisor of each $n_i/m_i$ is safe at its site. In any safe row $(i,a)$ there are initially at least $cK/(2a)$ nonclean candidates. At $i$ all eligible divisors divide $a$, since $q$ is too large, so they are safe. If this site fails it has the required transposition by eligibility of $a$. On the other two sites (4) costs at most $cK/(8a)$ in total for $\eta$ sufficiently small. By (3), summing over all unsafe rows on those sites costs $o(K/a)$ uniformly. This leaves $\gg K/a$ family members in **every** safe row. No iteration of the exceptional set is needed.

Finally the rows given by $a\in\mathcal B$ at one site have reciprocal sum tending to $\tfrac12\log(\rho/\eta)>0$. All but $o(1)$ of this mass is safe. These rows are disjoint, proving the family size. Every permitted choice at every member leads to a safe row, so (1) follows. ∎

The operation does not ensure the large-prime tests on the other two sites. In particular a failure with prime in $(X^{2/5},X^{1/2+\epsilon}]$ need not allow a move replacing just that prime. The existence of these cycles under failure leaves the unrestricted lower bound open.
