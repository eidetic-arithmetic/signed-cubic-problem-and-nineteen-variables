# What two complete opposite tails determine

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

Separate tests of the two opposite tails are an essential restriction in the three-shift question. A single joint **bit** of those tails can almost always predict the answer at the remaining site when the lower exponent is small. The last section gives a rank bound for writing this lookup as a sum of products.

Use the notation of [the two-site theorem](sifted-tails.md#statement). In particular, $X<t\le 2X$, $t\equiv3\bmod108$, $w,v,u$ is any ordering of $t,t-1,t-2$, $L=\log X$, and $\mathcal A_y$ is the joint three-site sieve. Write $\mathbb P_y$ for its uniform law. Fix small $\eta>0$ and put $R(n)=\prod_{p>X^\eta}p^{v_p(n)}$. All assertions with $o_X(1)$ below are uniform for $1\le y\le Y$ and take $X\to\infty$ at fixed $\eta$. Constants in the exponent $O(1/\eta)$ are absolute unless otherwise indicated.

## Reconstruction with high probability

Fix $K>2$. Put
$$
 \mathcal G_X=\{t:R(v)R(u)>XL^K\},\qquad
 \mathfrak b_\eta=\exp\left(-\eta^{-1}\log(1/\eta)+O(1/\eta)\right).
$$
Then $\mathbb P_y(\mathcal G_X^c)\le \mathfrak b_\eta+o_X(1)$. On $\mathcal G_X$ the pair $(R(v),R(u))$ determines $t$ uniquely among **all** rows in the original interval. Indeed the moduli are coprime, since any shared prime divides $v-u$, a nonzero integer of absolute value at most two. The pair prescribes a residue class for $t$ modulo their product, and the modulus is larger than the interval length.

For the probability estimate, put $S(n)=n/R(n)$, $a=\eta^{-1}\log(1/\eta)$, and $s=a/L$. Let $b_s$ be multiplicative with $b_s(1)=1$ and $b_s(p^j)=p^{js}-p^{(j-1)s}$ for $j\ge1$. All its coefficients are nonnegative. For a uniform ordinary integer $n\in(X,2X]$ one has
$$
 \mathbb E S(n)^s
 =\mathbb E\sum_{d\mid S(n)}b_s(d)
 \le 2\prod_{p\le X^\eta}\frac{1-1/p}{1-p^{s-1}}.
$$
Here a divisor $d\le2X$ occurs in at most $2X/d$ integers. For large $X$ we have $s\le1/4$, so the logarithm of the product is at most
$$
 \sum_{p\le X^\eta}\frac{p^s-1}{p}+O(1)
 \le \frac{e^{s\eta L}-1}{\eta L}
                 \sum_{p\le X^\eta}\frac{\log p}{p}+O(1)
 \ll \eta^{-1}.
$$
The middle bound follows from convexity of $e^{sx}-1$ on $[0,\eta L]$. The log-prime reciprocal sum is $O(\eta L)$ by Chebyshev's bound and partial summation.

The bounded test $r\mapsto (X/r)^s$ has supremum at most $e^a$, a constant at fixed $\eta$. Its ordinary mean is bounded by $\mathbb E S(n)^s$ because $n>X$. Apply the two-site comparison (2) in [the two-site theorem](sifted-tails.md#statement) to this test at $v,u$, dividing by $e^a$ first. Thus
$$
 \mathbb E_y \left(\frac{X^2}{R(v)R(u)}\right)^s
              \ll \exp(O(1/\eta))+o_X(1).
$$
On $\mathcal G_X^c$ the integrand is at least $\exp(a-Ks\log L)$. Since $Ks\log L=o_X(1)$ for fixed $K,\eta$, Markov gives the claim. In particular the upper limit of the exceptional probability is $O_B(\eta^B)$ for each fixed $B$.

## Failure of conditioning on two opposite tails

Let $A(R(w))$ indicate a prime above $X^{3/4}$ in $R(w)$, and let $a_X$ denote the ordinary one-site mean. At most one such prime occurs, and the rounding errors in the divisor count are at most $O(\pi(2X)/X)$. The prime reciprocal sum gives $a_X\to\log(4/3)$, so $|A-a_X|\ge c$ for some absolute $c>0$ and all large $X$. On $\mathcal G_X$, $A$ is measurable with respect to $(R(v),R(u))$. Consequently
$$
 \mathbb E_y\left|\mathbb E_y[A(R(w))\mid R(v),R(u)]-a_X\right|
             \ge c\big(1-\mathfrak b_\eta-o_X(1)\big).
$$
In fact the one-site comparison gives $\mathbb E_y|A-a_X|=2p_0(1-p_0)+o_X(1)$, with $p_0=\log(4/3)$. Conditional Jensen and removal of the exceptional rows show that the displayed conditional error lies between $2p_0(1-p_0)-\mathfrak b_\eta-o_X(1)$ and $2p_0(1-p_0)+o_X(1)$. A corresponding bounded joint test is the sign of $A-a_X$ read from the reconstructed row, extended by zero on all pairs outside the realized good pairs. This also gives a binary joint statistic that equals $A$ on almost all the rows. Thus even a joint statistic with two possible values can reveal the distinguished test if it is chosen as a function of the pair.

If the opposite arguments are instead stripped of all candidate primes, an elementary determinant gives another reconstruction. On a set of relative measure $1-o(1)$, the full candidate parts of both arguments are at most $X^{.01}$. The distinct-factor bound follows from the factorial-moment argument in [the coin estimate](pair-transfer.md#the-cost-of-the-coins). Repeated candidate primes cost $\ll X\sum_{p\ge p_{\min}}p^{-2}+X^{1/2}=o(X/L)$, since the minimum candidate is larger than every fixed log power. If the stripped arguments are $r,s$ and two good rows give the equations $ar-bs=a'r-b's=d$, then either the determinant is zero, in which case $d\ne0$ forces $(a,b)=(a',b')$, or $|r|=|d(b'-b)/(ab'-a'b)|\le2X^{.01}$, contrary to $r\gg X^{.99}$. The lower bound for the conditional error survives outside the exceptional rows by assigning the sign on good pairs and bounding the contribution of the remaining rows by their total mass.

## Separated approximations of the selector

Let $P_y$ be the law of the pair $(R(v),R(u))$ on $\mathcal A_y$, and let $Q_y$ be the product of its two marginals. Set
$$
 \epsilon_{X,\eta}=
 \sup_{1\le y\le Y}\sup_{|g|,|h|\le1}
       \left|\mathbb E_{P_y}g(r)h(s)-\mathbb E_{Q_y}g(r)h(s)\right|.
$$
The pair factorization, including its one-site specializations, gives $\epsilon_{X,\eta}\to0$.

Take any subset $U\subseteq\mathcal A_y\cap\mathcal G_X$, of measure $\alpha=\mathbb P_y(U)>0$. Let $E_U$ be its set of observed pairs. Since a marginal atom at $r$ has mass at most $O(L/r)$ by the crude count of multiples divided by $|\mathcal A_y|\gg X/L$, reconstruction gives
$$
    P_y(E_U)=\alpha,\qquad Q_y(E_U)\ll \alpha L^{2-K}.
$$
Indeed each of the $|U|$ distinct pairs has product exceeding $XL^K$, hence independent probability $O(L^{2-K}/X)$, and $|U|\le\alpha X$.

Write a separated sum $H(r,s)=\sum_{j=1}^m c_j g_j(r)h_j(s)$ with $|g_j|,|h_j|\le1$, and define $\Lambda=\sum_j|c_j|$. If it approximates the positive selector $\mathbf1_{E_U}$ with the sum of the two $L^1(P_y)$ and $L^1(Q_y)$ errors at most $\alpha/4$, then for large $X$
$$
    \Lambda\epsilon_{X,\eta}\ge \alpha/2.
$$
This follows by comparing the expectations under the two laws and summing the cut discrepancy term by term. If every $|c_j|\le1$, then $m\ge\alpha/(2\epsilon_{X,\eta})$. In particular the number of bounded separated terms tends to infinity for a positive fraction of the rows. The hypotheses hold, for example, if the uniform error on all pairs is at most $\alpha/8$. No rank bound from this argument measures accuracy only on the observed rows. For the positive selector of all the good rows, the constant one already has small error on those rows.

For the signed selector $J_U$ with $|J_U|=\mathbf1_{E_U}$, the analogous statement uses $L^2$ errors. If both $\|H-J_U\|_{L^2(P_y)}$ and $\|H-J_U\|_{L^2(Q_y)}$ are at most $\sqrt\alpha/8$, then $\Lambda^2\epsilon_{X,\eta}\ge\alpha/2$ for large $X$. To see this, compare the expectations of $|H|^2$ using the two triangle inequalities and expand $|H|^2$ into separated terms of total coefficient mass at most $\Lambda^2$. Pairwise independence alone could not give a rank bound for signed approximation on the observed rows only either. If $V,U$ are independent fair signs and $A=VU$, each pair of $A,V,U$ is independent, but $A$ is exactly one separated term in $(V,U)$.

## Small reconstruction error on the clean population's natural scale

A separate estimate gives a small exceptional count on the scale $X/L$ itself. Fix $0<\theta<1$ and then small $\eta<(1-\theta)/4$. For fully clean rows,
$$
 \#\{t:\rho(w)\rho(v)\rho(u)=1,\ t\notin\mathcal G_X\}
   \ll_\theta \frac X L\exp\left(-\theta\eta^{-1}\log(1/\eta)+O(1/\eta)\right).
$$
On such a row omit the fixed factors at 2 and 3 from $S(v),S(u)$, which have bounded size on the given progression. The product of the two remaining smooth parts is $\gg X/L^K$. Multiply successive prime occurrences in those parts until their product first reaches $X^\theta$. This selects divisors $d'\mid v,e'\mid u$ made of primes $3<p\le X^\eta$, with $X^\theta\le d'e'\le X^{\theta+\eta}$. Hence the nonnegative quantity
$$
  \sum_{\substack{d\mid v,\,e\mid u,\,de\le X^{\theta+\eta}\\
                  p\mid de\,\Rightarrow\,3<p\le X^\eta}}
          b_s(d)b_s(e)
$$
is at least $\sum_{d\mid d',\,e\mid e'}b_s(d)b_s(e)=(d'e')^s\ge e^{\theta a}$. In summing this polynomial over clean rows, ignore any term involving an inert prime or a common prime in $d,e$, as such divisibilities are impossible. Every remaining prescription gives one class modulo $108de$. Sieve that progression for three inert roots through $X^{(1-\theta)/20}$ at level $X^{(1-\theta)/2}$. The upper sieve count is $\ll_\theta X/(deL)$ uniformly. Its rounding error is negligible even for the largest $de$, since the progression length is $\gg X^{1-\theta-\eta}$. Summing $b_s(d)b_s(e)/(de)$ against the upper bound costs at most the square of the same Euler product as above, with logarithm $O(1/\eta)$. Divide by $e^{\theta a}$ to prove the claim.

The ordinary dimension-one upper sieve gives only $O(X/L)$ clean rows. Relative to $\mathcal A_Y$, a selector supported on these rows therefore has mass $O(\log Y/L)=o(1)$. Its discrepancy is at that scale, including even if it reconstructs every row in its support. The established error $\epsilon_{X,\eta}=o(1)$ has no comparison to that mass. The exceptional-set estimate guarantees many reconstructible rows if a natural-size clean population is already known. It does not give that population or a conditional reconstruction proportion when the population might be smaller than the upper bound.

## Uniform approximation needs logarithmic rank

There is a coefficient-free rank bound when the approximation is uniform on all pairs. Fix $0<\xi<1/2$, for example $\xi=1/4$. By the one-site version of the Rankin estimate, transferred by the uniform one-site comparison, each marginal satisfies
$$
 \mathbb P_y(R(v)<X^{1-\xi})\le
       \exp\left(-\xi\eta^{-1}\log(1/\eta)+O(1/\eta)\right)+o_X(1),
$$
and likewise for $u$. This follows by applying Markov to the marginal test $(X/R)^s$, now with threshold $e^{\xi a}$. Take $\eta$ sufficiently small in terms of $\xi$. There are $\gg X/L$ rows with both tails at least $X^{1-\xi}$ uniformly for $y\le Y$. All these rows belong to $\mathcal G_X$ for large $X$.

View the observed selector support as a bipartite graph. Restrict the graph to vertices with tail value at least $X^{1-\xi}$ on each side. Every vertex then has degree at most $\Delta\ll X^\xi$ since its fixed tail divides the integer at that site and the row is unique for each pair. Greedily choose an edge $(r,s)$ and delete all edges whose source neighbors $s$ or whose target neighbors $r$. At most $2\Delta^2$ edges disappear at each step. Thus the graph of the selector on all good rows, or the selector supported on just the high-tail rows, has an induced matching of size $N\gg X^{1-2\xi}/L$. More generally the same bound with $N\ge |U'|/(2\Delta^2)$ applies to the selector of any subset $U$, where $U'$ consists of its high-tail rows.

On the two sets of matching coordinates the positive selector is the identity matrix. For a signed selector the diagonal entries instead have modulus one. Either way an approximating matrix with uniform entrywise error at most $1/4$ has row vectors of max norm at most $5/4$ which are pairwise separated in max norm by at least $1/2$. If the approximation is a sum of $m$ separated terms, its rows lie in a complex subspace of dimension at most $m$, of real dimension at most $2m$. The disjoint open balls of radius $1/4$ about the rows lie in the ball of radius $3/2$, for the norm restricted to that real subspace. Comparing volumes gives $N\le 6^{2m}$. Consequently $m\gg\log X$, without coefficient restrictions. This argument concerns a uniform approximation to the lookup on the full pair space. It makes no prediction about rank under error measured only as an average over the observed pairs.

The same natural-scale estimate applies to either single event $R(v)<X^{1-\xi}$ or $R(u)<X^{1-\xi}$ for fixed $\xi>0$, by selecting smooth occurrences at that one site up to $X^\theta$ with $0<\theta<\xi$. Thus, if the fully clean population has size $\gg X/L$ on a sequence, choosing $\eta$ small enough yields $\gg X/L$ high-tail clean rows on that sequence and the induced-matching rank bound applies even to the selector supported solely on that atom. Its small **relative mass** in $\mathcal A_Y$ still prevents a contradiction with the asymptotic pair comparison.
