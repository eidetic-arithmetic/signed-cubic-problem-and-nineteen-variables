# A third sieve through $X^{\exp(-C\sqrt{\log\log X})}$

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Two clean sites](pair-asymptotic.md) · [Labeled partitions](pair-partitions.md) · [Finite checks](check_third_centers.py)

Use $X<t\le 2X$, $t\equiv3\bmod108$. For a permutation $i,j,l$ of $0,1,2$ put $w=t-i$, $v=t-j=w+k$, $u=t-l=w+c$. As in the [pair asymptotic](pair-asymptotic.md), let $I$ consist of inert primes outside $6$ in $\mathbb Q(\sqrt[3]2)$, $\rho_Z$ test their avoidance through $Z$, $\rho$ test complete avoidance and $V(Z)=\prod_{p\in I,\ p\le Z}(1-1/p)$. Write
$$
     L=\log X,\qquad z=\sqrt{\log L},\qquad C_*=e^{\gamma/3}/\Gamma(2/3).
$$

## Two clean sites with a larger third sieve

**Theorem.** There are absolute constants $C,D>0$ such that for
$$
             B=L^D,\qquad Y=X^{\exp(-Cz)},\qquad B\le Z\le Y
$$
one has, uniformly,
$$
 \sum_t \rho(w)\rho(v)\rho_Z(u)
   \sim \frac X{108} C_*^2 V(X)^2 V(Z)
              \prod_{p\in I}\frac{1-3/p}{(1-1/p)^3}.                 \tag{1}
$$
Among these parameters the divisibility indicators of $u$ at **all** the inert primes in $(Z,Y]$ are within $o(1)$ in total variation of independent Bernoulli variables with probabilities $1/p$. The two clean labeled partitions still converge jointly to independent copies of the [labeled Poisson–Dirichlet law](pair-partitions.md#the-conditional-law) of parameter $2/3$.

This takes $Z$ past $\exp(L^\beta)$ for each fixed $\beta<1$. The endpoint $Y$ gives order $X e^{Cz/3}/L$ parameters. Inert factors above $Y$ remain possible.

The proof inserts the third-site test **on the edge** of a dilation graph. On a walk, each edge reads the test at a different translate of the same integer. Centering the test forces interactions between these translates. If the same residue occurs three times at a prime, the third occurrence usually determines the step up to two choices. After discarding such occurrences, any one prime can link at most two of the remaining tests. The two estimates pay for different types of walks.

We use the physical lists, damping and endpoint pairing of [OpenAI, *Weighted Dilation Graphs, Smooth Shifted Primes, and Totient Fibers*, §3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/02-transference.tex#L18-L208). The list length here grows with $X$. The moment proof below works directly in this range, using only the raw pattern. The [earlier comparison](pair-transfer.md#the-comparison) enters (1) through the asymptotic at $B$.

## Centering an arbitrary test

Form groups of completely split primes $p\equiv1\bmod108$ in
$$
 [\exp(h),\exp(2h)),\qquad h=e^z,2e^z,4e^z,\ldots,\qquad 2h\le e^{2z}.
$$
There are $\asymp z$ groups, at most $3z$, and their masses $V_g=\sum_{p\in g}1/p$ are bounded above and below by positive constants by the prime theorem for the fixed splitting field with $\zeta_{108}$ adjoined. Write $\omega_g(n)$ for the number of distinct group primes dividing $n$ and
$$
         W_g(n)=2^{1-\omega_g(n)}\omega_g(n)/V_g .
$$
Use independent coins of success probability $c_0 W_g(w)W_g(v)$ with fixed $c_0>0$ small enough that these are at most one. Write $\Omega(w,v)$ for the probability of at least $c_1z$ successes. In the independent residue model the probability of one hit at each of the two sites in a given group is bounded below absolutely. Indeed sum the probabilities of two specified distinct hits and no other hit, using the bounds on $V_g$ and $\min p\to\infty$. Choose $c_1>0$ small enough that the expected number of successes is at least $2c_1z$. Then
$$
                      \mathbb E(1-\Omega)=o(1)                      \tag{2}
$$
by independence between groups and Chebyshev.

Take $a>10$ so large that $ac_1>2000$, and put
$$
       C=a+7,\qquad D=10^4(a+1),\qquad M=\lceil e^{az}\rceil .
$$
Let $\mathcal H(n)=(\mathbf1_{p\mid n})_{p\in I,\ B<p\le Y}$ and let $\mathcal H_0$ have the independent law of these indicators with hit probabilities $1/p$.

**Centered estimate.** For $|F|,|G|,|H|\le1$, where $F,G$ are invariant under multiplication by every group prime, one has
$$
 \sum_{X<t\le2X}\Omega(w,v)F(w)G(v)\rho_B(u)
       \{H(\mathcal H(u))-\mathbb E H(\mathcal H_0)\}
                           \ll XL^{-4}.                              \tag{3}
$$
Here the sum can run over all integers. The progression can be imposed inside $F$ since the group primes are $1\bmod108$. All three tests may vary with $X$.

We give the moment estimate first. Call the expression in braces divided by two $H_0(u)$. Thus $|H_0|\le1$ and its independent mean is zero. If $H$ is complex, conjugate copies below are also centered.

## Residues at the centers of a walk

Put $R=\lceil e^{(a+5)z}\rceil$, $N=2R=L^{o(1)}$. For integer offsets $b_1,\ldots,b_N$ with $|b_i|\le X$, test $H_0(n+b_i)$ or its conjugate at each $i$, under independent uniform residues of $n$ modulo the inert primes in $(B,Y]$. Call an index charged if

* its offset repeats an earlier offset exactly, or
* at some $p\in I\cap(B,Y]$ its offset is congruent to two earlier offsets which are distinct as integers.

Suppose fewer than $N/4$ indices are charged. Discard the charged indices and also any earlier representatives of offsets repeated exactly. The remaining set $U$ has size at least $N/2$. Each index there has an offset distinct from **every** other offset. No residue class at any of our primes contains more than two indices of $U$.

**Lemma.** In this case the absolute expectation of the product of all $N$ tests is at most $2L^{-400N}$.

**Proof.** At prime $p$ write $Z_i=\mathbf1_{p\mid n+b_i}$, $P_i=(1-1/p)\delta_0+\delta_1/p$, $e_i=\delta_1-\delta_0$. Expand each point mass at $Z_i$ for $i\in U$ as $P_i+(Z_i-1/p)e_i$. The joint measure is consequently a sum over $S\subset U$ of
$$
 \bigotimes_{i\in U\setminus S}P_i\ \otimes\
 \bigotimes_{i\in S} e_i\ \otimes\
 \mathbb E\left[\prod_{i\in S}(Z_i-1/p)\,\delta_{(Z_j)_{j\notin U}}\right].
$$
Let $d_p(S)$ denote its absolute mass (sum of absolute values over all atoms). The empty term has mass one. With $r=|S|\ge2$,
$$
 d_p(S)\le2^r\left((r+1)p^{-r}
       + p^{1-r}\!\!\sum_{\{i,j\}\subset S}\mathbf1_{p\mid b_i-b_j}\right).
$$
Indeed expand the product and take absolute values. A simultaneous hit of three indices in $U$ is impossible. At $r=1$, subtract the point mass at the zero vector from $\delta_{(Z_j)_{j\notin U}}$ using centering. The result can be nonzero only when there is an outside hit, so
$$
 d_p(\{i\})\le4\left(N/p^2+
                  p^{-1}\!\!\sum_{j\notin U}\mathbf1_{p\mid b_i-b_j}\right).
$$
For $\lambda=L^{800}$ we have $\lambda N/p=o(1)$. Summing the displayed bounds by the binomial theorem gives
$$
 \sum_{p\in I,\ B<p\le Y}\sum_{\varnothing\ne S\subset U}
           \lambda^{|S|}d_p(S)
 \ll \lambda^2 N^2(1+L)/B=o(1).
$$
For the pair terms we used that each relevant difference is nonzero and has $O(L)$ prime divisors. In multiplying these expansions over primes, every index in $U$ must be in at least one selected $S$, else its whole test integrates to zero. Thus the absolute expectation is at most
$$
     \lambda^{-|U|}\prod_p\left(1+\sum_{S\ne\varnothing}
                                  \lambda^{|S|}d_p(S)\right)
                      \le 2L^{-400N}.
$$
This proves the lemma. ∎

## The graph and the omitted products

Expand $\Omega$ by successful coin sets, then expand the failure factors. The number and total absolute coefficient mass of the terms are $\exp(O(z))=L^{o(1)}$. Each term uses an active set of $s$ groups with $c_1z\le s\le3z$ and supplies $\prod_g W_g(w)W_g(v)$. All group notation in the graph now refers only to the active groups.

A state consists of an integer $n$ and an ordered list of $M$ distinct prime divisors in each group. Give it mass $\prod_g V_g^{-M}$ with counting measure in $n$. Write
$$
   d(n)=2^{-\sum_g(\omega_g(n)-M)/2}.
$$
For a step, omit a uniformly chosen slot in each group independently. Write $U_0$ for the product of the omitted primes and $D_0$ for the product of all remaining labels. Then
$$
        \#\{U_0\}=M^s\ge L^{2000},\qquad
        D_0\le H_*:=\exp(Ms e^{2z}),\qquad \log H_*=o(R).
$$
The step goes to $n'=n+kD_0$. Keep the unomitted labels at the new state. In each group sum over one further distinct divisor from the group at $n'$, with coefficient $V_g^{-1}$, and permute all $M$ labels uniformly. Use the multiplier
$$
    d(n)d(n')\ \mathbf1_{X-i<n/D_0\le2X-i}\,
                 \rho_B(n+cD_0) H_0(n+cD_0).                       \tag{4}
$$
The adjoint interchanges the lists, shifts by $-kD_0$ and conjugates the multiplier at the original edge. This follows by first permuting the source uniformly and omitting its last slot in each group, an equivalent sampling rule. The joint list coefficient before permutations is $\prod_g V_g^{-M-1}$ in either direction. Along a walk the offset of the center from the current position is $cD_0$ forward and $(c-k)D_0$ backward.

For any fixed omissions the absolute row sum is at most $C_2^s$ for a fixed $C_2$, even dropping all factors in (4) after $d(n)d(n')$. Indeed in group $g$ with $\omega_g(n')=M+j$ the relevant target factor is $(j+1)2^{-j/2}/V_g$. The same bound holds in reverse.

Keep only good states at both ends, where for every $p\in I\cap(B,Y]$ no three omitted products of the list are equal modulo $p$. Write $\mathcal A$ for this restricted operator. Under the independent list laws with prime mass $1/(V_g q)$ at prime $q\in g$, the probability of a **distinct** list violating goodness is $\ll L^{-100}$. In fact among any three different selections of omissions, there is a slot used by only one. Fix all other labels. The other two products on a distinct list are different, so at most $O(L)$ primes divide their difference. At each such inert prime $p>B$ the last label must occupy one residue class, since all other labels are split. Summing reciprocal integers in that class over $[\exp(h),\exp(2h))$ and using the lower bound on $V_g$ bounds its probability by
$$
                  \ll e^{2z}/p+\exp(-e^z).
$$
Multiplication by $O(L)M^{3s}\le L^{2+10a}$ gives the assertion. Goodness is unaffected by permutations.

For a walk keep its current list, position, past and orientation fixed. For any specified earlier center, exact repetition now determines $D_0$ since $c,c-k$ are nonzero. For the second kind of charge, choose two earlier distinct centers. Their difference has $O(L)$ prime factors, and a congruence at one of these primes determines $U_0\bmod p$ since $D_0U_0$ is fixed and a unit at $p$, and $c,c-k$ are units too. Goodness leaves at most two choices for that residue. Thus the fraction of omission choices causing a charge is
$$
           \ll N^2 L/M^s\le L^{-1900}.                               \tag{5}
$$
All offsets have absolute value at most $4NH_*<X$. This argument also works when positions on a walk are replaced by uniform prime residues translated by its successive steps. The offsets themselves remain integers.

## Averaging the root

On a dyad $[P,2P)$, $X/2\le P\le 8X H_*$, let $u_n$ be one on the good lists at $n$, zero elsewhere. We show
$$
 \frac1P\sum_{P\le n<2P}
       \langle u_n,(\mathcal A\mathcal A^*)^R u_n\rangle
                       \ll L^{-200N}.                                \tag{6}
$$
Expand in walks of $N$ steps returning to their initial integer, allowing any final list at that integer. Fix all lists and permutations. The return and all edge offsets are then fixed. The interval in (4) at every step just cuts out one common interval of roots, possibly empty. The list divisibilities either conflict or fix one residue class modulo $Q$, the product of all distinct labels on the walk. Here
$$
           \log Q\le(N+1)Ms e^{2z}=o(L).
$$
On compatibility factor out every damping contribution from the primes of $Q$ at every visit. These contributions are deterministic because their residues are fixed.

For the remaining primes use an independent uniform residue at each prime. We justify an error at most $Q^{-1} L^{-1000N}$ in the root average, after the deterministic factors have been taken out, where the independent expectation has multiplier the common interval length divided by $PQ$. The remaining primes are group primes and inert primes through $Y$. At prime $p$ a hit means that one of the relevant offsets gives zero modulo $p$. There are at most $N+1$ distinct target residues at each prime. Record the actual residue if it hits, and a blank otherwise. The remaining weight is an arbitrary function of this record of modulus at most one. In the independent model the sum of the hit probabilities is $\ll N\log L$.

Here are the details for such functions. Expand by differences from the blank value, i.e. Möbius inversion on subsets of the hit primes with their recorded residues. The coefficient for $j$ specified hits has absolute value at most $2^j$. Truncate at $m=\lceil C_3 N\log L\rceil$ for a sufficiently large fixed $C_3$. If there are $r>m$ hits the error is at most $2\cdot3^m\binom rm$, since $\binom rj\le\binom rm\binom mj$ for $j\le m$. The independent mean of $\binom rm$ is bounded by $(O(N\log L))^m/m!$. Choose $C_3$ so that even the error with the factor $2\cdot3^m$ is at most $L^{-1100N}$. For every term in the truncation and in the error moment, use the elementary count in a single progression modulo $Q$ times the specified primes. The total absolute cost of the rounding errors divided by $P$ is
$$
     \ll P^{-1}\exp(O(m(\log Y+\log N)))=\exp(-L+o(L)).
$$
Indeed $N\log L\log Y=o(L)$, and all group primes are below $Y$ for large $X$. This proves the claimed error including for short or empty intersections of intervals.

For clarity, these individual errors can be summed with the deterministic damping retained. In the independent group residue model the total mass of initial lists is at most one by the ordered reciprocal sums. The absolute total mass of walks with the full damping is at most $C_2^{sN}$ by the row bound. For each fixed walk the conditional probability of **no** group hits outside $Q$ is at least $\exp(-O(Ns))$. Indeed all group primes exceed $\exp(e^z)$ up to endpoints, and the sum of the reciprocal masses over the groups is $O(s)$. On no such hits the damping left after extracting the deterministic factors equals one. Thus summing the $1/Q$ factors with just the deterministic damping and list coefficients costs at most $\exp(O(Ns))=L^{o(N)}$. This controls the total rounding and truncation errors.

In the main term the inert residues are independent of the group residues. The tests through $B$ contribute at most one. For walks with fewer than $N/4$ charges apply the centered lemma and sum the absolute group mass to get $\ll L^{-400N+o(N)}$. For all other walks bound the inert contribution by one. Sum the absolute group mass successively, dropping return and interval restrictions. For a prescribed set of at least $N/4$ charged steps use (5) and the row bound conditional on each omission. The total is at most
$$
                     2^N C_2^{sN} L^{-1900N/4}.
$$
These estimates give (6).

## Returning to the original shifts

We recall the [endpoint pairing argument](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/02-transference.tex#L1260-L1335). On a dyad as above, vectors $f,g$ of modulus at most one, with $f$ constant on good lists at each integer and supported on the dyad and $g$ supported on its fixed enlargement, have norms $O(\sqrt P)$. For a list of product $P_0$ this follows by counting $O(P/P_0)$ multiples since $P_0\le H_*\ll P$, then summing the reciprocal masses. The squared norms restricted to bad lists in the unrestricted space are $O(P L^{-100})$ by the same calculation and the good-list estimate.

Partition the dyad into intervals of length $\lceil 2H_*\rceil$ except possibly the last. Restrict $f$ to each such interval and $g$ to its $2H_*$-neighborhood, writing the resulting vectors $f_j,g_j$. Spectral Hölder with $B_0=\mathcal A\mathcal A^*$ gives
$$
 |\langle f_j,\mathcal A g_j\rangle|
   \le\|g_j\|\|f_j\|^{1-1/R}
               \langle f_j,B_0^R f_j\rangle^{1/(2R)}.
$$
The matrix $(\langle u_n,B_0^R u_m\rangle)$ on the interval is positive semidefinite. The last quadratic form is at most $O(H_*)$ times its trace by constancy on the good lists. Now $H_*^{1/(2R)}=O(1)$. Sum by Hölder using bounded overlap of the neighborhoods and (6) to get $O(P L^{-200})$. Restoring all bad lists costs $O(P L^{-50+o(1)})$ by the two norm estimates and the absolute row and column bounds.

Take the source vector $(P/n)\overline{F(n)}d(n)$ on this dyad and the target $G(n')d(n')$ on its enlargement. Divide by $P$ and sum over dyads covering the support, of which there are $O(L)$. This forms the harmonic pairing with $1/n$. To count with weight $1/X$ instead of $1/w$ after stripping, multiply (4) throughout by $n/(3XD_0)$ on its indicated interval. The row bounds still apply. In the root calculation the product of these factors on the common interval has modulus at most one and is nonnegative and increasing, including on reversed edges where the original source is used. The interval estimate extends by partial summation with a factor at most two. Thus this modified harmonic pairing is $O(L^{-40})$.

For completeness strip the $M-1$ shared labels in every group, writing $n=D_0 w$, $n'=D_0(w+k)$. The two endpoint weights are unchanged on removing $D_0$ by invariance. The center $n+cD_0=D_0 u$ has the same inert divisibilities as $u$. The harmonic weight is now $1/(3XD_0)$. With the shared-list normalization, $1/D_0$ gives the independent laws $1/(V_g p)$. By symmetry we can use the last slots for both unshared choices, with the other $M-1$ ordered slots shared. Away from collisions the damping exponent at the source after combining both halves in the pairing is $\omega_g(w)-1$ in group $g$. The last slot sums over $\omega_g(w)$ choices with mass $1/V_g$ each, giving $W_g(w)$ and likewise $W_g(v)$.

The independent probability of a repeated shared prime or a shared prime dividing $wv$ is
$$
                  \ll (Ms+L)^2\exp(-e^z).
$$
Use the largest atom and $\omega(wv)=O(L)$, with $\omega$ here counting all distinct prime divisors. Even on actual collisions an unshared prime divides the stripped integer because it is distinct from the shared labels. Both damping factors are at most one, and the cost of the unshared sums before damping is at most $(O(L))^{2s}$, absorbed by the displayed error. This proves the required estimate for the term with these active groups. Summing the coin expansion and restoring the factor of two proves (3). ∎

## The sharp cutoff and the joint laws

We detail coin removal because the event of no hits between $B$ and $Y$ is rare. Uniformly for $B\le Z\le Y$,
$$
 \sum_t (1-\Omega(w,v))\rho(w)\rho(v)\rho_Z(u)
                       =o(X V(X)^2 V(Z)).                             \tag{7}
$$
Use the [coin bound](pair-transfer.md#the-cost-of-the-coins) with the new groups. The product of distinct candidate primes hitting either endpoint exceeds $X^{.01}$ only if there are at least $L^{.5}$ hits, since $\log p\le e^{2z}$. The factorial moment of order $\lfloor L^{.1}\rfloor$ still gives an exceptional count smaller than $XL^{-A}$ for every fixed $A$ by CRT. For each pair of hit sets with product $r\le X^{.01}$, impose the hit congruences, sieve out both remaining classes at the other candidate primes and exclude inert primes through $X^{.01}$ on the pair and through $Z$ at the third site. All sieve primes are at most $X^{.01}$ eventually. The upper sieve at level $X^{1/3}$ bounds the count by a constant times $XV(X)^2 V(Z)$ times
$$
                 r^{-1}\prod_{p\ \mathrm{candidate},\ p\nmid r}
                                   (1-2/p).
$$
The factor is exactly the independent probability of the two hit sets. Equation (2) now proves (7).

For bounded $|f|,|g|\le1$ invariant at all candidate primes, let $S_Z(f,g)$ denote the sum on the left of (1) with multiplier $f(w)g(v)$. For a test $|h|\le1$ on the hits at $p\in I\cap(Z,Y]$ write $S_Z(f,g;h)$ for the same sum with the additional test at $u$, and $\mathbb E_0 h$ for its Bernoulli mean. Apply (3) with the clean tests, the progression and $f,g$ on the endpoints. In $H$ use $h$ times the indicator of no hits through $Z$ in $(B,Y]$. Its independent mean is $V(Z)\mathbb E_0 h/V(B)$. Use (7) at $Z$ and $B$, on the latter multiplying the error by $V(Z)/V(B)$. This gives uniformly
$$
   S_Z(f,g;h)=\frac{V(Z)}{V(B)} S_B(f,g)\mathbb E_0 h
                      +o(XV(X)^2V(Z)).                               \tag{8}
$$
The interval and the original progression here are exact. Taking $f=g=1$ and using the [pair asymptotic at $B$](pair-asymptotic.md) proves (1) and the total variation assertion.

For the labeled partitions take $f,g$ to be bounded Lipschitz tests of the lists after removing all candidate prime occurrences from the respective integer. These are invariant at candidate primes. On either population at $B$ or $Z$ the omitted logarithmic mass divided by $L$ tends to zero in probability, by the same factorial bound with any fixed positive threshold in place of $.01$ and the union bound for prime squares. In the labeled $\ell^1$ metric the deletion changes the list by $o(1)$ in probability. Indeed all deleted primes are at most $\exp(e^{2z})$ and only ranks at or below the largest deleted size can move. The **whole** log mass from primes through that bound is $o(L)$ in probability on each population. To see this, for $y_*=\exp(e^{2z})$ and $\alpha=1/\log y_*$ the mean on the unrestricted interval of the $\alpha$-th power of the $y_*$-smooth part is bounded. Expand by divisors with coefficients $p^{j\alpha}-p^{(j-1)\alpha}$ on $p^j$ for $p\le y_*$. Counting multiples gives a bound by a constant times
$$
        \prod_{p\le y_*}\left(1+\frac{p^\alpha-1}{p-p^\alpha}\right)
                  \ll 1
$$
by $\sum_{p\le y_*}(\log p)/p\ll\log y_*$. Markov at $X^{\delta\alpha}$ for any fixed $\delta>0$ absorbs the loss of conditioning in (1). The unchanged higher ranks have only a vanishing normalization change. Now use [the joint partition law at $B$](pair-partitions.md#the-conditional-law) in (8). Marginal tightness and product tests give the joint convergence. ∎

The two constraints on the walk length are visible in the proof. The pairing needs $\log H_*=O(R)$ for the stated bounded loss. The residue count needs $R\log L\log Y=o(L)$. A fixed-power third sieve violates the latter condition. Its remaining inert primes are the obstacle to applying (1) to full avoidance.
