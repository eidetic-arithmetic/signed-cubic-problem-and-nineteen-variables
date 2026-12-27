# Predicting large inert primes from a subpower table

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Two earlier scores](prime-forecast.md) · [A certified first site](tail-marginals.md#a-certified-prime-at-the-first-site) · [Comparison at two sites](pair-transfer.md#the-comparison) · [A third sieve](third-centers.md#centering-an-arbitrary-test) · [Finite checks](check_subpower_forecast.py)

A failure of the strict bound forces predictions of inert primes above $X^{.39}$ from the ordinary prime factorizations and a cubic table through $X^{o(1)}$. The extra information specifying which prediction to use costs $(\log X)^{o(1)}$ bits. The predictions cover positive reciprocal mass with vanishing split mass. We can keep the same predictions on all the dyadic intervals at once.

The operation is to use a transposition with a short clean cofactor on one site. The two remaining sites give a matrix on lists of ordinary primes. Although its entries can be very sparse, an upper bound for its quadratic averages compresses the effects of **all** possible label tests on one list. We then do the same within the other list. A uniform estimate for the marginal at one prime keeps the predicted mass positive as the table shrinks.

## The theorem

Use $X<t\le 2X$, $t\equiv3\bmod108$, $g_i=3-i$, $n_i=(t-i)/g_i$ for $i=0,1,2$. Write $I,S,T$ for inert, completely split and transposition primes outside 6 in $\mathbb Q(\sqrt[3]2)$. The primes $1\bmod 3$ are precisely $I\cup S$ outside 6. Write $\rho_y$ for avoidance of $I$ through $y$, $\rho$ for complete avoidance and $C_X$ for the number of rows with $\prod_i\rho(n_i)=1$. Set
$$
   L=\log X,\qquad z=\sqrt{\log L},\qquad Z=X^{.39}.
$$

**Theorem.** There exist constants $\eta>0$, $C>0$ and a family of rules with the following property. Suppose $C_X=o(X/L)$ along some sequence. On a subsequence a rule selects a set of primes
$$
  \mathcal D\subseteq\mathcal P=
   \{p\equiv1\bmod 3:\ Z<p\le X^{1-\eta}\},\qquad
  \sum_{p\in\mathcal D}\frac1p\gg1,\qquad
  \sum_{p\in\mathcal D\cap S}\frac1p=o(1).                            \tag{1}
$$
Here and below $\mathcal P$ contains only primes. The rule uses the height, ordinary integer factorizations and residue classes, and the table of membership in $I$ through $Y=X^\delta$ with $\delta=\delta(X)\to0$. Besides these inputs, at most $\exp(Cz)$ bits specify the rule, including the cutoffs. All sets in the family at given cutoffs can be formed without consulting any cubic label above $Y$.

In particular $\gg L$ dyads $[P,2P)$ each have $\gg P/\log P$ selected primes and $o(P/\log P)$ selected split primes uniformly. Indeed the prime harmonic mass of each relevant dyad is $O(1/L)$. Delete those with selected split mass above $\epsilon_X/L$, where $\epsilon_X\to0$ sufficiently slowly in (1), then use the first bound of (1).

This is a statement about the amount of information. The finite selection of tests may take very long. There is no assumption that the cubic labels are random. The table cutoff can tend to zero in exponent arbitrarily slowly, depending on the failure sequence. The bits are nonuniform and may depend on the true labels. The proof also works with **any sufficiently small fixed** $\delta$.

## A first prime and two lists

Take $\eta<.01$ sufficiently small as specified below. In the following calculations take $\delta<\min(10^{-5},\eta/10)$ fixed, then $X$ sufficiently large in terms of the fixed parameters. Put
$$
    H=\delta^{2/3}X/L .
$$
First require
$$
 \begin{gathered}
       n_0=aQ,\qquad X^{\delta/4}<a\le X^{\delta/2},\qquad
       (a,6)=1,\quad a\equiv2\bmod3,\quad \rho(a)=1,\\
       Q\text{ prime},\qquad \rho_Z(n_1)\rho_Z(n_2)=1 .                \tag{2}
 \end{gathered}
$$
The prime $Q$ is unique and in $T$. The first-site condition uses only the available cubic table.

There are at least $cH$ rows in (2), with $c>0$ absolute. For fixed $a$ take $Q$ in $(X/(3a),2X/(3a)]$ and in the unit class $a^{-1}\bmod36$. At each inert prime through $Z$ the two forbidden classes are distinct units since $a$ is clean. Use the [dimension $2/3$ lower sieve in version B](tail-marginals.md#a-certified-prime-at-the-first-site) at level $X^{.4999}$. Its factor exceeds $.131$ at this cutoff. The level is available for each $a$ by Bombieri–Vinogradov, since $36X^{.4999}$ is below $(X/(3a))^{1/2}$ by a fixed power. The factor $2^{\omega(d)}$ for classes at each squarefree modulus $d$ costs only log powers by Cauchy, using the trivial progression bound $O(X/(a\varphi(d)))$ and divisor moments. This gives arbitrary log saving for the total remainder at fixed $a$ relative to $X/a$. The local product $\prod_{p\le Z,\,p\in I}(1-2/(p-1))$ is $\asymp L^{-2/3}$. By the [clean mean in a fixed unit class](../../Arithmetic-Records.tex#L649) and partial summation,
$$
          \sum_a\frac1a\asymp(\delta L)^{2/3}
$$
with absolute constants on the indicated range. This proves the lower bound.

We need two upper estimates, both uniform as $\delta$ decreases in this order of limits. They concern $i=1,2$.

* Rows of (2) with any prime $p>X^{1-\eta}$ dividing $n_i$ number $O(\eta^{2/3}H)$, with absolute constant.
* For each $p\in\mathcal P$, rows of (2) with $p\mid n_i$ number $O_\eta(H/p)$.

For the first, put $n_i=bp$, so $b\le2X^\eta$ is clean. We have
$$
                    3aQ-g_i bp=i .
$$
Here $(3a,g_i b)=1$ on every solution, since the gcd divides $i$ and $3a$ is odd. For fixed $a,b$, solve on one progression with steps $g_i b,3a$ for $Q,p$ respectively. Sieve for both primes and for inert avoidance on the last site through $X^{.05}$, on an interval of length comparable to $X/(ab)$. At primes $q>3$ not dividing $ab$, the two primality roots are distinct and the additional inert root is different from both, by the three different shifts. At primes $q>3$ dividing $ab$ one primality root remains and such primes are allowed. An upper sieve of bounded dimension at level $X^{1/3}$ gives
$$
       \ll \frac{X h(a)h(b)}{ab L^{7/3}},\qquad
       h(d)=\prod_{q\mid d,\ q>3}(1+3/q) .
$$
Indeed $1+3/q\ge (1-1/q)/(1-2/q)$ for $q\ge5$. The progression errors save a power. Expanding $h$ over squarefree divisors and using the clean mean gives $\sum_{d\le R}\rho(d)h(d)/d\ll (\log(2R))^{2/3}$ since $\sum 3^{\omega(d)}/d^2$ converges. Summation proves the claim.

For the second estimate, fix $p,a$ and solve for $Q$ modulo $p$. The length is comparable to $X/(ap)\gg X^{\eta/2}$. Sieve through $X^{\eta/40}$ for primality of $Q$ and the two remaining inert tests. The roots at inert primes are distinct since $a$ is clean, and $p$ lies above the sieve. The upper bound at level $X^{\eta/4}$ is $O_\eta(X/(apL^{5/3}))$. Sum over $a$.

Choose $\eta$ once so the first deletion over both sites costs at most $cH/4$. We can use dyadic powers of two for all small fixed exponents $\eta,\delta$ and the next cutoff $\kappa$.

### The matrix

Keep the first-site condition in (2), and impose $\rho_Y(n_i)=1$ on $i=1,2$ in place of $\rho_Z(n_i)=1$. Keep the deletion of all primes above $X^{1-\eta}$ at these two sites. Let $v_i$ list the **distinct** primes $p>Y$ dividing $n_i$ with $p\equiv1\bmod3$, in increasing order. Write $d_v=\prod_{p\in v}p$, with $d_\varnothing=1$. Keep
$$
                     d_{v_i}\le X^{1-\kappa}                       \tag{3}
$$
for sufficiently small fixed $0<\kappa<\delta$ depending on $\delta$.

The loss from (3) on (2) is at most $cH/4$ for suitable $\kappa$. If $n_i=b d_{v_i}$ violates the cutoff then $b\le2X^\kappa$ is clean. With $b$ fixed, sieve the variable $d_{v_i}$ for roughness through $Y$ and impose the two other inert tests through $Y$. This gives at most $O_\delta(X/(bL^{5/3}))$, by an upper sieve at level $X^{1/3}$. The roots at inert primes are distinct since $b$ is clean. Summing over $b$ gives $O_\delta(\kappa^{2/3} X/L)$.

Weight each remaining row by $\Omega_3(t-1,t-2)$, the probability in the [third graph](third-centers.md#centering-an-arbitrary-test). This only uses split primes through $\exp(e^{2z})<Y$. The weight costs $o_\delta(H)$ on (2). Indeed on the three $Y$-sieves any prescription of hits at these candidates of product $d\le X^{.01}$ has mass at most
$$
        O_\delta\left(\frac X{Ld}
          \prod_{\substack{q\ {\rm candidate}\\q\nmid d}}(1-2/q)\right).
$$
Impose the hits at their two sites, then use an upper sieve at level $X^{1/3}$ on the remaining candidate primes and the three inert roots. The factor following $X/L$ is the independent probability of that prescription up to a constant. Products larger than $X^{.01}$ are negligible to any log power by the factorial moment of order $\lfloor L^{.1}\rfloor$, since each prime is at most $\exp(e^{2z})$ and their total reciprocal mass is $O(\log L)$. The independent expectation of $1-\Omega_3$ tends to zero by (2) of the third graph.

On the space $\mathcal V$ of lists allowed by the individual cutoffs, with measure $\sigma(v)=1/d_v$, let $G(v,w)$ be the weighted count of rows with $(v_1,v_2)=(v,w)$ divided by $H$. Write $G(f,g)=\sum_{v,w}G(v,w)f(v)g(w)$ and $G[K]=\sum_{v,w}G(v,w)K(v,w)$. We have
$$
       \sigma(\mathcal V)\ll_\delta1,\qquad
       G(v,\mathcal V),G(\mathcal V,v)\ll_{\delta,\kappa}\sigma(v).   \tag{4}
$$
The first bound follows from $\prod_{Y<p\le2X}(1+1/p)$. For the second impose $d_v\mid n_i$, then use the three-root upper sieve through $X^{\kappa/20}$ at level $X^{\kappa/3}$. The index is coprime to all those sieving primes.

Put
$$
    A(v)=\prod_{p\in v,\ p\le Z}\mathbf1_S(p),\qquad
    F(v)=\prod_{p\in v}\mathbf1_S(p).
$$
The preceding bounds give
$$
 \begin{aligned}
    G(A,A)&\ge c/3,\qquad G(F,F)\le C_X/H,\\
    G(A\mathbf1_{p\in v},A),\ G(A,A\mathbf1_{p\in v})
                 &\ll_\eta1/p\qquad (p\in\mathcal P).               \tag{5}
 \end{aligned}
$$
These statements use the actual split labels. The entries of $G$ themselves require no cubic label above $Y$.

## The quadratic bound

For every $r\ge1$ and real functions $|f_j|, |g_j|\le1$ on $\mathcal V$ let $K(v,w)=\sum_{j=1}^r f_j(v)g_j(w)$. There are absolute $C_1,b>0$ such that
$$
       G[K^2]\ \le\ e^{C_1z}\int K^2\,d(\sigma\otimes\sigma)
                              +L^{-b}r^2 .                          \tag{6}
$$
The threshold for $X$ can depend on the fixed cutoffs. It is important that the bound is on squares. The coefficients of different separated terms of a square can have both signs.

Write $B=L^D$, $R=X^{\exp(-C_0 z)}$ using the absolute constants of [the third sieve](third-centers.md#centering-an-arbitrary-test), and $V(s)=\prod_{p\le s,\,p\in I}(1-1/p)$. In particular $R<Y$. For any function $|f|\le1$ on the lists put
$$
              J_f(n)=\sum_{v\in\mathcal V,\ d_v\mid n} f(v).
$$
This is bounded by $O_\delta(1)$ for $n\le 4X$, and is invariant under multiplication by the candidate primes of either graph. In the third graph it may be clipped at the same bound everywhere.

Dominate $G[K^2]$ by retaining the third coin and the three sieves through $R$, then summing $K(v,w)^2$ over **all** list divisors at sites 1 and 2. The actual pair is one of these, since primes in the lists exceed three. Expand the square into $r^2$ terms. Apply [the centered estimate (3)](third-centers.md#centering-an-arbitrary-test) with endpoint functions $\rho_R J_{f_i f_j}$ and $\rho_R J_{g_i g_j}$ and with the no-hit event on $(B,R]$ on site 0. This replaces $\rho_R(t)$ by $\rho_B(t)V(R)/V(B)$, with error $O_\delta(r^2L^{-3})$ after dividing by $H$. Recombine the square, use positivity to drop the third coin, $\rho_B(t)$ and the progression, and majorize the interval by a fixed nonnegative smooth $\psi((t-1)/X)$ supported inside $(1/2,3)$ and at least one near $[1,2]$.

Thus it suffices to estimate, for $|f|,|g|\le1$,
$$
 U(f,g)=\frac1X\sum_m \psi(m/X)\rho_R(m)J_f(m)
                                    \rho_R(m-1)J_g(m-1).
$$
Uniformly we have
$$
  U(f,g)=a_X\sigma(f)\sigma(g)+O_{\delta,\kappa}(V(R)^2 L^{-b_0}),
       \qquad 0\le a_X\ll V(R)^2                                    \tag{7}
$$
for some absolute $b_0>0$, writing $\sigma(f)=\sum_v\sigma(v)f(v)$.

### The pair comparison with a power of log in the error

Insert the pair weight $\Omega_2(m,m-1)$ of [the divisor comparison](pair-transfer.md#the-comparison). In the [independent model of the pair coins](pair-transfer.md#the-cost-of-the-coins) the expected loss is $O(L^{-b_0})$ by Chernoff, since there are $\asymp\log L$ independent groups of each kind with success probabilities bounded below, and the quotas are below half the respective expected numbers. The inert sieves are on disjoint primes. Hence the cost of inserting the weight is the error of (7).

For detail on this last transfer to integers, the joint hits at the two sites on the candidate and inert primes through $R$ have the independent law to any inverse log power in total variation, with the smooth mass $\int\psi$. For a function bounded by one of the hit set, use inclusion-exclusion over subsets to order $s=\lceil C_A\log L\rceil$. A coefficient on $k$ prescribed hits is at most $2^k$. If the total number of hits is $h>s$, the error is at most $(1+3^s)\binom hs$, since $\binom hk\le\binom hs\binom sk$ for $k\le s$. Expectations of the binomial moment are at most $(O(\log L))^s/s!$ up to the CRT rounding error. Incompatible hits have zero probability in both laws, and the sum of all rounding errors is $X^{-1+o(1)}$ since $(4R)^s=X^{o(1)}$. Taking $C_A$ large gives the assertion. The same argument with fewer primes handles any of the following truncations.

Put $T_0=\exp(L^{.1})$. Replace the first endpoint function by
$$
   \rho_{T_0}(m)\sum_{u d_v\mid m}\mu(u) f(v),
$$
where $u$ ranges over squarefree products of at most $s$ inert primes in $(T_0,R]$ and $v\in\mathcal V$. The error in mean absolute value is $O_{A,\delta}(L^{-A})$ by the binomial moment, since $J_f$ is bounded. The two parts of the index are distinguished by size. Its coefficients are bounded by one and its size is at most $X^{1-\kappa/2}$. The [pair comparison (1)](pair-transfer.md#the-comparison), with [allowed primes above a fixed power included](pair-partitions.md#divisor-weights-on-a-clean-integer), replaces this expression in the pairing by
$$
          \rho_{T_0}(m)\frac{V(R)}{V(T_0)}\sigma(f)
$$
to any inverse log precision. Indeed the reciprocal sum factors and the same factorial estimate gives the displayed local ratio. The opposite endpoint is invariant under every pair candidate. Reverse the pairing, using the translated smooth cutoff, to replace the second endpoint too. The translation by $1/X$ in the cutoff can equally be dropped at cost $O_\delta(1/X)$ before the second application. We obtain (7), since
$$
  a_X=\left(\frac{V(R)}{V(T_0)}\right)^2
        \frac1X\sum_m\psi(m/X)\Omega_2(m,m-1)
                               \rho_{T_0}(m)\rho_{T_0}(m-1)
       \ll V(R)^2
$$
by the elementary small sieve. Bounded tests suffice throughout.

Finally multiply (7) by $X V(R)/(H V(B))$ and sum the $r^2$ terms. The main terms combine into a scalar times $\int K^2\,d(\sigma\otimes\sigma)$. That scalar is at most
$$
          O_\delta(L V(R)^3/V(B))\le e^{C_1 z}
$$
by Mertens, since $\log R=L e^{-C_0 z}$ and $\log B=D\log L$. The errors are at most $L^{-b}r^2$ on decreasing $b>0$. This proves (6).

## A finite family for all unknown inputs

The following lemma applies to two different finite measure spaces $(V,\sigma),(W,\tau)$ of masses at most $M$. Take a nonnegative matrix $G$ with marginals at most $D_0\sigma,D_0\tau$, and write
$$
              h_f(w)=\frac{\sum_v G(v,w) f(v)}{\tau(w)}
$$
on the support of $\tau$. Assume for every $K=\sum_{i=1}^r f_i(v)g_i(w)$ with factors bounded by one in absolute value that
$$
           G[K^2]\le J\int K^2\,d(\sigma\otimes\tau)+E r^2 .
$$
We can take $M,D_0,J\ge1$.

**Lemma.** For $0<\epsilon<1/2$ and $E M D_0\le\epsilon^2/2$, there is a family of functions approximating every $h_f$ for $f$ taking values in $\{0,1\}$, within $4\epsilon$ in $L^1(\tau)$. Its logarithmic size is at most
$$
            O_{M,D_0}(J\epsilon^{-2}\log(2/\epsilon)).
$$
It can be formed from the matrix and measures alone.

**Proof.** Starting with the zero subspace, whenever $h_{f_i}$ is at $L^1$ distance greater than $\epsilon$ from the current span, take a real function $g_i$ bounded by one annihilating that span and with $\int h_{f_i}g_i\,d\tau>\epsilon$, by finite-dimensional norm duality. Enlarge the span by **$g_i$**. These separating functions are mutually orthogonal in $L^2(\tau)$. After $r$ steps apply Cauchy to $K=\sum_i f_i g_i$ and use the hypothesis to get
$$
                 r^2\epsilon^2 < M D_0 (J M^2 r+E r^2).
$$
Thus the dimension is at most $2M^3D_0J/\epsilon^2$. Every output lies within $\epsilon$ of the final span and has $L^1$ norm at most $M D_0$. Greedily enumerate a maximal $4\epsilon$-separated subset of the outputs, in a fixed order on the binary inputs. Its approximations in the span are $2\epsilon$-separated in a ball of radius $M D_0+\epsilon$. Comparing volumes gives the claimed bound. The enumeration itself requires no choice of separating functions. ∎

Apply this lemma with $\epsilon=1/\lceil e^z\rceil$ to (4), (6) and to the transposed matrix. The two families together require at most $e^{C_2 z}$ bits to index, for an absolute constant $C_2$ and sufficiently large $X$ depending on $\delta,\kappa$. We may take fixed orders of the finite lists and the binary tests. All their outputs are nonnegative and bounded by the corresponding marginal density.

## From a list to a single prime

Let $\mu(p)=1/p$ on $\mathcal P$. A list $v$ consists of a medium list $m$ of entries at most $Z$, followed by $k=0,1,2$ primes in $\mathcal P$, since $3\cdot .39>1$. For a function $h$ on the lists let
$$
 B_{k,j}(h)=
       \sum_{\substack{v=(m,p_1,\ldots,p_k)\\v\in\mathcal V}}
          \sigma(v) h(v) A(m)\prod_{\ell\le j}\mathbf1_S(p_\ell),
            \qquad 0\le j\le k.
$$
For $1\le j\le k$ define $b_{k,j}(h)(p)$ by fixing $p_j=p$ in the summands of $B_{k,j-1}(h)$ and omitting the factor $1/p$. Thus
$$
     \int b_{k,j}(h)\,d\mu=B_{k,j-1}(h),\qquad
     \int \mathbf1_S b_{k,j}(h)\,d\mu=B_{k,j}(h).                   \tag{8}
$$

For each output $\widehat h$ of the first families and each $k,j$ we can include approximations to these one-prime functions without knowing $A$ or the labels of any large primes. Indeed take the two spaces
$$
    \mathcal P,\qquad
    \{m\in\mathcal V:\text{all entries}\le Z\}\times\mathcal P^{k-1}
$$
with measures $\mu$ and $\sigma|_{\rm medium}\otimes\mu^{\otimes(k-1)}$. Use as density relative to their product the function $\widehat h(m,p_1,\ldots,p_k)$, inserting $p$ at the $j$-th position, and zero unless the resulting ordered list is admissible. This is a bounded nonnegative density by (4), with bound depending on $\delta,\kappa$. The lemma applies directly with $E=0$ and $J$ the density bound or one if larger. Its binary inputs include $A(m)\prod_{\ell<j}\mathbf1_S(p_\ell)$. We again form the family by enumerating all binary inputs.

Consequently if $h$ is any contraction from the first step, one of the resulting outputs $b$ satisfies
$$
             \|b-b_{k,j}(h)\|_{L^1(\mu)}\le8\epsilon.                \tag{9}
$$
Indeed the first approximation error costs at most $4\epsilon$ in this integral since every list occurs once in the relevant sum with exactly its measure $\sigma(v)$. Both family indices together cost at most $e^{C_3z}$ bits for sufficiently large $X$. Include the threshold sets $\{p:b(p)>1/s\}$ for all integers $1\le s\le\lceil e^z\rceil$.

## Selecting a successful test under failure

First allow the cutoffs to vary. For a sequence with $C_X=o(X/L)$ take $\delta\to0$ sufficiently slowly through dyadic values, and $\kappa=\kappa(\delta)$ as above. We can arrange $C_X/H=o(1)$ and all the preceding estimates including the bit bounds. Indeed for the $n$-th fixed pair take the height threshold large enough to ensure the estimates and $C_X/H\le1/n$ thereafter on the sequence. Also ensure that the two dyadic exponents can be written with at most $\lceil e^z\rceil$ bits. Use increasing thresholds tending to infinity. For fixed $\delta$ simply keep the same pair of cutoffs. The constants $c,\eta$ and the implicit constant in the last line of (5) are unchanged.

Pass to a subsequence on which $G(F,A)$ tends to zero or is bounded below by a positive constant. In the first case take $h$ defined by $\int u h\,d\sigma=G(u,A)$ for all $u$. In the second take $\int u h\,d\sigma=G(F,u)$. Each is a contraction covered by the first families. By (5), in both cases
$$
               \int A h\,d\sigma\gg1,\qquad
               \int F h\,d\sigma=o(1).
$$
The summand $k=0$ is the same in both integrals. Therefore on a further subsequence some fixed $k=1$ or $2$ satisfies $B_{k,0}(h)\gg1$ and $B_{k,k}(h)=o(1)$. Passing again to a subsequence if needed, take $1\le j\le k$ with
$$
                B_{k,j-1}(h)\gg1,\qquad B_{k,j}(h)=o(1).
$$
The key uniform bound is
$$
                          0\le b_{k,j}(h)(p)\ll_\eta1 .
$$
In fact before multiplying by $p$ these contributions are at most the corresponding marginal in (5), since $F\le A$ and the medium mask on the present list is imposed in full. No constant depending on the shrinking $\delta$ enters this step.

By (8), the bounded function $b_{k,j}(h)$ has mean bounded below and integral on split primes tending to zero. Since $\mu(\mathcal P)\ll1$, there is a fixed integer $s$ for which its values above $2/s$ occupy positive reciprocal mass. Equation (9) gives (1) with $\mathcal D=\{p:b(p)>1/s\}$, by Markov's inequality on the approximation error and on split primes. This proves the theorem. ∎

The remaining question is whether these specific families, formed using the actual short cubic table, can select positive reciprocal mass while avoiding almost all split primes. A lower bound for the split mass on every such selection of positive mass would prove $C_X\gg X/L$. The family size alone gives no such estimate for the true splitting law.
