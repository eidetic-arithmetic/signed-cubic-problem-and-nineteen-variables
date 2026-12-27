# The asymptotic for two clean sites with a third sieve

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Divisor comparison and the graph proof](pair-transfer.md) · [Earlier positive lower bound with a power cutoff on the third site](../Prescribed-factors.md#a-lower-bound-with-three-prescribed-divisors)

Use $X<t\le2X$, $t\equiv3\bmod108$ and any permutation $i,j,l$ of $0,1,2$. Write $w=t-i$, $v=t-j=w+k$, $u=t-l=w+c$. Let $I$ be the inert primes outside 6 of $\mathbb Q(\sqrt[3]2)$, $\rho_R$ their avoidance through $R$, $\rho$ complete avoidance. These tests on the three integers agree with those on the normalized shifts since the removed factors are 3, 2 and 1. Write
$$
       L=\log X,\qquad V(R)=\prod_{p\in I,\ p\le R}(1-1/p),
       \qquad C_*=e^{\gamma/3}/\Gamma(2/3).
$$

**Theorem.** For any fixed $D>0$, put $B=L^D$. Then
$$
 \sum_t \rho(w)\rho(v)\rho_B(u)
   \sim \frac X{108}\, C_*^2 V(X)^2 V(B)
          \prod_{p\in I}\frac{1-3/p}{(1-1/p)^3}.                       \tag{1}
$$
With no test at the third site the asymptotic is
$$
 \sum_t \rho(w)\rho(v)
   \sim \frac X{108}\, C_*^2 V(X)^2
          \prod_{p\in I}\frac{1-2/p}{(1-1/p)^2}.                       \tag{2}
$$

The two clean tests are on the **actual integers** and unweighted. The third-site conclusion here is an asymptotic at powers of the logarithm. The earlier lower bound reaches a fixed power of $X$. Full avoidance at all three places remains open.

The proof uses the [comparison](pair-transfer.md#the-comparison) in both directions. In one direction truncate inclusion-exclusion just before the full level. When a discarded divisor is near the size of the whole integer there is little room for a sieve. Turn the graph around and put a short upper sieve on the opposite clean site. Its saving then multiplies the **one-site cost** of the truncation.

## Approximating the clean test

Write $T=\exp(L^{.1})$. For small fixed $\zeta>0$ put $y=X^\zeta$, $a=\zeta^{3/4}$. Use upper and lower fundamental-lemma sieve polynomials $U_s,L_s$ on the primes $p\in I$ in $(T,y]$ at level $X^{a/2}$. Use squarefree indices and bounded coefficients. Their main terms at density $1/p$ equal
$$
          (1+O(e^{-c_2 a/\zeta})) V(y)/V(T)                              \tag{3}
$$
for an absolute $c_2>0$. The ordinary fundamental lemma applies uniformly since the survival ratios are bounded by those for all primes. Define
$$
 \begin{aligned}
 S(w)&=\sum_{d\mid w,\ d\le X^{1-a}}^* \mu(d),\\
 P(w)&=\rho_T(w) U_s(w) S(w),\qquad E(w)=|P(w)-\rho(w)|.
 \end{aligned}
$$
The star restricts to squarefree products of inert primes above $y$, including 1. Thus $P=\rho_T$ times a divisor polynomial of level $X^{1-a/2}$ supported on inert primes above $T$. Denote its polynomial main term by $m_P$, meaning the sum of its coefficients divided by their indices, without $\rho_T$. Both $P,E$ are invariant under all the candidate primes of the comparison. Their absolute values are bounded by fixed divisor powers times an absolute constant.

For the third site let $U_b,L_b$ be upper and lower sieve polynomials on inert primes through $B$ of level $B^s$, with $s$ a sufficiently large fixed constant. Write $m_b^+,m_b^-$ for their main terms. Thus
$$
       m_b^\pm=(1+O(e^{-c_3s}))V(B),\qquad
       B_*=2U_b-L_b\ \ge\ \max(U_b,|L_b|) .
$$
For (2) put $B=1$, both polynomials equal to 1 and $V(B)=1$.

Here is a construction that works simultaneously for the two densities used below. Partition the inert primes through $B$ into blocks $B^{2^{-j-1}}<p\le B^{2^{-j}}$, $j\ge0$, omitting empty blocks. In block $j$ take the Bonferroni sums $U^{(j)},L^{(j)}$ for avoidance, through respectively $r_j=2\lfloor s(j+1)/12\rfloor$ and $r_j+1$ hits. Use
$$
   U_b=\prod_j U^{(j)},\qquad
   L_b=U_b-\sum_j(U^{(j)}-L^{(j)})\prod_{i\ne j} U^{(i)}.
$$
The inequalities follow by telescoping the difference between the upper product and the actual product of avoidance indicators, using nonnegativity of all upper factors. The subtracted sums have disjoint supports from each other and from the upper product since exactly one block exceeds its even cutoff. Thus all coefficients have magnitude at most one. The level is at most $B^s$ since $\sum_{j\ge0}(r_j+1)2^{-j}\le 2s/3+2\le s$.

For either $h(p)=1/p$ or $h(p)=1/(p-2)$ take independent hits of probability $h(p)$. Then evaluation of a sieve polynomial at the multiplicative density $h$ is its expectation. Within every block the total of these probabilities is bounded by an absolute $C$ by Mertens, and the exact survival probability is bounded below absolutely since $p\ge7$. The expected block difference $U^{(j)}-L^{(j)}$ is at most $C^{r_j+1}/(r_j+1)!$ by the binomial moment formula. After division by the block survival probabilities these bounds sum to $O(e^{-c_3s})$ for some $c_3>0$, since $r_j+1\gg s(j+1)$ for large $s$. Independence of blocks in the two displayed formulas therefore gives, for the very same weights,
$$
      \sum_b\lambda_b^\pm h(b)
             = (1+O(e^{-c_3s}))\prod_{p\in I,\ p\le B}(1-h(p)),
$$
where $\lambda_b^+,\lambda_b^-$ are the coefficients of $U_b,L_b$. The same estimate holds for $\lambda_b^*=2\lambda_b^+-\lambda_b^-$.

We first prove the following estimates. All sums for the estimates may use $X/2<w\le 3X$, without progression. Subintervals are allowed in the upper bounds. Put $\Delta=\Delta(\zeta)\to0$ as $\zeta\downarrow0$. After increasing $\Delta$ by an absolute factor when necessary, one has
$$
 \begin{aligned}
 \sum_w E(w)&\le(\Delta+o_X(1))X V(X),\\
 \sum_w E(w)\rho_T(v)B_*(u)
       &\le(\Delta+o_X(1))X V(X)V(T)V(B),\\
 m_P V(T)&=(C_*+O(\Delta)+o_X(1))V(X).
 \end{aligned}\tag{4}
$$
The second line holds with the pair interchanged too. Constants in $o_X(1)$ may depend on the fixed $s,D,\zeta$.

### The short sieve error

By inserting $\rho_y S$ we have
$$
 E(w)\le \rho_T(w)(U_s-L_s)(w)\sum_{d\mid w,\ d\le X^{1-a}}^*1
                +\rho_y(w)\sum_{d\mid w,\ d>X^{1-a}}^*1.              \tag{5}
$$
For the first term with $\rho_T(v)B_*(u)$ retain $B_*$, and upper sieve the two restrictions through $T$ above $B$. Through $B$ one must account for overlap with $B_*$. More explicitly, expand $B_*$ first. At a prime $p\mid b$ in this expansion the condition $b\mid u$ makes the other two tests automatic. The combined multiplier through $T$ is therefore
$$
 \prod_{p\in I,\ p\le T}(1-2/p)
       \sum_b \frac{\lambda_b^*}{b}
                   \prod_{p\mid b}(1-2/p)^{-1}
            \ll V(T)^2 V(B),                                           \tag{6}
$$
where $\lambda_b^*$ are the coefficients of $B_*$. Indeed this last sum is the sieve combination evaluated at density $1/(p-2)$ for $p\le B$, with survival comparable to $V(B)$. This uses the simultaneous estimate above for the fixed coefficients $\lambda_b^*$ and the convergence of the product of survival ratios from $1/(p-2)=1/p+O(1/p^2)$. One can evaluate the restrictions through $T$ here by Bonferroni truncation after $\lfloor L^{.1}\rfloor$ hits, with error smaller than every negative log power. Indeed the total reciprocal sum is $O(\log L)$, the indices cost $\exp(O(L^{.2}))$ and the next binomial moment controls the error even against absolute values of the other coefficients. The total modulus before this truncation is at most $X^{1-a/2}B^s$, so the summed CRT rounding errors still save a power. All remaining factors separate by disjoint prime support.

Since $\sum_{d\le3X}^*1/d\ll\zeta^{-1/3}$ by Mertens, (3) and (6) give a cost $\ll e^{-c_2 a/\zeta}\zeta^{-2/3}$ in the units of (4). With no shifted tests one just uses $V(T)$ in place of (6).

### The long divisor error

For $L^{-1/2}\le b\le a$ we have
$$
            \sum_{X^{1-2b}<d\le3X}^*1/d\ll b\zeta^{-1/3}.               \tag{7}
$$
Insert $2\log d/L\ge1$ and remove one prime $p$ from $d$. For each remaining product $e$ the sum of $(\log p)/(pL)$ over $X^{1-2b}/e<p\le3X/e$ is $\ll b+1/L$ by Mertens, including when the lower endpoint is below two. Sum $1/e$ by the preceding bound.

For $X^{1-2b}<d\le X^{1-b}$ set $w=d n$. The length scale $X/d$ is at least $X^b$. Sieve $n$ against the inert primes through $X^{\min(\zeta,b/20)}$ and $v$ against those through $T$. Keep $B_*(u)$. The resulting upper bound per $d$ is
$$
             \ll (X/d) V(X)\min(\zeta,b)^{-1/3} V(T)V(B).             \tag{8}
$$
Here are details on the uniformity at small $b$. Use a nonnegative upper sieve of level $X^{b/3}$ on $n$ for the primes **above** $T$ up to the indicated cutoff, multiplying by $B_*\ge0$. The factor $d$ has no prime there, so the density is $1/p$. Evaluate the tests through $T$ with $B_*$ by the same truncation as in (6). All three roots remain disjoint because $d$ is a unit at these primes. Absolute CRT errors are $\ll X^{b/3+o(b)}$ per $d$, negligible even for $b=L^{-1/2}$. Together these products give (8). Without shifted tests omit $V(T)V(B)$.

Sum the ranges $b=a/2,a/4,\ldots$ as long as $b\ge L^{-1/2}$. Equations (7) and (8) cost
$$
        \ll \zeta^{-1/3}
               \sum_b b\min(\zeta,b)^{-1/3}
        \ll a\zeta^{-2/3}+\zeta^{1/3}=o_{\zeta\downarrow0}(1)
$$
in the units of (4). The remainder $d>X^{1-2L^{-1/2}}$ occurs on $O_\zeta(XL^{-1/2})$ integers by (7) and the count of multiples. The starred sum is bounded there by $2^{2/\zeta}$ since all primes exceed $y$. Hölder with the sixth moment of $B_*$ bounds the remaining weighted sum by
$$
               \ll_{\zeta,D,s} X L^{-5/12}(\log L)^{O(1)}
                       =o(XV(X)V(T)V(B)).
$$
Indeed $|B_*|\ll2^{\omega_{\le B}(u)}$ with $\omega_{\le B}$ counting distinct primes through $B$, and its sixth moment is bounded by the Euler product with local factor $1+63/p$. Here $V(X)V(T)\asymp L^{-11/30}$. This proves the two upper bounds of (4).

Finally on $(X,2X]$ the average of $P$ equals $V(T)m_P$ to arbitrary log precision by CRT and the same subpower truncation. The clean average is $(C_*+o(1))V(X)$ by [the one-site mean](../../Arithmetic-Records.tex#L649-L680), or its unrestricted Selberg–Delange calculation. Subtraction gives the last line of (4).

## Reversing the comparison on the error

Use first a fixed smooth weight $\Psi(w/X)$ between zero and one supported on a compact subinterval of $(1/2,3)$. Include the progression and the factor $\Omega(w,v)$ of the [comparison](pair-transfer.md#the-comparison) in all sums below, denoting this summation by $\mathcal S$. The progression can be placed on either endpoint because every candidate prime is $1\bmod108$. In reverse order the smooth weight becomes a translate by $O(1/X)$ in its argument. Replacing it by the untranslated test costs only fixed logarithmic powers by divisor moments.

For $W=U_b$ or $L_b$, replace $\rho(w)$ by $P(w)$ in $\mathcal S(\rho(w)\rho(v)W(u))$. To bound the absolute error let $U(v)$ be the upper sieve at level $X^{1/3}$ for the inert primes in $(T,X^{.01}]$, with main term $m_U\ll V(X)/V(T)$. Then
$$
 \begin{aligned}
 |\mathcal S((\rho(w)-P(w))\rho(v) W(u))|
   &\le \mathcal S(E(w)\rho_T(v) U(v) B_*(u))\\
   &=m_U\mathcal S(E(w)\rho_T(v) B_*(u))+O_A(XL^{-A})\\
   &\ll (\Delta+o_X(1))X V(X)^2 V(B).
 \end{aligned}\tag{9}
$$
In the equality the divisor comparison acts at $v$, with the entire nonnegative error at $w$ as the invariant test and with (2) of the comparison for the third polynomial. In the last line drop the coin weight and use (4). The short opposite sieve supplies the extra ratio $V(X)/V(T)$ even in the last thin ranges of (7).

Now use the comparison at $w$ on $P(w)$ with $G=\rho$ on $v$. This replaces $P(w)$ by $m_P\rho_T(w)$ at arbitrary log precision. Replace $\rho(v)$ by $P(v)$ using (4) in reverse and $|m_P|\ll V(X)/V(T)$. One final comparison at $v$ gives
$$
 \mathcal S(\rho(w)\rho(v)W(u))
   =m_P^2\mathcal S(\rho_T(w)\rho_T(v)W(u))
              +O((\Delta+o_X(1))X V(X)^2 V(B)).                       \tag{10}
$$
At both applications the entire divisor polynomial in $P$ fits below level $X^{1-a/2}$. The hypotheses allow this because $\zeta$ is fixed during the $X$ limit.

## Main term

By the [coin calculation](pair-transfer.md#the-cost-of-the-coins), the independent coin mean on the right in (10) is $1-o(1)$ and factors out. Use the subpower truncation through $T$ and (6) for $W$ in place of $B_*$. This gives
$$
 \begin{aligned}
 \mathcal S(\rho_T(w)\rho_T(v)W(u))
   ={}&\frac X{108}\left(\int_0^\infty\Psi(x)\,dx\right)
           (1+O(e^{-c_3s})+o_X(1))\\
      &\qquad\cdot
        \prod_{p\in I,\ p\le B}(1-3/p)
        \prod_{p\in I,\ B<p\le T}(1-2/p).
 \end{aligned}
$$
Indeed $(1-2/p)(1-1/(p-2))=1-3/p$. The two choices of $W$ sandwich the exact third test on the left side of (10). Remove the coin weight there by the same coin calculation on the original positive population. Substitute (4), take $X\to\infty$, then $\zeta\downarrow0$ and $s\to\infty$. The local products after division by $V(T)^2 V(B)$ converge to the products in (1) and (2) by absolute convergence. Finally squeeze the sharp interval by smooth weights and let their integrals tend to one. This proves both asymptotics. ∎

The third-site modulus in the graph comparison can grow as an arbitrary **fixed** power of $L$. Inserting a sieve of power level in $X$ there would require uniformity beyond the logarithmic error in that comparison.
