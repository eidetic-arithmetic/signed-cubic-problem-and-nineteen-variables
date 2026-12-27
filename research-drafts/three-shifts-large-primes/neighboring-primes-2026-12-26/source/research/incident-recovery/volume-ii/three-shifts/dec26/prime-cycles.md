# A signed cycle of ordinary primes, with the cubic test below any prescribed power

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Closed trace](path-cycles.md) · [Simple cycles](path-cycle-cofactors.md) · [Named giant factors](pair-partitions.md) · [One band](band-survival.md) · [Checks](check_prime_cycles.py)

The retained cofactors of a closed path can all be **ordinary primes two modulo three above $X^{1-\epsilon}$**. They can even belong to prescribed sets of prime names. The transient integer labels are below $X^\epsilon$. The reading at the third site is a centered function of a small initial sieve and the count of ordinary primes two modulo three in a single interval below $X^\epsilon$. No cubic splitting test above the initial sieve is used anywhere.

The two ingredients are the independence of the named factors of the two clean integers and a change of centering. The constant term of the centered reading is subtracted on the whole progression, allowing us to use the pair theorem with no third sieve. Its size supplies the missing one-third power of the logarithm in the upper bound.

## An ordinary prime graph

Write $L=\log X$ and use all rows $X<t\le2X$, $t\equiv3\pmod {108}$ and $n_i=(t-i)/(3-i)$. Fix distinct $A,B,C$ in $\{0,1,2\}$. Let $\rho_Y$ denote avoidance through $Y$ of inert primes outside six in $\mathbb Q(\sqrt[3]2)$. Fix $0<\epsilon<1/4$, an integer $k>1/\epsilon$ and any sufficiently small $0<\delta<1/(10k)$. Take $Y=X^\delta$ and choose fixed ranges $0<\alpha_i<\beta_i<\delta$ for $i=A,B$. At each site take **any** sets $\mathcal Q_i$ of primes
$$
           X^{1-\beta_i}<q\le X^{1-\alpha_i},\qquad
           q\equiv2\pmod3,\qquad
           \sum_{q\in\mathcal Q_i}1/q\ge\eta
$$
with a fixed $\eta>0$ small enough for the ranges. The sets may vary with the height.

A row is eligible at $i$ if $n_i=q_i g_i$ for $q_i\in\mathcal Q_i$. This is a unique factorization into the indicated prime and its cofactor, with $g_i<Y$. Let $E_i$ be the eligibility indicator. At vertex $q_i$ draw uniformly among **all** rows with this vertex. The available integers $g_i$ run through the full height interval in their unit progression modulo $108/(3-i)$. The step matrix $K_i$ is zero off the eligible rows. Start uniformly on all rows. As in [the closed path test](path-cycles.md#statement), perform $n=4\lfloor L/2\rfloor$ steps at $B,A,\ldots,B,A$ and impose $t_n=t_0$ with no renormalization.

Define
$$
 a=(1-\delta/2)/k,\quad b=(1-\delta/4)/k,\qquad
 R=\#\{p\mid n_C:\ p\text{ prime},\ p\equiv2\pmod3,\ X^a<p\le X^b\}.
$$
We have $R\le k$ for sufficiently large $X$. For any real function $h$ on $\{0,\ldots,k\}$ with values in $[0,1]$, put
$$
 \begin{aligned}
      G_h(t)&=\rho_Y(n_C)h(R),\qquad \mu_h=\mathbb E G_h,\\
      F_h(t)&=E_A E_B\rho_Y(g_A)\rho_Y(g_B)(G_h(t)-\mu_h).
 \end{aligned}                                                       \tag{1}
$$
The expectation is on all rows and $F_h$ is zero if either label is missing. Use the signed sum
$$
             T_n(h)=\mathbb E\left[\mathbf1_{t_n=t_0}
                         \prod_{j=0}^{n-1} F_h(t_j)\right].
$$
Use $T_n^\#(h)$ with [both simple-cycle deletions](path-cycle-cofactors.md#the-additional-deletions). In the first deletion replace $P^{1/10}$ by $X^{\alpha_*/4}$, where $\alpha_*=\min_i\alpha_i$. Thus for a fixed $Q=L^D$ with $D$ sufficiently large, the prime factors above $Q$ of the $3n$ integers $g_A,g_B,n_C$ and the $n$ common vertex primes are pairwise disjoint.

**Theorem.** Always $0\le T_n(h)^{1/n}\le C/L$. If the strict clean count is $o(X/L)$ along a sequence, then for sufficiently large $X$ on this sequence
$$
                  T_n^\#(h)\ge(c/L)^n                               \tag{2}
$$
in each of the following cases.

* The single indicator $h(r)=\mathbf1_{r=k}$.
* The single positive weight $h(r)=v^{k-r}$ with any sufficiently small fixed $v>0$.
* At least one function $h(r)=z^r$ among **any** $k+1$ prescribed distinct $0<z<1$. The numbers $z$ may all be arbitrarily close to one.

The constants are uniform over the sets of prime names, with the fixed mass lower bound. The choice among finitely many $z$ can be fixed on a subsequence. A root bound $o(1/L)$ in one of the single-function tests, or at every one of the prescribed nodes, suffices for the strict lower bound. The fixed exponents $\epsilon,\delta$ can be arbitrarily small, in that order.

In particular each retained contributing cycle uses $n$ **distinct ordinary primes** at its vertices. At a row their relation is exactly
$$
                (3-A)q_Ag_A-(3-B)q_Bg_B=B-A.
$$
The primes are the retained labels throughout one step each. All direct inert tests in (1) use only primes through $Y$.

## Two masses on the original progression

Write $D_*=E_A E_B\rho_Y(g_A)\rho_Y(g_B)$. A vertex prime is necessarily allowed, so this is exactly the event that both integers are clean and have the indicated giant factors. We have
$$
                  \mathbb E D_*\gg L^{-2/3}.                        \tag{3}
$$
For clarity use [the uniform divisor result (2)](pair-partitions.md#the-conditional-law) twice under the clean-pair law with no third sieve. At each site the sum of the divisibility indicators of the indicated primes is precisely the eligibility indicator, as their products exceed $2X$. The prime names at the opposite site are recorded in the integer left after deleting the candidate primes there. For each application take the fixed exponent in that estimate strictly below $\alpha_*$. It gives the product of the two one-site main terms up to $o(1)$ in the clean-pair law. Each main term is
$$
          \sum_{q\in\mathcal Q_i}\frac1q(1-\log q/L)^{-1/3}
$$
and is bounded above by a fixed constant and below by $\eta$. The [clean-pair count (2)](pair-asymptotic.md#the-asymptotic-for-two-clean-sites-with-a-third-sieve) gives (3).

Write $h_*(r)=\mathbf1_{r=k}$. Then
$$
              \mu_{h_*}\gg L^{-1/3},\qquad
              \mu_h\ll L^{-1/3},\qquad
              \mathbb E[D_*\rho_Y(n_C)]\ll L^{-1}.                  \tag{4}
$$
The two upper estimates follow by sieving through $Y$ on one and three sites respectively, since $D_*=1$ forces both pivot integers clean. For the lower bound use the [top coefficient argument](band-survival.md#the-starting-distribution-and-its-survival). For any product $d$ of $k$ distinct band primes count $n_C=d e$ with $e$ fully clean. It runs through one unit progression at scale comparable to $X/d\ge X^{\delta/4}$. The [single clean count](../../Arithmetic-Records.tex#L649-L688) gives $\gg X/(dL^{1/3})$ rows uniformly, and $\sum 1/d$ tends to $(\frac12\log(b/a))^k/k!>0$ by Mertens. No row is counted twice since $(k+1)a>1$. Finally $R=k$ leaves the cofactor at most $2X^{\delta/2}<Y$, hence $G_{h_*}=1$ itself implies complete cleanliness at $C$.

Under failure we obtain
$$
     \mathbb E F_{h_*}
        =\mathbb E D_*G_{h_*}-(\mathbb E D_*)\mu_{h_*}
        \le -c_0/L                                                   \tag{5}
$$
for some fixed $c_0>0$. For $h(r)=v^{k-r}$ the increase in this mean is at most $v\,\mathbb E[D_*\rho_Y(n_C)]$, proving the same assertion with a smaller constant. The polynomial $\mathbb E F_{z^{(\cdot)}}$ in $z$ has degree at most $k$ and its leading coefficient is (5). Interpolation gives the third alternative in absolute value.

## The signed trace

Put $S_h=K_A M_{F_h}K_B$. Then $N T_n(h)=\|S_h\|_{S^n}^n$ with $N$ the number of rows by [the trace identity (5)](path-cycles.md#the-operator-and-the-clean-atom). Its pairing with the constant vector divided by $N$ is $\mathbb E F_h$ because the row weight includes both eligibility indicators. Thus in each specified case $\|S_h\|_{\rm op}\gg 1/L$ under failure. No test of the vertex prime is needed in the pairing.

We check the matching upper bound in every fiber. Its length is $\asymp X/q_i\gg X^{\alpha_*}$. The absolute values are bounded by
$$
      \rho_Y(n_A)\rho_Y(n_B)(\rho_Y(n_C)+\mu_h)
$$
on contributing rows. Sieve the two terms through $X^{\alpha_*/1000}$ at level $X^{\alpha_*/10}$. The corresponding primes are units at the pivot and the roots are distinct. The two contributions to the absolute row or column bound are $O(L^{-1})$ and $O(L^{-2/3}\mu_h)$ respectively. By (4) both are $O(L^{-1})$. The Schur bound and $N^{1/n}\asymp1$ now give both asserted estimates before deletions.

Finally [the relative deletion proof](path-cycle-cofactors.md#truncation-and-labels-at-a-row) applies as follows. At the two pivots each eligible cofactor $m_i$ of that proof is now the single declared prime $q_i>Y$ retained on its edge. All free labels are $<Y$. Every one-residue probability is $O(q^{-1}+X^{-\alpha_*})$ for a prime $q>Q$ by the same interval count, unless impossible, and the bound for products $X^{o(1)}$ is unchanged. In the removal of excessive small parts take the first divisor crossing $X^{\alpha_*/4}$, at most $QX^{\alpha_*/4}$, and in the divisor-count truncation use products through $X^{\alpha_*/4}$. Both moduli are within the available interval length. The centered edge estimate uses only one prime on the edge, and its repeated hit from the other pivot costs $O(X^{-\alpha_*})$. All further steps use the projections, $|F_h|\le1$ and these bounds only. Thus [estimate (1)](path-cycle-cofactors.md#the-additional-deletions) holds, and gives (2).

All occurrences of a common vertex are now forced to be on its one incident step. The [absence of other affine incidences](path-cycle-cofactors.md#affine-incidences) follows with the vertex primes above $Y$ and every changing label below $Y$. This proves the theorem. $\square$

The remaining estimate in this form concerns cycles with ordinary prime vertices and one centered count at the third site. The known marginal of the count on an ordinary integer fixes $\mu_h$ but does not give that estimate along the cycles.
