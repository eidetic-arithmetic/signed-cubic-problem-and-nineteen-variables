# One quadratic test of the cubic labels on large primes

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [List matrix and quadratic estimate](subpower-forecast.md#the-quadratic-bound) · [The forecast with vanishing split fraction](subpower-forecast.md#the-theorem) · [Finite checks](check_short_forecast.py)

A single positive semidefinite kernel of rank $(\log X)^{o(1)}$ suffices for the strict lower bound. It is specified by the ordinary factorizations and the cubic table through an arbitrarily small fixed power of $X$. The two primes it tests exceed $X^{.39}$. Any fixed inverse log power bound for the off-diagonal sum below suffices. This uses a weaker prediction than the [vanishing split fraction](subpower-forecast.md#the-theorem) and reduces the **number of tests** to the scale of the earlier number of bits.

## A dichotomy at every height

Use $C_X$ for the number of $X<t\le2X$, $t\equiv3\bmod108$ with $t,t-1,t-2$ all free of inert primes outside six in $\mathbb Q(\sqrt[3]2)$. Write $I,S$ for inert and completely split primes outside six, and
$$
  L=\log X,\quad W=\lceil\exp(\sqrt{\log L})\rceil,\quad
  \mathcal P=\{p\text{ prime}:\ X^{.39}<p\le X^{1-\eta},\quad p\equiv1\bmod3\},
  \qquad \lambda(p)=1-3\mathbf1_S(p).
$$
Thus $\lambda$ is $1$ on $I$ and $-2$ on $S$. Use the absolute $\eta$ from [the first-site estimates](subpower-forecast.md#a-first-prime-and-two-lists).

**Theorem.** There exist absolute $d>0$ and integer $C>0$ with the following property. For every sufficiently small fixed $\delta>0$ choose the fixed $\kappa$ of [the list cutoff](subpower-forecast.md#the-matrix). For all sufficiently large $X$ one can form a family $\mathcal B$ of at most $W^C$ functions $\mathcal P\to[0,1]$ using only the height, these parameters, ordinary factorizations and residue classes, and the table of membership in $I$ through $X^\delta$. Either
$$
          C_X\ge d\delta^{2/3} X/L
       \quad\text{or}\quad
          \max_{b\in\mathcal B}\left|\sum_{p\in\mathcal P}
                         \lambda(p)b(p)/p\right|\ge W^{-C}.          \tag{1}
$$
Include the zero function if needed to have a nonempty family. Let
$$
          P_X(p,q)=|\mathcal B|^{-1}
                             \sum_{b\in\mathcal B}b(p)b(q).
$$
This kernel is determined before using the large labels. Its entries are in $[0,1]$, it is positive semidefinite, and its rank is at most $W^C$. If the count in (1) is below the displayed lower bound then
$$
     \sum_{\substack{p,q\in\mathcal P\\|\log(p/q)|>L/W^{4C}}}
           \frac{\lambda(p)\lambda(q)}{pq}\,P_X(p,q)
                              \ \ge\ \tfrac12 W^{-3C}.              \tag{2}
$$
Indeed the sum with all pairs is a mean of squares. For each $p$, the excluded reciprocal mass over $q$ is $O(W^{-4C}+L^{-1})$ by Mertens, and the total mass over $p$ is bounded. This proves (2) from (1).

In particular a bound $O(L^{-a})$ on the left of (2) for **any** fixed $a>0$ and any one admissible fixed pair of cutoffs proves $C_X\gg X/L$. Under $C_X=o(X/L)$ one can also use a table through $X^{o(1)}$ along that sequence, by the same [slow choice of cutoffs](subpower-forecast.md#selecting-a-successful-test-under-failure). No uniform rate in $\delta$ is asserted.

## A short family of contractions

Take a nonnegative matrix $G$ on finite sets with positive measures $\sigma$ on $V$ and $\tau$ on $U$ of total masses at most a large integer $W$. Suppose the marginal measures of $G$ are bounded by $W\sigma,W\tau$. Use
$$
       h_f(u)=\sum_v G(v,u)f(v)/\tau(u),
       \qquad G[K]=\sum_{v,u} G(v,u)K(v,u).
$$
Assume for all real $K(v,u)=\sum_{j=1}^r f_j(v)g_j(u)$ with factors bounded by one that
$$
          G[K^2]\le W^A\int K^2\,d(\sigma\otimes\tau)+E r^2,          \tag{3}
$$
with $A\ge1$ a fixed integer and $E\ge0$ smaller than every fixed inverse power of $W$ as $W\to\infty$.

**Lemma.** For fixed positive integer $a$, set $B=A+4a+12$. For all sufficiently large $W$ we can select at most $W^B$ binary functions $f_i$ such that every $|g|\le1$ satisfies
$$
  \sup_{0\le f\le1}|\langle h_f,g\rangle|\ge W^{-a}
         \quad\Longrightarrow\quad
  \max_i|\langle h_{f_i},g\rangle|\ge W^{-B},                        \tag{4}
$$
where the inner product uses $\tau$. The selection depends only on the matrix, measures and numerical bounds.

**Proof.** At each step select the first binary $f_i$ in a fixed ordering for which some $|g_i|\le1$ satisfies
$$
      |\langle h_{f_i},g_i\rangle|\ge W^{-a},
      \qquad |\langle h_{f_j},g_i\rangle|\le W^{-B}\quad(j<i).
$$
The existence test is two finite linear feasibility problems, one per sign. When the procedure stops, (4) follows since the maximum over the cube occurs at a vertex. We bound the number of steps. The functions $g_i$ in this argument never have to be known in the application.

Suppose $r=W^B$ steps were taken. Put $h_i=h_{f_i}$ and on the real space $L^2(\tau)$ use
$$
       R_i=I+\sum_{j\le i} h_j\otimes h_j,\qquad
       u_i=R_{i-1}^{-1}h_i,\qquad
       m_i=\langle h_i,u_i\rangle,
$$
where $(h\otimes h)x=h\langle h,x\rangle$. Cauchy in the $R_{i-1}$ inner product gives
$$
 W^{-2a}\le m_i\big(\|g_i\|_2^2+
                  \sum_{j<i}\langle h_j,g_i\rangle^2\big)
             \le 2W m_i.
$$
Since $\|h_i\|_\infty\le W$, also
$$
        \|u_i\|_2^2+\sum_{j<i}\langle h_j,u_i\rangle^2
              =m_i\le \|h_i\|_2^2\le W^3.
$$
Consequently $\|u_i\|_\infty\le W+W^{5/2}\sqrt r$ by writing $u_i=h_i-\sum_{j<i}h_j\langle h_j,u_i\rangle$. The rank-one inverse formula gives
$$
       R_{i-1}^{-1}-R_i^{-1}=\frac{u_i\otimes u_i}{1+m_i},
       \qquad \sum_{i\le r} u_i\otimes u_i\le(1+W^3)I.
$$
The second inequality follows by telescoping. The synthesis map from $\ell^2$ with columns $u_i$ therefore has squared norm at most $1+W^3$.

Put $K=\sum_i f_i u_i$. Integrating the squared norm of this synthesis map on the vectors $(f_i(v))_i$ gives
$$
      \int K^2\,d(\sigma\otimes\tau)\le W r(1+W^3).
$$
Apply Cauchy and (3), scaling the second factors by their common supremum bound. We obtain
$$
 \frac{r^2}{4W^{4a+2}}
   \le G[K]^2=\left(\sum_i m_i\right)^2
   \le W^2\left(W^{A+1}r(1+W^3)
                + E r^2 (W+W^{5/2}\sqrt r)^2\right).
$$
For the chosen $B$ the first term on the right is $O(W^{-4})$ times the left side, and the second is negligible since $B$ is fixed. This proves the lemma. ∎

## Applying the lemma twice

Use [the matrix $G$ on lists](subpower-forecast.md#the-matrix) with measure $\sigma(v)=1/\prod_{p\in v}p$ on both spaces. Each list consists of an increasing medium list $m$ of positive-sign primes between $X^\delta$ and $X^{.39}$, then $k=0,1,2$ primes $p_1,\ldots,p_k$ of $\mathcal P$. Set
$$
   s(p)=\mathbf1_S(p),\quad A(v)=\prod_{p\in m}s(p),\quad
   F(v)=A(v)\prod_{j=1}^k s(p_j),\quad F_0(v)=3^{-k}A(v).
$$
By [(5) of the list estimate](subpower-forecast.md#the-matrix) we have $G(A,A)\ge c/3$ with absolute $c>0$ and $G(F,F)\le C_X L/(\delta^{2/3}X)$, writing $G(f,g)=G[f(v)g(w)]$. In particular $G(F_0,F_0)\ge c/243$. Choose $d=c/486$ in (1). When the first alternative of (1) fails, the difference
$$
              G(F_0,F_0)-G(F,F)=G(F_0-F,F_0)+G(F,F_0-F)
$$
is at least $c/486$. On each list we have
$$
        F_0(v)-F(v)=
            \sum_{j=1}^k 3^{-(k-j+1)}
                A(v)\lambda(p_j)\prod_{\ell<j}s(p_\ell).
$$
This is telescoping from the last entry towards the first. Separating the lengths, some orientation of the matrix has a pairing of absolute size at least $c/1944$ between one function in $[0,1]$ and a function of the form
$$
       g(v)=\mathbf1_{\text{length above }Z=k}\,
              A(v)\prod_{\ell<j}s(p_\ell)\cdot\lambda(p_j)/2,        \tag{5}
$$
where $Z=X^{.39}$ and $1\le j\le k\le2$. There are six terms before taking the maximum, with coefficients at most $2/3$ after using (5).

For each orientation apply the lemma with $a=1$, using (4) and [the quadratic estimate (6)](subpower-forecast.md#the-quadratic-bound) of the list argument. All fixed bounds on the measures and marginals fit inside $W$ for sufficiently large $X$. In (3) take a sufficiently large absolute integer $A$ and $E=L^{-b}$ with the absolute $b>0$ there. Hence, for some selected output $h=h_{f_i}$, the pairing $\big|\int h g\,d\sigma\big|$ is at least $W^{-B}$.

For each such output and each $k,j$ use the [single-prime construction](subpower-forecast.md#from-a-list-to-a-single-prime). Take the second space to be $\mathcal P$ with measure $\mu(p)=1/p$. The first space comprises tuples of a medium list $m$ and $k-1$ large primes, with measure $\sigma|_{\rm medium}\otimes\mu^{\otimes(k-1)}$. Give the new matrix density $h(v)$ relative to these measures, where $v$ is obtained by inserting the prime from the second space in position $j$ of the large list, and give density zero for inadmissible lists. Each admissible list occurs once with its measure $\sigma(v)$. The density and marginal bounds are bounded in terms of the fixed cutoffs. Thus (3) holds with $A=1,E=0$ for all sufficiently large $X$.

In the first space the binary function $A(m)\prod_{\ell<j}s(p_\ell)$ paired with $\lambda/2$ on the second gives exactly $\int h g\,d\sigma$. Apply the lemma with $a=B$. For some selected output $h'$ we obtain
$$
                    |\langle h',\lambda/2\rangle|\ge W^{-(4B+13)} .
$$
Use $b=h'/W$ for every selected output at the second step, including both orientations and all $k,j$. These functions take values in $[0,1]$. Their number is at most $6 W^{B+4B+13}$ and the last inequality implies (1) on enlarging $C$. All selections use only the matrices, measures and bounds. The actual functions $A,F,g,\lambda$ above the small table were used to prove that one output works. They are never needed to form the family. ∎

The quadratic estimate on lists is an **upper** estimate for squares of separated sums. It gives the short family without asserting cancellation on that family. In particular (2) still requires an arithmetic estimate involving the large cubic labels.
