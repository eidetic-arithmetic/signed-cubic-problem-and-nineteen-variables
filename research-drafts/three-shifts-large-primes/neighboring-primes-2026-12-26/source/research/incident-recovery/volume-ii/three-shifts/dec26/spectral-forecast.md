# Singular values of the list matrix and a prime kernel by partial trace

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The arithmetic matrix](subpower-forecast.md#the-matrix) · [Its quadratic estimate](subpower-forecast.md#the-quadratic-bound) · [Short-family criterion](short-forecast.md) · [Finite checks](check_spectral_forecast.py)

An upper bound for squares of separated sums controls the singular values of a positive matrix after a small deletion. The argument normalizes the singular vectors by the square root of their **joint** pointwise length. The resulting two Gram matrices have bounded Hilbert–Schmidt norms even for singular vectors of arbitrarily large supremum.

For the three shifts, a partial trace of two spectral projections gives a single test on ordinary primes. It uses singular value decompositions of the observed list matrix and its restrictions, followed by one spectral truncation on primes. There is no enumeration of binary functions. A signed estimate with **any fixed inverse log saving** on this kernel suffices for strict positivity.

## The spectral statement

Take a nonnegative matrix $G$ on two finite sets with positive measures $\sigma,\tau$ of total masses at most $W$, where $W$ is a large integer. Write
$$
     G[K]=\sum_{v,w}G(v,w)K(v,w),\qquad
     \langle f,Tg\rangle_\sigma=G[f(v)g(w)] .
$$
Use real $L^2$ spaces. Suppose that the marginals are at most $W\sigma,W\tau$ respectively. Assume for every $K(v,w)=\sum_{i=1}^s f_i(v)g_i(w)$ with factors bounded by one in absolute value that
$$
        G[K^2]\le W^A\int K^2\,d(\sigma\otimes\tau)+E s^2,           \tag{1}
$$
where $A\ge1$ is a fixed integer and $E\ge0$ is smaller than every fixed inverse power of $W$ as $W\to\infty$. The same bounds hold on all restrictions, by extending the factors by zero.

**Theorem 1.** Delete vertices of total measure at most $256 W^5 E$. The deletions can be chosen so that fewer than $r=W^{A+10}$ singular values of the remaining operator exceed $\theta=W^{-2}$. One can use at most one singular value decomposition per deletion step and one at termination. In particular the original pairings against functions bounded by one are recovered to error at most $256W^6 E+W^{-1}$ by the remaining singular values above $\theta$ and their singular vectors extended by zero.

### Normalizing the singular vectors

Suppose there are at least $r$ singular values above $\theta$ on some current restriction. Take $r$ corresponding left and right singular vectors $f_i,g_i$, separately orthonormal and oriented so their pairings are positive. Write
$$
          u(v)=\big(\textstyle\sum_i f_i(v)^2\big)^{1/2},\qquad
          w_*(w)=\big(\textstyle\sum_i g_i(w)^2\big)^{1/2},\qquad
          N=W^{A+16}.
$$
Define $x_i=f_i\mathbf1_{u\le N}/\sqrt u$ and $y_i=g_i\mathbf1_{w_*\le N}/\sqrt{w_*}$, setting all quotients at zero to zero. Both families are bounded by $\sqrt N$. The Gram matrix $D=(\int x_i x_j\,d\sigma)_{i,j}$ satisfies
$$
 \begin{aligned}
     \|D\|_{\rm HS}^2
       &\le\iint
          \frac{\big(\sum_i f_i(v) f_i(v')\big)^2}{u(v)u(v')}
                                                     \,d\sigma(v)d\sigma(v')\\
       &\le\iint
          \frac{\big(\sum_i f_i(v) f_i(v')\big)^2}{u(v)^2}
                                                     \,d\sigma(v)d\sigma(v')
        \le \sigma(V)\le W .
 \end{aligned}
$$
The middle inequality uses the arithmetic mean of the two inverse squares, then symmetry. In the last one integrate first in $v'$ and use orthonormality. The same bound holds for the Gram matrix of $y_i$. Pairing the Gram matrices gives
$$
        \int\left(\sum_i x_i y_i\right)^2d(\sigma\otimes\tau)\le W.
$$
Thus with $D_0=\{u\le N,\ w_*\le N\}$, Cauchy and (1) give
$$
 \left|G\left[\mathbf1_{D_0}\sum_i f_i g_i\right]\right|^2
     \le G[u w_*]\,G\left[\left(\sum_i x_i y_i\right)^2\right]
     \le W r\left(W^{A+1}+E N^2 r^2\right).
$$
Here the two marginal bounds and $\int u^2\,d\sigma=\int w_*^2\,d\tau=r$ give $G[u w_*]\le Wr$. The last expression is less than $(r\theta/2)^2$ for large $W$. The full pairing exceeds $r\theta$. By pointwise Cauchy on the omitted terms we obtain
$$
                 G[\mathbf1_{D_0^c}u w_*]\ge r\theta/2 .             \tag{2}
$$

### Removing a small pair of sets

We use the [superlevel argument for a positive matrix](odd-prime-cycles.md#removing-exceptional-vertices-in-a-positive-kernel). Put $J=16W^3$. Pairs with $u>J w_*$ or $w_*>Ju$ contribute at most $2Wr/J=r\theta/8$ to (2), by the marginal bounds. On the other pairs in (2), both lengths exceed $N/J$ and $u w_*\le J\min(u^2,w_*^2)$. For $s\ge0$ put
$$
  U_s=\{u>N/J,\ u^2>s\},\qquad V_s=\{w_*>N/J,\ w_*^2>s\}.
$$
The integral in $s$ of $G(U_s,V_s)$ is at least $r\theta/(4J)$, while that of $\sigma(U_s)+\tau(V_s)$ is at most $2r$. Hence for some $s$
$$
       G(U_s,V_s)\ge c_*(\sigma(U_s)+\tau(V_s))>0,\qquad
       c_*=\theta/(8J)=1/(128W^5).                                   \tag{3}
$$
One may scan the finitely many common superlevel rectangles in order. Each has total vertex measure at most $2rJ^2/N^2$, which is at most $h=c_*/(4W^A)$ for large $W$.

Delete such a pair whenever the singular value test fails. If $m$ is the accumulated vertex measure, the removed rectangles are disjoint and contained in the product of the two removed sets. Positivity and (1) with their indicators give
$$
                       c_* m\le W^A m^2+E .
$$
No step can first reach $m\ge h$, since then $m\le2h$ and $m\le2E/c_*<h$. Thus always $m\le2E/c_*$. The procedure terminates on the finite spaces. Fix all orderings, resolving singular vector ties for instance by projecting the ordered coordinate basis onto each left singular space and orthonormalizing, then obtaining the right vectors by the adjoint. The removed vertices cost at most $Wm$ in a bounded pairing. The final discarded singular values cost at most $\theta W$ by Cauchy. This proves Theorem 1. ∎

## The prime kernel

Let $C_X$ count $X<t\le2X$, $t\equiv3\bmod108$ with all three integers $t,t-1,t-2$ avoiding inert primes outside six in $\mathbb Q(\sqrt[3]2)$. Denote the inert and completely split classes by $I,S$. Put
$$
 L=\log X,\qquad W=\lceil\exp(\sqrt{\log L})\rceil,\qquad
 \mathcal P=\{p\text{ prime}:\ X^{.39}<p\le X^{1-\eta},\ p\equiv1\bmod3\},
 \quad \mu(p)=1/p,\quad \lambda(p)=1-3\mathbf1_S(p).
$$
Choose $\eta,\delta,\kappa$ as in [the construction of the list matrix](subpower-forecast.md#a-first-prime-and-two-lists), so $\eta$ is absolute, $\delta$ can be arbitrarily small fixed, and $\kappa$ is fixed after $\delta$. The measure on each list space is $\sigma(v)=1/\prod_{p\in v}p$.

**Theorem 2.** For an absolute integer $C>0$ one can form a positive semidefinite kernel $P_X$ on $\mathcal P$, with entries in $[0,1]$ and rank at most $W^C$, by the spectral calculations below. They require only the list matrix and ordinary prime names. In particular the cubic table through $X^\delta$ suffices. For some absolute $d>0$, at every sufficiently large $X$ either $C_X\ge d\delta^{2/3} X/L$ or
$$
      \sum_{\substack{p,q\in\mathcal P\\|\log(p/q)|>L/W^{2C}}}
          \frac{\lambda(p)\lambda(q)}{pq}P_X(p,q)\ge W^{-C}.          \tag{4}
$$

### Projecting at each end

Apply Theorem 1 to the [arithmetic matrix](subpower-forecast.md#the-matrix) using its [quadratic estimate (6)](subpower-forecast.md#the-quadratic-bound). Choose an absolute integer $A$ large enough there. The fixed bounds for the measures and marginals are below $W$ for sufficiently large $X$ and $E=L^{-b}$ is smaller than any fixed inverse power of $W$. Let $\Pi_1,\Pi_2$ be the orthogonal projections onto the retained left and right singular spaces above $\theta$, with vectors extended by zero. The spaces each have dimension below $r$.

A list $v$ has a medium list $m$ of entries at most $X^{.39}$, followed by $k=0,1,2$ entries $p_1,\ldots,p_k$ in $\mathcal P$. If the count in Theorem 2 is small with $d=c/486$, the [telescoping argument](short-forecast.md#applying-the-lemma-twice) gives a pairing of absolute size at least $c/1944$ between two functions bounded by one, one of which is of the form
$$
       g(v)=\mathbf1_{\text{specified } k}\,
                \beta(m,(p_\ell)_{\ell\ne j})\lambda(p_j)/2,
                  \qquad 1\le j\le k\le2,\quad |\beta|\le1.          \tag{5}
$$
Here $c$ is the absolute lower-bound constant of [the first prime calculation](subpower-forecast.md#a-first-prime-and-two-lists). Indeed on each of the two lists one replaces the split indicators above $X^{.39}$ by $1/3$ successively, keeping all medium labels. The fully replaced pairing is at least $c/243$ by the two-neighbor sieve. The true pairing is at most $C_X L/(\delta^{2/3}X)$. Each replacement contributes a factor $\lambda(p_j)/3$ and there are at most six terms after separating lengths and orientations.

For the side $i$ carrying (5) this gives
$$
                        \|\Pi_i g\|_2^2\gg W^{-3}.                  \tag{6}
$$
Indeed Theorem 1 loses $o(1)$ on this pairing. The remaining operator has norm at most $W$ by the two marginal bounds, and the opposite function has norm at most $\sqrt W$.

### Tracing out all entries except one

Let $e_{i,\ell}$ be the orthonormal basis furnished by the singular vectors for $\Pi_i$. For each $(k,j)$ as in (5) take the space of tuples $u$ of a medium list and $k-1$ large primes, with measure
$$
                \pi_k=\sigma|_{\rm medium}\otimes\mu^{\otimes(k-1)}.
$$
This has bounded mass at fixed cutoffs, hence mass at most $W$ eventually. Write $e_{i,\ell}^{k,j}(p,u)$ for the value at the list obtained by inserting $p$ in position $j$ among the large primes, with value zero for any inadmissible list. Each admissible list of this length is now represented once with exactly its measure under $\mu\otimes\pi_k$.

Form the kernel
$$
    K_0(p,q)=
        \sum_{i=1}^2\sum_{1\le j\le k\le2}\sum_\ell
           \int e_{i,\ell}^{k,j}(p,u)e_{i,\ell}^{k,j}(q,u)\,d\pi_k(u).
                                                                    \tag{7}
$$
This is the sum of partial traces of the projections on the indicated list coordinates, and is independent of the bases of their ranges. It is positive semidefinite on $L^2(\mu)$ and has trace
$$
                    \sum_p\mu(p)K_0(p,p)\le6r .
$$
In fact for each summand with fixed $i,k,j,\ell$ this trace is at most $\|e_{i,\ell}\|_2^2=1$. The inner products with $g$ in (6) satisfy
$$
 \begin{aligned}
     \|\Pi_i g\|_2^2
       &=\frac14\sum_\ell
          \left|\int\beta(u)\sum_p\mu(p)\lambda(p)e_{i,\ell}^{k,j}(p,u)
                                              \,d\pi_k(u)\right|^2\\
       &\le \frac W4\langle\lambda,K_0\lambda\rangle_\mu .
 \end{aligned}
$$
The unknown function $\beta$ has disappeared by Cauchy. Consequently
$$
                     \langle\lambda,K_0\lambda\rangle_\mu\ge W^{-5} \tag{8}
$$
for sufficiently large $X$ under the small-count hypothesis.

### Bounded entries and low rank

Put $M=W^{A+11}$ and $D=M^4 W^{20}$. The trace and operator norm of $K_0$ are at most $M$. Keep just its eigenvalues above $W^{-7}$ on $L^2(\mu)$ to form $K_1$ of rank at most $M W^7$. This costs at most $4W^{-6}$ in (8), since $\mu(\mathcal P)\le W$ eventually. Zero out the rows and columns where $K_1(p,p)>D$, obtaining $K_2$. This compression removes a set of $\mu$-mass at most $M/D$ and costs at most
$$
                         8M\sqrt{WM/D}=o(W^{-5})
$$
in the quadratic pairing, by the operator norm bound and Cauchy. The entries of $K_2$ are bounded in modulus by $D$ by positivity of its two-by-two minors.

Use $P_X(p,q)=(1+K_2(p,q)/D)/2$. The constant kernel contributes a nonnegative square in the full pairing. Hence the full sum is at least $W^{-5}/(4D)$ for large $X$. Taking $C=4(A+11)+28$ gives the claimed rank bound. Removing the close pairs costs $O(W^{-2C}+1/L)$ by the prime harmonic bound used in [the short-family criterion](short-forecast.md#a-dichotomy-at-every-height). This proves (4). ∎

Equation (8) is an alternative test with no eigenvalue truncation on the prime space, with a trace bound in place of an entrywise bound. The construction does not supply the arithmetic cancellation on the tested primes.
