# A negative moment on odd cycles of three prime sets

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Ordinary prime vertices](prime-cycles.md) · [Two-site comparison](pair-partitions.md#the-conditional-law) · [Simple cycles](path-cycle-cofactors.md) · [Checks](check_odd_prime_cycles.py)

Use three vertex sets, visiting them in the order $0,1,2,0,\ldots$. A row joining two vertices reads the remaining site. There is a probability law on simple cycles that uses just the two clean sites of each row. If the strict lower bound fails, the centered readings around a long odd cycle have a **negative** product in expectation, with signed root tending to $-1$. This gives a sign criterion in place of an absolute upper bound for an even moment. It also fixes the sign of a high Fourier coefficient when the readings count ordinary prime factors with weights arbitrarily close to one.

The main steps are to remove exceptional vertices using the uniform comparison on named prime sets, and to preserve a single negative eigenvalue in a non-self-adjoint product when deleting repeated primes.

## The probability law and the sign criterion

Let $t$ range over $X<t\le2X$, $t\equiv3\bmod108$, let $N$ be the number of such rows, $n_i=(t-i)/(3-i)$ and $L=\log X$. Write $\rho_Y$ for avoidance of inert primes outside six of $\mathbb Q(\sqrt[3]2)$ through $Y$. Fix
$$
  0<\epsilon<1/4,\qquad k>1/\epsilon\text{ an integer},\qquad
  0<\delta<1/(10k),\qquad Y=X^\delta .
$$
At all three sites $i=0,1,2$ take any sets $\mathcal Q_i$ of primes as in [the ordinary prime graph](prime-cycles.md#an-ordinary-prime-graph), with fixed $0<\alpha_i<\beta_i<\delta$, $\alpha_*=\min_i\alpha_i$ and fixed $\eta>0$,
$$
  X^{1-\beta_i}<q\le X^{1-\alpha_i},\qquad q\equiv2\bmod3,\qquad
  \sum_{q\in\mathcal Q_i}1/q\ge\eta .
$$
The three sets may be in disjoint ranges. Put $N_{i,q}=\#\{t:q\mid n_i\}$, $w_i(q)=N_{i,q}/N$. A restriction $V_i\subset\mathcal Q_i$ will be called large if $w_i(\mathcal Q_i\setminus V_i)=o(1)$, summing these weights.

At a site with $n_i=q_i g_i$ for $q_i\in\mathcal Q_i$ the vertex prime is unique and $g_i<Y$. Set $D_i=\rho_Y(g_i)$ there and $D_i=0$ if no such vertex exists. At a reading site $l$ put
$$
 \begin{aligned}
  a&=(1-\delta/2)/k,\qquad b=(1-\delta/4)/k,\\
  R_l&=\#\{p\mid n_l:p\text{ prime},\ p\equiv2\bmod3,\ X^a<p\le X^b\},\\
  G_l&=\rho_Y(n_l)\mathbf1_{R_l=k},\qquad
  \mu_l=\mathbb E_t G_l,\qquad H_l=G_l/\mu_l-1 .
 \end{aligned}
$$
The means use the original uniform row law. As in [the two masses](prime-cycles.md#two-masses-on-the-original-progression), $R_l\le k$, $\mu_l\asymp L^{-1/3}$, and either $D_i=1$ or $G_i=1$ certifies complete avoidance at $i$. For the last implication the $k$ primes leave a cofactor $\le2X^{\delta/2}<Y$.

Take any odd positive $r\asymp L$, $n=3r$. On $V_0,V_1,V_2$ choose a cyclic list of vertices $q_s\in V_{s\bmod3}$ and rows $t_s$, $0\le s<n$, with subscripts cyclic. For each $s$ let $i=s\bmod3$, $j=i+1\bmod3$ and $l=i+2\bmod3$. Require on row $t_s$ that
$$
        n_i=q_s g_i,\qquad n_j=q_{s+1}g_j,\qquad D_iD_j=1 .
$$
Use the following deletions with $D=\lceil K\log L\rceil$, $Q=L^B$, $K$ sufficiently large and then $B$ sufficiently large.

* On each row the part of each $n_i,n_j,n_l$ through $Q$ is at most $X^{\alpha_*/4}$. At most $D$ distinct primes above $Q$ divide $g_i g_j n_l$.
* The $3n$ integers $g_i,g_j,n_l$ on their respective rows and the $n$ vertex primes, each vertex included once, have pairwise disjoint prime supports above $Q$.

In particular all vertex primes are distinct. Give a retained list weight $\prod_s N_{i,q_s}^{-1}$, where $i=s\bmod3$ in the product. Divide by total weight to obtain the probability $\mathbb P_V^\#$. No reading $H_l$ occurs in this probability.

**Theorem.** There are large $V_i$ on which the law exists for all sufficiently large $X$, also after any further large restrictions. If the strict count of rows clean at all three sites is $o(X/L)$ on a sequence, one can choose large $V_i$ there such that for all further large restrictions, including the $V_i$ themselves,
$$
 \lim_{X\to\infty}
 \left(\mathbb E_V^\#\prod_{s=0}^{n-1}H_{(s+2)\bmod3}(t_s)\right)^{1/n}
       =-1 .                                                        \tag{1}
$$
Here and below the root is the real odd root. The same vertex sets work for every odd $r\asymp L$.

Thus for just one choice of the initial prime sets and $r$, eventual nonnegativity of this expectation on every large restriction supporting the law would suffice for the strict lower bound. It would even suffice to find, inside each large restriction along each sequence, a further large restriction with the law and a subsequence on which the signed root stays above $-1$ by a fixed amount.

For a version with smooth weights let $P_V(z)$ be the expectation in (1) with every reading replaced by
$$
 \frac{\rho_Y(n_l)z^{R_l}-\mathbb E_t[\rho_Y(n_l)z^{R_l}]}{\mu_l}.
$$
For every fixed $0<u<v<1$, on the same restrictions in the event of failure,
$$
 \left(\int_0^{2\pi} P_V\left(\frac{u+v}2+\frac{v-u}2\cos\theta\right)
                 \cos(kn\theta)\frac{d\theta}{2\pi}\right)^{1/n}
       \longrightarrow -\left(\frac{v-u}{4}\right)^k .              \tag{2}
$$
Indeed the degree is at most $kn$. Its coefficient at degree $kn$ is the expectation in (1), and the indicated integral selects exactly this coefficient times $((v-u)/4)^{kn}$. The interval can lie arbitrarily close to one.

## Removing exceptional vertices in a positive kernel

Here is the operator fact used to handle long cycles. Use finitely many finite measure spaces with total masses bounded above, varying along a sequence. For finitely many pairs of different spaces take nonnegative matrices $A$ between their $L^2$ spaces with uniformly bounded row sums and adjoint row sums. Suppose on each pair there is an integral kernel $P$ with uniformly bounded density against the two measures and
$$
    \sup_{|f|,|g|\le1}|\langle f,(A-P)g\rangle|=o(1).                \tag{3}
$$
Then one can delete sets of measure $o(1)$ in each space so that on the remaining sets all $\|A-P\|_{\rm op}=o(1)$. These bounds persist under arbitrary further restrictions, by compression.

To prove this, consider any remaining pair with measures $\nu,\nu'$ and norm exceeding a fixed $\tau>0$. Take real unit tests $f,g$ witnessing this for real matrices, the case needed here. The same proof uses absolute values for complex tests in (3). For any fixed small $h>0$ we will find sets $U,W$ of total measure at most $h$ with
$$
      \langle\mathbf1_U,A\mathbf1_W\rangle
                      \ge c_\tau(\nu(U)+\nu'(W))>0,                 \tag{4}
$$
where $c_\tau>0$ is independent of $h$.

The contribution with $|f|,|g|\le T$ is $o(1)$ by (3) for fixed $T$. In the integral against $A+|P|$, pairs with $|f|>J|g|$ or $|g|>J|f|$ contribute $O(1/J)$ by the row and column bounds, since $|fg|\le |f|^2/J$ or $|g|^2/J$, respectively. Take $J$ sufficiently large in terms of $\tau$. The remaining pairs outside the first contribution lie in $|f|,|g|>T/J$ on sets of measures at most $J^2/T^2$ each. The $|P|$ contribution there is $O(J^2/T^2)$ by Cauchy. Take $T$ large in terms of $J,\tau,h$. On comparable pairs $|fg|\le J\min(|f|^2,|g|^2)$. Consequently the integral against $A$ of the minimum of the squared functions, each set to zero at values of modulus $\le T/J$ before squaring, is at least $\tau/(2J)$. Integrating their common superlevel rectangles gives (4) since the integral of the two superlevel measures sums to at most two. This argument is uniform over restrictions.

Greedily remove both sets of (4) whenever any remaining pair has norm exceeding $\tau$. With $m$ the total measure removed so far, the mass removed in these rectangles is at least $c_\tau m$. It is bounded above by the sum on all pairs of the original $A$ on the product of the two removed sets. This is $\le C m^2+o(1)$ by (3). Choose $h$ so small that $2Ch<c_\tau/2$. No step can first reach $m\ge h$ since its new total would be at most $2h$. Thus $m=o(1)$ at termination, which is finite on the finite spaces. Take $\tau$ down to zero by a diagonal choice. This proves the operator fact.

## The three kernels

Use the pair density from [the clean-pair asymptotic (2)](pair-asymptotic.md#the-asymptotic-for-two-clean-sites-with-a-third-sieve),
$$
    \gamma=C_*^2 V(X)^2\prod_{p\in I}\frac{1-2/p}{(1-1/p)^2}
                    \asymp L^{-2/3}
$$
in its notation. Write
$$
 x_i(q)=(1-\log q/L)^{-1/3},\qquad b_i=\|x_i\|_{2,w_i},\qquad e_i=x_i/b_i.
$$
Here $b_i\asymp1$ since $w_i(q)=1/q+O(1/X)$ with summable error $o(1)$ on these sets. Keep $b_i$ fixed when restricting. Let $J_i$ map a function on the vertices to its value at the vertex of a row, zero if absent. It is an isometry from $\ell^2(w_i)$ into uniform row $L^2$. Its adjoint averages over the full fiber of a prime. Define maps from site $j$ to site $i$ by
$$
 A_{ij}=J_i^*M_{D_iD_j/(\gamma b_i b_j)}J_j,\qquad
 S_{ij}=J_i^*M_{D_iD_j H_l/(\gamma b_i b_j)}J_j,                     \tag{5}
$$
where $M$ multiplies by the indicated row function.

The absolute row and adjoint row sums are bounded by constants. Indeed either fiber has length $\gg X^{\alpha_*}$. As in [the signed trace estimate](prime-cycles.md#the-signed-trace), sieve through $X^{\alpha_*/1000}$ at level $X^{\alpha_*/10}$ on two or three sites. The roots are distinct, and the pivot prime is larger than the sieve range. This gives bounds $O(L^{-2/3})$ for $D_iD_j$ and $O(L^{-1})$ for $D_iD_j G_l$, which suffice by the sizes of $\gamma,\mu_l$.

The [uniform conditional law (2)](pair-partitions.md#the-conditional-law) gives (3) for $A_{ij}$ with $P=e_i e_j^*$. To see this, under the clean pair law apply that result to the divisibility sum with arbitrary bounded coefficients on $\mathcal Q_i$ and the test of the other named prime on $\mathcal Q_j$. The latter is determined by the opposite integer after deletion of the candidate primes. Then apply the same result to the second named prime alone. Both applications can take a fixed exponent below $\alpha_*$. The resulting main terms are the pairings of the two tests with $x_i,x_j$ using weights $1/q$, up to conjugating the first test. Replacing those weights by $w_i,w_j$ costs $o(1)$. Dividing by $b_i b_j$ and using the pair count gives (3).

Hence on common large restrictions and every further large restriction,
$$
                      A_{ij}=e_i e_j^*+o_{\rm op}(1),               \tag{6}
$$
where from now on $e_i$ denotes the unit renormalization of its restriction. The change in norm from this renormalization is $o(1)$.

Under failure the nonnegative matrix $A_{ij}+S_{ij}$ has total mass $o(1)$, by (5) and $\mathbb E_t D_iD_j G_l=o(1/L)$. Remove vertices of row or adjoint row sum greater than the square root of this mass, for each nonzero such matrix. This costs $o(1)$ in each space. By Schur's test on what remains,
$$
                      S_{ij}=-e_i e_j^*+o_{\rm op}(1).              \tag{7}
$$
This step is the only further choice of restrictions under failure. Neither choice depends on the cycle length.

## The odd trace after the deletions

Use $B_{ij}$ for either the positive family $A_{ij}$ of (6) or, under failure, the signed family $S_{ij}$ of (7). Denote the respective signs by $\xi=1,-1$. Write $F_{ij}$ for the multiplier in (5) and
$$
          M=B_{01}B_{12}B_{20}=\xi e_0 e_0^*+o_{\rm op}(1).
$$
It has one simple eigenvalue $\lambda=\xi+o(1)$, real since $M$ is real, and all remaining eigenvalues are $o(1)$. The trace of $M^r$ sums $\prod_s (F_{ij}(t_s)/N_{i,q_s})$ around the lists before deletions. This follows directly by expanding $J_i^*$. We show that the sum $T^\#(B)$ with both deletions satisfies
$$
                       T^\#(B)=(1+o(1))\lambda^r .                 \tag{8}
$$

Take independent marks $z_p=2e^{i\theta_p}$ at all primes $Q<p\le2X$ with angle density $(1+\cos\theta)/(2\pi)$. Thus $\mathbb E z_p=1$ and $\mathbb E z_p^j=0$ for integers $j\ge2$. Let $U_{ij}$ replace $F_{ij}$ by zero outside the first deletion's allowed rows and multiply it on those rows by $\prod_{p\mid g_i g_j n_l,\ p>Q}z_p$, one factor per distinct prime. The three site integers are pairwise coprime outside six. Write $Z_i$ for the diagonal with entries $z_q$ on the vertex space. The same marks are used in every role. There are no conjugations in
$$
       M_z=U_{01}Z_1 U_{12}Z_2 U_{20}Z_0,\qquad
       T^\#(B)=\mathbb E_z\operatorname{Tr}(M_z^r).                 \tag{9}
$$
The expectation enforces exactly the second deletion, with a single mark per vertex occurrence.

For clarity the estimates needed from [row deletion](path-cycle-cofactors.md#truncation-and-labels-at-a-row) and [edge deletion](path-cycle-cofactors.md#marking-a-retained-cofactor-once-per-edge) are, with $m=2n$,
$$
 \begin{aligned}
 (\mathbb E_z\|U_{ij}-B_{ij}\|_{\rm op}^m)^{1/m}&\le L^{-90},\\
 (\mathbb E_z\|B_{ij}(Z_j-I)B_{jl}\|_{\rm op}^m)^{1/m}&\le L^{-90}.
 \end{aligned}                                                      \tag{10}
$$
We verify the sizes and the change of pivots. Each deterministic row multiplier is $O(L)$. Removing excessive parts through $Q$ in any fiber costs $\ll\log Q\exp(-\alpha_* L/(4\log Q))$ by the first divisor crossing $X^{\alpha_*/4}$ as in [the small-part bound](path-cycles.md#controlling-the-parts-through-the-deletion-threshold). Such divisors are at most $QX^{\alpha_*/4}$. If more than $D$ primes occur, one of the three labels has at least $D/3$ distinct primes. Its smallest $\lfloor\alpha_* D/20\rfloor$ primes above $Q$ then have product at most $X^{\alpha_*/4}$ by averaging their logs. The reciprocal sum over products is bounded by $(\sum_{p\le2X}1/p)^h/h!$ with $h=\lfloor\alpha_* D/20\rfloor$. In all these counts a specified divisor costs $O(1/d)$ or is impossible, using the single residue in the full pivot fiber. Thus for $K$ sufficiently large the deterministic change has norm $\le L^{-105}$ by the two Schur bounds.

For the random row change after truncation, majorize the operator norm moment by the trace of the $m/2$ power of the matrix times its adjoint. In this alternating path expansion a row's centered mark product must share a prime with another row or the expectation vanishes. Reading forward, at least $m/2$ pairs of a row and one of its primes must repeat a prime seen earlier. Each row having no such repeat assigns one prime to its first later occurrence, giving distinct repeats. For $j'$ specified primes of the row the conditional cost is at most $(C/Q)^{j'}$. If any exceeds $Q^{j'}$, its one-residue bound alone suffices, since $Q^{D}=X^{o(1)}$. Otherwise the product is at most $Q^{D^2}=X^{o(1)}$ and CRT applies to each assignment to the three labels. The pivot prime itself is impossible in these labels. Dropping closure costs at most $X$ for the starting vertex sum. The trace expansion uses the full fiber probabilities and killing at missing vertices, so the $m$-th root is at most
$$
            X^{1/m} C L(1+2^D)(D+1)(C m D/Q)^{1/2}.
$$
Here each repeat has at most $mD$ possible earlier primes, and there are at most $(D+1)^m$ lists of repeat counts. This gives the first line of (10) on increasing $B$.

For the second line the adjoint moment has $2m$ rows and $m$ intermediate visits to site $j$ carrying the centered mark or its conjugate. Each marked prime must occur at least twice among these visits, so at least $m/2$ visits repeat a prior prime. From either of the other pivots a specified vertex prime at $j$ costs $O(X^{-\alpha_*})$ by one residue or is impossible. Thus the $m$-th root is bounded by
$$
               X^{1/m} C L^2 (C m X^{-\alpha_*})^{1/2},
$$
including the choices of visits and the bounded centered marks. This proves (10). These adjoint expansions are valid with the weighted vertex spaces because reversing a kernel conjugates the row multiplier and exchanges its two $J$ maps.

Call marks good if every norm in (10) is $\le L^{-30}$. By Markov the exceptional probability is $O(L^{-60m})$. By Hölder with $m=6r$ the $L^2$ norm in the marks of $\operatorname{Tr}(M_z^r)$ is at most $XC^n$, using $\|Z_i\|\le2$, (10) and the uniform bounds for $B_{ij}$. Hence bad marks contribute $o(|\lambda|^r)$ in (9).

For good marks the two interior centered diagonals in $M_z$ can be removed successively by (10), and the last one can be removed between two copies of $M$. In operator norm,
$$
       M_z=M Z_0+O(L^{-30}),\qquad M(Z_0-I)M=O(L^{-30}).
$$
In particular $e_0^*Z_0e_0=1+o(1)$, since $M=\xi e_0e_0^*+o_{\rm op}(1)$. The matrix $M_z$ is within $o(1)$ of $\xi e_0e_0^* Z_0$, a uniformly bounded rank-one map with nonzero eigenvalue $\xi+o(1)$. Thus $M_z$ has a simple eigenvalue $\lambda_z=\xi+o(1)$ and all others are $o(1)$, uniformly. Indeed for either rank-one comparison $P$ with $P^2=dP$ the inverse of $wI-P$ is $I/w+P/(w(w-d))$. On fixed small circles about zero and $\xi$ the inverse stays bounded. Neumann inversion along the line segment to the perturbed matrix preserves the counts inside both circles. Taking arbitrarily small circles proves the asserted bounds.

Take unit right and left eigenvectors $u_z,v$ of $M_z,M$ at $\lambda_z,\lambda$ respectively. Both have distance $o(1)$ from the line of $e_0$, by the two rank-one approximations and the eigenvector equations. In particular $|v^*u_z|=1+o(1)$. The stronger estimate
$$
                 (M_z-M)M_z=O(L^{-30})
$$
follows by the two bounds involving $Z_0$. Pairing with $v,u_z$ gives
$$
             |(\lambda_z-\lambda)\lambda_z\,v^*u_z|\ll L^{-30}.
$$
Hence $\lambda_z^r=(1+o(1))\lambda^r$ uniformly for good marks. There are at most $X$ other eigenvalues, contributing $X\,o(1)^r=o(|\lambda|^r)$ since $r\asymp L$. This proves (8) by (9).

For $A$ this gives positive total weight and $T^\#(A)^{1/n}\to1$. The ratio $T^\#(S)/T^\#(A)$ equals the probability expectation in (1) since the constants in (5) cancel. Under failure the numerator has real odd root tending to $-1$ by (8) and the oddness of $r$. This proves the theorem. $\square$

## What is still needed

The sign in (1) is forced on a whole family of large restrictions. Its exclusion for the arithmetic readings is open. The positive two-vertex laws alone cannot exclude it. For example, if one allows arbitrary indicator readings with the same one-site means, one can put the ones of each reading entirely outside the rows used by the opposite pair of clean vertices. There are enough unused rows since the pair has mass $O(L^{-2/3})$, and the prescribed number of ones is exactly $N\mu_l$. All the positive kernels and the unsigned cycle law stay unchanged while the product is identically $-1$. Thus a proof must use further information tying the band prime factors of the remaining integer to the two incident vertex primes or to the rest of the cycle.
