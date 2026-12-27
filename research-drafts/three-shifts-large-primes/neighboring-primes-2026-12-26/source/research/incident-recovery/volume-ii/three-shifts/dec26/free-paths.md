# Alternating changes of ordinary integer factors

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Free sums](free-factors.md) · [Joint centering](free-centering.md) · [Clean pairs on exact profiles](giant.md) · [Checks](check_free_paths.py)

An open path can remove one complete site from the test of three consecutive cubic norms. Only one site has a large-prime test at every row. A second has one at the two ends. Every interior step preserves a whole cofactor exactly, alternating between the two sites other than the one being tested. All the changing factors are ordinary integers. The path law uses only prime factors through a small fixed power.

The length can grow. Under failure, for $s=\lfloor(\log X)^{1/4}\rfloor$ a signed moment on $2s$ rows has $2s$-th root bounded below. This remains true with **every tested integer having its own disjoint set of primes above $\exp(O(s))$**. The two ends determine the entire path up to $X^{o(1)}$ possibilities. In particular there are more than $X^{1+c}$ contributing pairs of ends for some $c>0$. At any fixed length one can instead require a different, arbitrarily separated power range at each step.

The operation is to take positive square roots of the two averaging operators **before** forming powers of a signed operator. Each internal pair of square roots becomes a single change of integer factor. There is no requirement to return to the starting integer. A trace supported on short closed paths would behave quite differently.

## Rows and a change of factor

Fix a permutation $A,B,C$ of $0,1,2$, put $L=\log X$, and consider
$$
 X<t\le 2X,\qquad t\equiv3\pmod {108},\qquad n_i(t)=(t-i)/(3-i).
$$
Write $I$ for the inert primes outside six of $\mathbb Q(\sqrt[3]2)$, $\rho$ for avoidance of $I$, and $R_i(t)=\rho(n_i(t))$. Use the hypotheses of [the profile bound (2)](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root), choosing $\kappa$ as there and then a sufficiently small fixed $\zeta>0$. Let $Z=X^\zeta$. Require all three $n_i$ to avoid $I$ through $Z$. The profile $\mathbf m=(m_i)_i$ records their entire parts supported on primes through $Z$, with multiplicity. Require $\prod_i m_i\le X^\kappa$.

Choose a finite collection of ranges $J=(X^{a_J},X^{b_J}]$ below $Z$ as specified below. At both $i=A,B$ and for each $J$, require that
$$
   \mathcal G_{i,J}(t)=\{g\in J\cap\mathbb Z:g\mid n_i(t)\},
   \qquad N_{i,J}(t)=|\mathcal G_{i,J}(t)|
$$
satisfy $N_{i,J}(t)>0$. Denote the resulting population by $\mathcal P$, with the uniform probability. All these conditions are tests on the progression and the profile.

For a step at $i$ in range $J$, draw $g$ uniformly from $\mathcal G_{i,J}(t)$, keep $h=n_i(t)/g$, then draw an integer $g'\in J$ with
$$
     t'=i+(3-i)hg'\in\mathcal P
$$
with probability proportional to $1/N_{i,J}(t')$. This uses **every** such integer. In particular no primality test is imposed on $g,g'$. The step is the homothety
$$
                       t'=i+(g'/g)(t-i).                             \tag{1}
$$
It preserves every function of the part of $n_i$ above $\max_J X^{b_J}$.

## The moment

A path has $2r$ rows $t_0,\ldots,t_{2r-1}$. Start uniformly on $\mathcal P$, then use the steps above at
$$
                         B,A,B,A,\ldots,B
$$
in that order. If there is more than one range, draw the range independently and uniformly at each step, unless a sequence of ranges is specified.

The following version uses no complete test of $B$ even in its means. Put $D_i(t)=\Omega_I(n_i(t))$, counting with multiplicity, and
$$
 F_z(t)=z^{D_A(t)},\qquad
 H_z(t)=\tfrac12\big(z^{D_C(t)}-\mathbb E[z^{D_C}\mid\mathbf m]\big),
                      \qquad |z|\le1,                              \tag{2}
$$
where $0^0=1$. Expectations in the means are ordinary row means on $\mathcal P$. The reading at $C$ is centered after seeing the full small parts at **all three sites**. Define
$$
 M_r(z)=\mathbb E\left[
 F_z(t_0)\overline{F_z(t_{2r-1})}
 \prod_{j=0}^{r-1} H_z(t_{2j})\overline{H_z(t_{2j+1})}\right].       \tag{3}
$$
At $z=0$ this restricts just the two ends to be clean at $A$ and tests the centered clean indicator of $C$ at every row. On the unit circle it uses one completely multiplicative phase $z^{\Omega_I}$ throughout.

**All readings centered.** Alternatively let $U=\max_J X^{b_J}$ and let $J_A$ be the part of $n_A$ supported on $U<p\le Z$. One can take $J_A$ to be constant instead. Use
$$
 \begin{aligned}
 F_z(t)&=\tfrac12\big(z^{D_A(t)}-\mathbb E[z^{D_A}\mid J_A,R_B=1]\big),\\
 H_z(t)&=\tfrac12\big(z^{D_C(t)}-\mathbb E[z^{D_C}\mid\mathbf m,R_B=1]\big).
 \end{aligned}                                                       \tag{4}
$$
Use one for means on empty cells. Here the conditioning to define one-row means uses clean $B$. There is still no $B$ reading on the path. The coarser record $J_A$ is unchanged at every $A$ step. In either (2) or (4), one may replace $\mathbf m$ in the conditional mean by any coarsening of the profile which retains $J_A$ in (4).

**Theorem 1.** Suppose the number of clean triples is $o(X/L)$ along a sequence of heights. Write $s=\lfloor L^{1/4}\rfloor$. Fix $0<\sigma<\zeta/10$, and choose a sufficiently small fixed $\lambda>0$. Take the single range
$$
                 b=\sigma/(2s),\qquad a=\lambda b.                  \tag{5}
$$
For all sufficiently large heights on that sequence, $\#\mathcal P\asymp X/L$ and for some fixed $\delta>0$
$$
                     M_r(0)\ \ge\ \delta^{2r}\qquad(1\le r\le s).   \tag{6}
$$
The same simultaneous conclusion holds, with a possibly smaller fixed $\delta$, at **one common** $z$ from any prescribed set of $2\lceil 2/\zeta\rceil+1$ distinct points of the closed unit disk. In particular they can be on any fixed arc of positive length, however small. The point can be fixed on a subsequence.

In (6) one may delete all paths except those satisfying the following restrictions, taking real parts and reducing the constant. For some $Q=\exp(O(s))$,

1. All $2r+2$ readings $n_A(t_0), n_A(t_{2r-1})$ and $n_C(t_j)$ for $0\le j<2r$ have pairwise disjoint sets of primes above $Q$. More generally, over the three sites at all rows, the only repetitions of such primes are at the same pivot across the step that keeps their common cofactor.
2. The $4r-2$ changing factors $g,g'$ have pairwise disjoint prime supports above $Q$. Every step ratio in lowest terms has numerator and denominator exceeding $X^{a/2}$. There is no repeated row, and no segment carries a site $i\in\{0,1,2\}$ to a site $k$ as an affine map except for one step fixing its pivot.
3. For each pair $(t_0,t_{2r-1})$ at most $X^{o(1)}$ retained paths are possible, counting the actual choices of the changing factors.

At $r=s$, for either choice of $z$ yielding (6), there are $X^{1+\lambda\sigma-o(1)}$ or more distinct pairs of ends admitting a retained path on which the real part of the integrand exceeds $\delta^{2s}/4$, with $\delta$ decreased if necessary. More generally the theorem holds with any integer $s=s(X)$ satisfying $\log L=o(s)$ and $s^3=o(L)$.

Thus $|M_s(0)|^{1/(2s)}=o(1)$ would suffice for the strict lower bound. So would such a bound at all the prescribed phases. In these criteria one can use just the retained paths specified in the proof.

**Theorem 2.** Fix $r\ge1$, an upper exponent $b_*>0$, and any separation rule $0<\Phi(u)\le u$. There is a finite collection of fixed ranges with largest upper exponent below $b_*$ and $b_{\rm next}<\Phi(a_{\rm previous})$ in decreasing order. Under the same failure, one **fixed** sequence of $2r-1$ distinct ranges gives a positive lower bound on the real part of (3) on a subsequence, with all the restrictions 1–3. This holds at zero and also, possibly with another sequence of ranges, at one of the prescribed points. Here $X^{a/2}$ at a step uses that range's lower exponent, and $s=\lfloor L^{1/4}\rfloor$ still sets the growing deletion cutoff $Q$ while $r$ is fixed. The order in time is selected by the argument.

## The one-row input

The profile law $\nu$ of [the small parts](../sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites) gives independent assignments over allowed primes through $Z$, each site having divisibility probability $1/p$. Its mean $\log(\prod m_i)$ is $O(\zeta L)$, so our product restriction loses at most $1/4$ of its mass by choosing $\zeta$ sufficiently small. For a range $J$, absence of a divisor implies absence even of a prime in the range. The latter costs
$$
           \prod_{X^{a_J}<p\le X^{b_J},\,p>3,\,p\notin I}(1-1/p)
                      \ll (a_J/b_J)^{2/3}
$$
by fixed-field Mertens. This applies in (5) since $X^a\to\infty$. For a collection of $k$ ranges make every ratio $a_J/b_J$ sufficiently small in terms of $k$ that together the two sites lose at most $1/4$ more. The resulting profile event has $\nu$-mass at least $1/2$.

By the [multiplicative upper bound (4)](free-factors.md#the-upper-bound-for-absolute-errors), $\#\mathcal P\ll_\zeta X/L$. For $i=A,C$, the numbers of rows with $R_i R_B=1$ on profiles in this event each dominate the **same** measure $c_0(X/L)\nu$ up to a total positive deficit $o(X/L)$, by [the clean pair estimate (2)](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root), dropping its extra prime condition. This proves the matching population lower bound. In particular, for any partition into cells $E$ given by a coarsening of the profile,
$$
 u_E=\Pr(E,R_A R_B=1),\qquad v_E=\Pr(E,R_C R_B=1)
 \quad\Longrightarrow\quad
             \sum_E\sqrt{u_Ev_E}\ge \sum_E\min(u_E,v_E)\gg1.          \tag{7}
$$
All lower constants here are independent of $k$ and the positions of the chosen bands.

Consider $p(z)=\mathbb E[R_B F_z H_z]$. This is a polynomial of degree at most $2\lceil 2/\zeta\rceil$, since only inert primes above $Z$ occur. In (2), with the relevant centering cells $E$,
$$
  2p(0)=\mathbb E[R_A R_B R_C]-\sum_E u_E\Pr(R_C=1\mid E)
      \le o(1)-\sum_E\frac{u_Ev_E}{\Pr(E)}\le -c_1
$$
for some $c_1>0$ under failure, using Cauchy and (7). Here and below omit zero denominators. In (4) the subtraction in $F_z$ contributes zero to $p(z)$ by the centering of $H_z$. Hence
$$
  4p(0)=\mathbb E[R_A R_B R_C]
                      -\sum_E\frac{u_Ev_E}{\Pr(E,R_B=1)} .
$$
Again the subtracted term is bounded below by a positive constant. In both cases $|p(0)|\ge\delta$ for a fixed $\delta>0$. Interpolation at the prescribed points gives $\max_z|p(z)|\ge\delta$ after decreasing $\delta$ only in terms of those points. The constants can still be taken independent of $k$ and of the positions of all the bands.

## Positive averages and open paths

Denote one transition by $K_{i,J}$ acting on functions of the current row. Sample $t$ uniformly on $\mathcal P$ and $g$ uniformly among the allowed divisors there. Given $h=n_i(t)/g$, the law of $t$ is exactly the law used for $t'$ in (1). Thus for any functions $u,v$ with the usual complex inner product on the uniform rows,
$$
 \langle u,K_{i,J}v\rangle
             =\mathbb E_h\big[\overline{\mathbb E[u\mid h]}\,\mathbb E[v\mid h]\big].
$$
This is a self-adjoint positive contraction preserving the uniform measure. Write $K_i$ for its average over $J$. We have $K_A F_z=F_z$ and $K_B R_B=R_B$, since all moving integers are below $Z$ and $J_A$ uses only primes larger than all of them. The positive square roots fix the same vectors.

Let $M$ be multiplication by $H_z$ and $T=K_A^{1/2} M K_B^{1/2}$. Then
$$
 p(z)=\langle\overline{F_z},T R_B\rangle,\qquad
 M_r(z)=\langle\overline{F_z},(TT^*)^r\overline{F_z}\rangle .
$$
In the second identity the outside square roots disappear and the interior ones combine into single steps. In particular the path moment before deletions is real and nonnegative. Since the two vectors have norm at most one, Cauchy and the convexity of $x^r$ on the nonnegative spectrum give
$$
           M_r(z)\ge\langle\overline{F_z},TT^*\overline{F_z}\rangle^r
                              \ge |p(z)|^{2r}.                       \tag{8}
$$
For the first inequality add any missing mass of the vector's spectral measure at zero. All complete readings of $B$ have disappeared from (3).

For Theorem 2 put $n=2r-1$, and take $k$ sufficiently large that $\binom n2/k<\delta^{2r}/4$, using the constants above. Choose the bands as in the one-row input, with $\sum_J b_J<\zeta/10$ and the stipulated separations. Repetition of a band has probability at most $\binom n2/k$. The integrand has modulus at most one. We can therefore discard repetitions with this cost, and after the further negligible deletions below we can choose a deterministic ordering by averaging. The number of orders and of tested points is fixed, giving the subsequence.

## Which changes can repeat a prime

Here are explicit deletions for both theorems. The estimates are uniform for any fixed sequence of steps as above with at most $2s$ moves. In Theorem 2 we take $X$ large depending on the fixed ranges. In both settings the smallest exponent $a_*$ used satisfies $a_*L\gg L/s$, so $s^2=o(a_*L)$. Take a large fixed $D$ in terms of $\delta$ and put
$$
          T_0=e^{Ds},\qquad Q=e^{3Ds},\qquad W=e^{12D^2s^2}.
$$

Given the step $i,J$ let $w(h)$ be the sum of $1/N_{i,J}(t')$ over its available $g'$ at $h$. The actual probability of this cofactor is $w(h)/\#\mathcal P$, by stationarity. Discard steps with
$$
                         w(h)<X/(hT_0).
$$
Their probability per step is $O(L^2/T_0)$ by summing $1/h$ through $2X$. At any remaining history after $h$ is drawn, a specified residue of $g'$ modulo any prime $q$ has probability at most
$$
             O\big(T_0(q^{-1}+X^{-a_*})\big).                       \tag{9}
$$
Indeed $g'\le 2X/h$, $h/X\le 2X^{-a_*}$ and each unnormalized weight is at most one. This argument costs nothing for the possibly complicated small sieves on the new row.

At each such step, for every prime $q>Q$ dividing any of the three integers at any row already visited, discard a hit on $g'$ or on a new nonpivot site $t'-j$, $j\ne i$. Each is a single class in (9) or impossible, because if $q\mid h$ then $t'-j\equiv i-j\not\equiv0\bmod q$. There are $O(sL)$ primes to check at each step. The union bound on the cost over the path is
$$
                     O\big(s^2 L T_0(Q^{-1}+X^{-a_*})\big).
$$
The only way an old prime above $Q$ can survive at the pivot is through $h$. It then already divided the preceding row at that pivot. Since pivots alternate, the prime cannot stay a second step. A prime above $Q$ dividing the departing $g$ can be present also in $h$ but cannot recur in $g'$. In particular no two changing factors share such a prime. The tested sites in (3) never include a pivot across its step, giving restriction 1.

Also discard any row with any $t-i$ having part through $Q$ greater than $W$. For $\alpha=1/\log Q$, the ordinary mean of the $\alpha$-th power of that part through $2X$ is bounded, by expanding in divisors with coefficients $p^{j\alpha}-p^{(j-1)\alpha}$ at $p^j$, $p\le Q$. The upper product is
$$
        \prod_{p\le Q}\left(1+\frac{p^\alpha-1}{p-p^\alpha}\right)\ll 1
$$
by $\sum_{p\le Q}\log p/p\ll\log Q$. Stationarity and $\#\mathcal P\gg X/L$ give cost $O(s L W^{-\alpha})$. All deleted mass together is $o(\delta^{2s})$ for $D$ large enough. The same holds for the absolute contribution. The proof uses unconditional stationarity when taking the union bound, without asserting that stationarity survives a deletion.

## The affine maps and the number of ends

On the remaining paths each reduced ratio has numerator and denominator greater than $X^{a_J}/W>X^{a_J/2}$. Write $n=2r-1$ and $b_{\rm tot}=\sum_{j=1}^n b_{J_j}<\zeta/10$ after the band restriction. In (5) this holds automatically. On any segment the composite affine map has slope $P/Q_0$ where $P,Q_0$ are the products of arriving and departing factors on that segment, each at most $X^{b_{\rm tot}}$. Its translation has absolute value $O(s)$, since each partial product of ratios is bounded by $4$ for large $X$ by telescoping $(t_j-i_j)/(t_{j-1}-i_j)$ against $t_j/t_{j-1}$, with $i_j$ the pivot at step $j$.

If a segment from $t_j$ to $t_l$ carries $i$ to $k$, then
$$
                    Q_0(t_l-k)=P(t_j-i).
$$
The part of $t_j-i$ above $Q$ exceeds $(X-2)/W>Q_0$. Thus some prime above $Q$ must also divide $t_l-k$. By restriction 1 this is only possible for one step fixing its pivot. This proves restriction 2, including exclusion of a repeated row.

Given the two ends, the slope of the whole path is unique. Two possibilities differ by $O(s/X)$ by the translation bound, whereas two distinct rationals with the indicated denominators differ by at least $X^{-2b_{\rm tot}}$. Above $Q$ there is no cancellation in that slope. Its numerator and denominator therefore give every prime power above $Q$ in the changing factors, leaving at most
$$
                 (2n)^{O(L/\log Q)}=X^{o(1)}
$$
ways to allocate them. The parts through $Q$ cost at most $W^{2n}=X^{o(1)}$ possibilities. Once all labels are fixed, (1) determines every row from the first. This proves restriction 3.

Finally each individual retained path, including its starting row, has probability at most
$$
     (\#\mathcal P)^{-1}\prod_{j=1}^n (2 T_0 X^{-a_{J_j}})
                         \le X^{-1-\sum_j a_{J_j}+o(1)}
$$
by the bound for $w(h)$ and the departing divisor probability at most one. The real part of the integrand exceeds $\delta^{2s}/4$ on retained mass $\gg\delta^{2s}=X^{-o(1)}$ at $r=s$ by (8). Multiplying the individual bound by the multiplicity of an end pair proves the final assertion since $(2s-1)a=\lambda\sigma-o(1)$. This completes the proofs. $\square$

## Remaining question

The two ends in (3) retain one test each. The interior needs only the centered $C$ readings. Every large prime in these readings is new. Even after excluding repeated primes, repeated rows and accidental affine incidences, a signed moment can register dependence between the different prime lists. Bounding (3) on the indicated scale remains open. The [one-row variance](rough-rows.md#the-variance) uses two moving neighboring tests after one change. Here arbitrarily many changes at alternating sites leave just one such test throughout the interior.
