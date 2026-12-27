# An arbitrary frequency interval on the unsieved progression

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Alternating paths](free-paths.md) · [One quadratic sign](path-characters.md) · [Checks](check_path_frequencies.py)

One can remove **all prime restrictions from the path law**, including the initial sieve. Even a path entering a row with an inert factor of its moving divisor is allowed. The price is a short phase on that divisor. The interior still reads just one large integer per row. One fixed completely multiplicative function suffices, chosen from any prescribed open interval of frequencies. This gives a necessary discrepancy at fixed frequencies as small as desired, on the original height scale.

Two ingredients matter. A Fourier transform on a one-sided set can distinguish the isolated mass at zero using an arbitrarily short frequency interval. The approximation needed here is uniform in the height even **after multiplication by** $\log X$. And a change of a pivot can carry a phase by unitary conjugation of its positive averaging operator.

## The one-row estimate

Use $X<t\le2X$, $t\equiv3\pmod {108}$, $n_i=(t-i)/(3-i)$ and $L=\log X$. All one-row expectations are uniform on **this entire progression**. Write $I$ for the inert primes outside six of $\mathbb Q(\sqrt[3]2)$. For real $u$ put
$$
 D(n)=\prod_{p\in I}p^{v_p(n)},\qquad f_u(n)=D(n)^{iu},\qquad
 R_i=\mathbf1_{D(n_i)=1},\qquad f_i=f_u(n_i).
$$
Thus $f_u$ has modulus one everywhere. In exponents $i$ is the imaginary unit. In subscripts it is a site index.

For a permutation $A,B,C$ of $0,1,2$ use the correction
$$
 a_p(u)=\frac{p^{iu}-1}{p-p^{iu}},\qquad
 c(u)=\prod_{p\in I}\frac{1+3a_p(u)}{(1+2a_p(u))(1+a_p(u))}
       =\sum_{m\ge1} c_m m^{iu}.                                    \tag{1}
$$
Indeed the local expectation of the product of $j$ readings at $p$ is $1+j a_p(u)$ under uniform residues, since the $j$ roots are distinct. Thus (1) accounts for their local dependence when a third site is compared with an independent copy. The series is absolutely convergent. In the norm of absolute coefficient sum, $\|a_p\|=2/p$. All primes in $I$ are at least seven. The local factor minus one is $-2a_p^2/((1+2a_p)(1+a_p))$, of norm $O(p^{-2})$ by geometric series. In particular
$$
 c_1=\prod_{p\in I}\frac{1-3/p}{(1-2/p)(1-1/p)}>0,\qquad
 K=1+\sum_m|c_m|<\infty.
$$

For any $0\le b(t)\le1$, independent of $u$, set
$$
 H_u(t)=\frac{f_C(t)-c(u)\mathbb E f_C}{K},\qquad
 p_b(u)=\mathbb E[b f_A f_B H_u].                    \tag{2}
$$

**Theorem 1.** Given any $h>0$ and $\varepsilon>0$ there is a bounded continuous complex function $w$ supported in $[-h,h]$, independent of $X$ and of the weight, with $\int w=1$, such that **uniformly for every real center** $v$
$$
 \left|K\int w(u-v)p_b(u)\,du
       -\mathbb E[bR_A R_B R_C]+c_1\mathbb E[bR_A R_B]\mathbb E R_C\right|
                      \le \varepsilon/L.                              \tag{3}
$$
In particular take $b=1$. If the strict triple count is $o(X/L)$ along a sequence, then uniformly for every interval $J$ of any prescribed fixed length $2h>0$,
$$
                    \frac1{|J|}\int_J |p_1(u)|\,du\gg_h L^{-1}.     \tag{4}
$$
No sieve or divisor restriction is used in this assertion. If the integral in (4) is $o(1/L)$ on even one such interval, possibly moving with the height, the strict lower bound follows.

### A uniform bound near the isolated mass

For any subset $E$ of the three sites and $T\ge0$,
$$
 \Pr\left(\sum_{j\in E}\log D(n_j)\le T\right)
            \ll ((1+T)/L)^{|E|/3}.                                   \tag{5}
$$
Use $D(n)^{-1/(1+T)}$ at the specified sites in [the multiplicative upper bound (4)](free-factors.md#the-upper-bound-for-absolute-errors). On the event the product is at least $e^{-1}$. At inert primes up to $2X$ the loss in the prime harmonic sum per site is at least
$$
              \tfrac13\log(L/(1+T))-O(1).
$$
Indeed retain only $\log p>1+T$ and use fixed-field Mertens. The sum of $p^{-1-1/(1+T)}$ there is bounded absolutely, by splitting $\log p$ in successive double intervals. This proves (5).

Write $Kp_b(u)=\sum_{d\ge1} b_d d^{iu}$. The first term of (2) uses the product of three inert parts in one row. The second uses the product of two such parts in one row and the third in an independent row, multiplied by the index $m$ from (1). Thus
$$
 b_1=\mathbb E[bR_A R_B R_C]-c_1\mathbb E[bR_A R_B]\mathbb E R_C,
 \qquad
              \sum_{\log d\le T}|b_d|\ll (1+T)/L.                   \tag{6}
$$
For the bound apply (5) to the one row, or separately to the two independent rows and sum $|c_m|$. Every positive frequency $\log d$ here exceeds one. All these statements also hold for the weight of either sign with $|b|\le1$.

### A short interval separates zero from the positive half-line

For every $h>0$ and $\eta>0$ there is $w$ as above with
$$
 G(x)=\int w(u)e^{iux}\,du,\qquad G(0)=1,\qquad
                 |G(x)|\le\eta(1+x)^{-3}\quad(x\ge1).              \tag{7}
$$
Here is an explicit construction. Take $0<a<\min(1,h/2)$, $N\ge4$ an integer, $R=16N/a$, and let $T_N$ be the Chebyshev polynomial of the first kind. Use
$$
 G(x)=\left(\frac{\sin(ax/N)}{ax/N}\right)^{2N}
       \frac{T_N(1+2(1-x)/(R-1))}{T_N(1+2/(R-1))}.                 \tag{8}
$$
The first factor is the transform of the $2N$-fold convolution of the uniform probability density on $[-a/N,a/N]$. This convolution vanishes off $[-2a,2a]$. The convolution density has $2N-2$ continuous derivatives, by the elementary formula for repeated interval convolution or by successive differentiation in the endpoints of the integral. Multiplication of the transform by $x$ corresponds to $i$ times the derivative of that density. This proves the asserted support and regularity of $w$.

The denominator in (8) is at least $\tfrac12\exp(cN/\sqrt R)$ for some absolute $c>0$ by the hyperbolic cosine formula. On $1\le x\le R$ the numerator polynomial is bounded by one. For $x\ge R$ its absolute value is at most $(4x/(R-1))^N$, by $|T_N(y)|\le(2|y|)^N$ for $|y|\ge1$. Including the sine factor bounds the numerator product by
$$
                \left(\frac{4N^2}{a^2(R-1)x}\right)^N
                           \le (R/(32x))^N.
$$
Multiplying by $(1+x)^3$ in both estimates gives (7) for large enough $N$ depending only on $a,\eta$. The bound is on the positive half-line. A uniform bound on the other half-line is unnecessary.

Now (6), summed on dyadic intervals in $\log d\ge1$, bounds the nonconstant terms in the integral by $O(\eta/L)$ independently of $v$, since the translation adds only $d^{iv}$. This proves (3). The [clean pair asymptotic (2)](pair-asymptotic.md#the-asymptotic-for-two-clean-sites-with-a-third-sieve) and [one-site count](../../Arithmetic-Records.tex#L649-L688) give $\mathbb E[R_A R_B]\asymp L^{-2/3}$ and $\mathbb E R_C\asymp L^{-1/3}$. Choosing $\varepsilon$ sufficiently small in (3), then using the boundedness of $w$, gives (4). $\square$

## The path with no sieve

Set $s=\lfloor L^{1/4}\rfloor$, fix $0<\sigma<1/2$, and choose a sufficiently small **fixed** $0<\lambda<1$. Use
$$
        \beta=\sigma/(2s),\qquad \alpha=\lambda\beta,\qquad
        J_*=(X^\alpha,X^\beta].
$$
At site $i=A,B$ put $N_i(t)=\#\{g\in J_*\cap\mathbb Z:g\mid n_i(t)\}$ and $E_i=\mathbf1_{N_i>0}$. A step at $i$ does the following.

* If $N_i(t)=0$, stop and set the entire integrand to zero. Otherwise draw $g$ uniformly among these divisors and keep $m=n_i(t)/g$.
* Draw $g'$ among **all integers** in $J_*$ giving $t'=i+(3-i)mg'$ in the original height interval and progression, with probability proportional to $1/N_i(t')$.

There are no further conditions on the new row. The probability law is independent of $u$ and even of the choice of forbidden primes. For a real $u$ put
$$
 W_i(g,g')=
 \begin{cases}
      f_u(g')/f_u(g), & i=A,\\
      f_u(g)/f_u(g'), & i=B .
 \end{cases}                                                        \tag{9}
$$
Start uniformly on the progression and take $2r-1$ steps at $B,A,\ldots,B$. Write $i_j,g_j,g'_j$ for the pivot and labels of step $j$ from $t_{j-1}$ to $t_j$. Define
$$
 U_r(u)=\mathbb E\left[
     E_A(t_0)E_A(t_{2r-1}) f_A(t_0)\overline{f_A(t_{2r-1})}
     \prod_{j=0}^{r-1} H_u(t_{2j})\overline{H_u(t_{2j+1})}
     \prod_{j=1}^{2r-1} W_{i_j}(g_j,g'_j)\right].                     \tag{10}
$$

**Theorem 2.** If the strict triple count is $o(X/L)$ along a sequence, then for each $h>0$ there is $d_h>0$ such that on this sequence, for every real interval $J$ of length $2h$ and $1\le r\le s$,
$$
           \frac1{|J|}\int_J U_r(u)\,du\ge(d_h/L)^{2r}.             \tag{11}
$$
In each interval a **single** $u$ gives the same bound pointwise simultaneously at all $r$, with a possibly smaller constant. One may delete the paths described below in both assertions and take real parts.

On retained paths, the $2r+2$ large arguments in (10) have pairwise disjoint prime supports above $Q=\exp(O(s\log L))$. The $4r-2$ short labels also have pairwise disjoint prime supports above $Q$. In fact no short label shares a prime above $Q$ with any of the $2r+2$ large arguments. Each pair of ends determines at most $X^{o(1)}$ paths. For the simultaneous $u$ there are $X^{1+\lambda\sigma-o(1)}$ or more distinct pairs of ends at $r=s$ for which a retained path has real integrand greater than $(d_h/L)^{2s}/4$.

**Fixed frequencies.** On the same sequence there is a dense countable intersection of open subsets of $\mathbb R$ at **every** frequency of which
$$
                \limsup L^{1+\epsilon}
                   |\operatorname{Re} U_s(u)|^{1/(2s)}=\infty
                     \qquad(\epsilon>0).                            \tag{12}
$$
This also holds for the deleted version. Thus a fixed-frequency estimate $O_u(L^{-1-\epsilon})$ for the root at every $u$ in even a single nonempty open interval would suffice. The assertion about a dense intersection gives no positive-measure conclusion.

### The two conjugate changes of factor

With $b=E_A E_B$, still $\mathbb E[bR_A R_B]\gg L^{-2/3}$. Indeed absence of a divisor in $J_*$ implies absence even of a prime there. On the clean pair use [the multiplicative bound (4)](free-factors.md#the-upper-bound-for-absolute-errors) to exclude all allowed primes in the band at the deficient site. By Mertens each loss is $\ll\lambda^{2/3} L^{-2/3}$ with an absolute limiting constant. Choose $\lambda$ sufficiently small. The proof of (4) therefore gives the identical assertion for $p_b$ under failure.

Let $P_i$ be the step operator before insertion of (9), with zero rows for $N_i=0$. It is a positive self-adjoint contraction by the [conditional averaging proof](free-paths.md#positive-averages-and-open-paths) on the eligible rows, extended by zero. It fixes $E_i$. In the uniform row inner product let $M_F$ denote multiplication by $F$. Form
$$
      K_A=M_{\overline{f_A}}P_A M_{f_A},\qquad
      K_B=M_{f_B} P_B M_{\overline{f_B}} .
$$
Both remain positive self-adjoint contractions. Their kernels have exactly the respective factors (9) by complete multiplicativity. They fix $a=E_A\overline{f_A}$ and $b'=E_B f_B$, respectively. Consequently for $T=K_A^{1/2} M_{H_u} K_B^{1/2}$,
$$
             p_b(u)=\langle a,T b'\rangle,\qquad
             U_r(u)=\langle a,(TT^*)^r a\rangle
                          \ge |p_b(u)|^{2r}.                         \tag{13}
$$
The inner product is conjugate linear in the first argument. Expanding combines the adjacent square roots into the individual steps in (10), and the outside square roots fix $a$. The inequality is [spectral Jensen (8)](free-paths.md#positive-averages-and-open-paths), since both vectors have norm at most one. Apply ordinary Jensen to (4) with this $b$ for (11), or choose a point in $J$ where $|p_b|$ is at least its average for the simultaneous assertion.

### The deletions and the fixed frequencies

Use [the path deletions](free-paths.md#which-changes-can-repeat-a-prime) with
$$
    T_0=\exp(D_0 s\log L),\qquad Q=T_0^3,\qquad
    W=\exp(12D_0^2s^2(\log L)^2)
$$
for a sufficiently large absolute $D_0$. Here the marginal at each step is **dominated** by the uniform measure because the unsigned kernel is symmetric and substochastic. Thus for the fiber mass $w(m)$, the probability of reaching $m$ is at most $w(m)/\#\{t\}$. Delete when $w(m)<X/(mT_0)$, costing $O(L/T_0)$ per step. Otherwise a specified residue of $g'$ modulo $q$ still has probability $O(T_0(q^{-1}+X^{-\alpha}))$. Delete hits by $g'$ or a new nonpivot on any prime $q>Q$ of an earlier row, and delete any row having a $t-i$ with part through $Q$ greater than $W$. The total cost including the fiber loss is bounded by
$$
 O\left(sL/T_0+s^2 L T_0(Q^{-1}+X^{-\alpha})+
                    sW^{-1/\log Q}\right)\ll L^{-10s}.
$$
The last term uses the bounded moment of the small part proved in the cited deletions. Since $s^3(\log L)^2=o(L)$, all [the affine recovery and end-count arguments](free-paths.md#the-affine-maps-and-the-number-of-ends) apply. In particular the total exponent of the step denominators is below $\sigma<1/2$, sufficient for uniqueness of the slope, and $W^{4s}=X^{o(1)}$. A prime in a short label above $Q$ can occur only at its pivot on the incident rows. No reading in (10) uses that pivot there. These observations give the stated disjointness. An individual retained path has probability at most $X^{-1-(2s-1)\alpha+o(1)}$ and $(d_h/L)^{2s}=X^{-o(1)}$, giving the count of ends as well. All losses are uniform in $u$.

Finally enumerate the heights of failure tending to infinity. For each positive integer $k$ and each tail of this sequence take the union, over heights in the tail, of the open sets
$$
        \{u:\operatorname{Re} U_s(u)> L^{-2s(1+1/k)}\}.
$$
Continuity follows from (1) and the finite path sums, also after deletions. Each union is dense by (11) applied to an interval inside any given open set. Intersect these countably many open dense sets, for both versions, and use Baire's theorem. At each point of the intersection choose $k>1/\epsilon$ to obtain (12). $\square$

## An exactly centered reading at the interior site

One may use the conditional mean at site $C$ alone in place of (1). Fix $Z=X^\zeta$ for a sufficiently small fixed $\zeta>0$, write $D_{\le Z}(n)$ for the part of $D(n)$ through $Z$, and take
$$
              H_u=\tfrac12\big(f_C-\mathbb E[f_C\mid D_{\le Z}(n_C)]\big).
                                                                    \tag{14}
$$
This uses all rows in each conditional expectation. The changing factors can still have any prime divisors. All of Theorem 2 holds with this reading, as does (4) on the original progression. In particular the center can be taken **exactly** and still require only the one site throughout the interior.

For (3) use $K=2$ and replace $c_1\mathbb E[b R_A R_B]\mathbb E R_C$ by
$$
                  \mathbb E\big[bR_A R_B\mathbb E[R_C\mid D_{\le Z}(n_C)]\big].
                                                                    \tag{15}
$$
Indeed in the second term of (2) redraw just the third integer independently conditional on its small inert part. If the logarithm of the product of the three resulting inert parts is $\le T$, then already in the original row
$$
                   \sum_{j=A,B,C}\log D_{\le Z}(n_j)\le T.
$$
The argument of (5) through $Z$ bounds this probability by $O_\zeta((1+T)/L)$. This proves (6) with (15), including the same growth bound. The interval construction applies unchanged.

For both $b=1$ and $b=E_A E_B$, (15) is $\gg_\zeta 1/L$. The inner mean is zero unless $D_{\le Z}(n_C)=1$, where it is $\mathbb E R_C/\Pr(D_{\le Z}(n_C)=1)\gg_\zeta1$ by the single clean count and the multiplicative upper bound. For the outside mass use [the pair estimate on exact profiles (2)](giant.md#two-completely-clean-sites-with-a-prescribed-site-carrying-a-prime-above-the-square-root) as in [the path input](free-paths.md#the-one-row-input). Under its profile law, absence of a divisor at either $A$ or $B$ costs $O(\lambda^{2/3})$ since $J_*$ lies below $Z$ for large $X$. Thus $\gg_\zeta X/L$ rows are clean at $A,B$, eligible at both, and clean through $Z$ at $C$. This suffices for (15). Only $H_u$ has changed in (13), still with modulus at most one, proving the assertions.

The gain still required is a bound for the signed product in (10). Conjugation makes the changing phases explicit on the short divisors and removes all arithmetic restrictions from the averaging kernels. The estimate (3) isolates the atom before the powers are taken. It does not imply cancellation in those powers.
