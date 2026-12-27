# Which mixed moments can lose the top coefficient?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The common count and first inert hit](band-survival.md) · [Two large-prime parts after the three sieves](sifted-tails.md) · [One prime left free](Split-Prefix.tex#L216) · [Finite checks](check_band_mixed.py)

Use all notation from [the band test](band-survival.md#the-two-intervals), in particular $k\ge2$, sufficiently small fixed $\delta>0$, $Y=X^\delta$, $D=X/108$, $V=V_3$ and $v=V_1$. For $0\le r_i\le k$ put
$$
 F_i=\binom{R_i}{r_i},\quad
 B_{\mathbf r}(y)=
   \frac{\sum_t A_y(t)F_0F_1F_2}{D V(y)}
   -\prod_{i=0}^2\frac{\sum_t A_{i,y}(t) F_i}{D v(y)}.
$$
This is the mixed Taylor coefficient at $(1,1,1)$ of the joint count polynomial minus the product of the measured one-site polynomials. Write $r_{(1)}\le r_{(2)}\le r_{(3)}$ for the three indices in increasing order.

## Absolute variation with one heavily marked site

**Theorem 1.** If either
$$
       r_0+r_1+r_2<k\qquad\text{or}\qquad
       r_{(1)}+r_{(2)}<k/2,                                       \tag{1}
$$
then, with a constant $c_k>0$ independent of $\delta$,
$$
       \sum_{p\le Y,\ p\in I}
              |B_{\mathbf r}(p-)-B_{\mathbf r}(p)|
                   \ll_k \exp(-c_k/\delta)+o_X(1).                 \tag{2}
$$
The second range permits **all** $k$ marks at the remaining site. For example when $k=5$ the moment $(5,1,1)$ is covered, though on seven prescribed marks the product of the divisors can exceed $X^{1.3}$.

The first range follows from [the lower-moment proof](band-survival.md#absolute-bounds-for-all-lower-moments) with the assignments to the three sites restricted to these multiplicities. The issue for the second range is summing the errors over the possible new sieve prime $p$ when the input sequence changes with $p$.

## Two counts at one sieve step

Take $i$ with the largest index and use $j,l$ for the others. We need only the case $r_i>0$ and $r_j+r_l<k/2$. Define
$$
    m_s(X)=\sum_{q_1<\cdots<q_s,\ q_h\in\mathcal P}
                   \frac1{q_1\cdots q_s},\qquad m_0(X)=1,\qquad
    m'=m_{r_j}(X)m_{r_l}(X).
$$
Using these finite sums avoids accumulating an error of unspecified rate from prime asymptotics. At $p\in I$ through $Y$ set
$$
 \begin{array}{rl}
 x_p^- &=D^{-1}\sum_t F_i A_{i,p-}(t),\qquad
 x_p^+=D^{-1}\sum_t F_i A_{i,p}(t),\qquad b_p=x_p^--x_p^+,\\
 T_p^- &=D^{-1}\sum_t F_0F_1F_2 A_{p-}(t),\\
 H_p &=D^{-1}\sum_t F_0F_1F_2 A_{p-}(t)\mathbf1_{p\mid n_0n_1n_2},\\
 W_p &=V(p-)/v(p-),\qquad \epsilon_p=\exp(-c_k L/\log p).
 \end{array}
$$
One-root upper sieves give $x_p^-\ll_k v(p-)$ and $b_p\ll_k v(p-)/p$, the latter after imposing $p\mid n_i$.

We prove
$$
 \begin{aligned}
 T_p^-&=W_p m'x_p^-+O_k(V(p-)\epsilon_p)+e_p,\\
 H_p&=W_p m'\left(b_p+\frac{2x_p^+}{p-1}\right)
                    +O_k(V(p-)\epsilon_p/p)+f_p,\\
 \sum_{p\le Y,\ p\in I}\left(|e_p|/p+|f_p|\right)&\ll_{A,k,\delta} L^{-A}
                                                \quad(A>0).
 \end{aligned}                                                     \tag{3}
$$
In the second line the factor $x_p^+$ is essential. A hit on a neighbor forces the marked site to be a unit at $p$.

### The marked weight and its changing cutoff

For the proof of (3) we may use the nonnegative weight
$$
       F_i^\dagger=\frac{1}{r_i}
           \sum_{q\mid n_i,\ q\in\mathcal P}
                   \binom{R(n_i/q)}{r_i-1},
$$
where $R(n)$ in this formula counts the distinct band primes at the **one** integer $n$. This agrees with $F_i$ unless some $q^2\mid n_i$ in the band. The weights are bounded in terms of $k$, and these exceptional parameters have proportion $O(X^{-a}+X^{-1/2})$. Their cost in the third line of (3) is negligible. For $e_p$ sum with weight $1/p$, and for $H_p$ and $b_p$ each row has at most one first hit.

Use the following distribution estimate for $F_i^\dagger$, multiplied either by one, by $A_{i,p-}$, or by
$$
                         J_h=A_{i,h-}\mathbf1_{h\mid n_i}
                         \quad(h\in I,\ h\le Y).
$$
In the last case write $n_i=h n$ and measure distribution on $n$ at height $X/h$. In the first two use $h=1$ and $n=n_i$. There is one free band prime $q$ in $n=q d$. The remaining bounded weight depends on $d$ alone, since $q$ is a transposition outside the inert sieve and $h$ is not a band prime. The progression on $n$ is a fixed unit class modulo $108/(3-i)$, possibly depending on $h$.

At any of these heights $T=X/h$, for all $A,K>0$ and fixed $\xi>0$, the sum over moduli $s\le T^{1/2-\xi}$, $(s,6)=1$, with weights $\tau(s)^K$ of the largest absolute unit-class error is
$$
                              O_{A,K,k,\xi}(T L^{-A}).             \tag{4}
$$
The principal term is the sum over $(n,s)=1$ divided by $\varphi(s)$. This is [the marked distribution proof](../sign-transfer.md#transfer-for-a-bilinear-mark) at fixed power slack, as in [the weighted version](Split-Prefix.tex#L216). Indeed both $q,d$ exceed fixed powers of $T$ because $q\le X^{1/k}$ and $h\le X^\delta$. For large primitive conductor $f\asymp F$ in $s=s' f$ and a block $q\asymp Q$, $d\asymp N$, the bound before divisor weights is, up to fixed log powers,
$$
                \frac{T/F+T/\sqrt Q+T/\sqrt N+\sqrt T F}{\varphi(s')}.
$$
Thus the displayed proof with $F\le T^{1/2-\xi}$ gives any log saving after the small-conductor threshold is chosen. At smaller conductors the fixed-class prime theorem applies to $q$, with the unit restriction at the factors of $s'$ retained. This proves (4) by the same product-interval separation and divisor-weight Cauchy bound. If $h>1$ and a unit class is imposed on $n_i$ at $s$, either $(h,s)=1$, giving one unit class of $n$, or both the count and principal sum vanish.

### Why the errors sum over the new prime

Expand $F_jF_l$ into assignments of band divisors. Use distinct primes across both assignments, since a shared prime cannot occur. Their combined product $d'$ is at most $X^{1/2-1/(2k)}$ by the strict inequality in (1). On the neighbors apply upper and lower sieves at the inert primes below $p$ with level $X^{1/(8k)}$. Each sieve index with its root assignments, the assigned band primes, and possibly the new prime $p$ at a neighbor prescribe a single **unit** class of $n_i$. The modulus is at most
$$
       X^{1/2-1/(2k)+1/(8k)+\delta}
                       \le (X/h)^{1/2-1/(8k)}
                           \qquad(1\le h\le X^\delta).             \tag{5}
$$
Both inequalities use $\delta<1/(10k)$ and $k\ge2$. All the counts in (3) are of nonnegative sequences, so the two sieves bound the original counts.

For $T_p^-$ apply (4) separately at each $p$ with $A_{i,p-}$, then sum the errors with weight $1/p$. For a new hit at $i$ use $J_p$ and apply (4) at height $X/p$. The sum costs only the reciprocal prime sum. For a new hit at $j$ or $l$, the new prime $p$ divides the modulus, but $A_{i,p-}$ in the input changes with $p$. Use
$$
                             A_{i,p-}=1-\sum_{h<p,\ h\in I}J_h.    \tag{6}
$$
For the term one apply (4) once at height $X$, summing over all these moduli. For each $h$ in the subtraction apply (4) once at height $X/h$ with the fixed weight $J_h$, now retaining only moduli and assignments with $p>h$. At a given modulus all possible choices of $p$, assignments and sieve factors have total coefficient cost bounded by a fixed divisor power. The condition $p>h$ only restricts the sum of absolute distribution errors. Consequently the cost is bounded by
$$
           O_{A,k}(X L^{-A})\left(1+\sum_{h\le Y,\ h\in I}1/h\right)
$$
before division by $D$, for arbitrarily large $A$. This is where separating by the first hit **before** summing the progression errors matters.

### Evaluation of the principal sums

After undoing (6), the marked integer is a unit at every inert sieve prime below $p$. A new hit on a neighbor restricts it also to a unit at $p$, giving $x_p^+$. A hit on the marked site has mass $b_p$ before testing the neighbors. At the assigned band divisors one can delete the coprimality restriction in the principal sum. Indeed a further divisibility of $n_i$ by any band prime $q\mid d'$ costs $O_k(1/q)$ in normalized mass, or $O_k(1/(pq))$ for the term $b_p$, by direct counting since $pq<X^{.7}$. In the new neighbor terms the factor $1/(p-1)$ is already present. The resulting aggregate errors are negligible in (3), as $q>X^a$ and the sums of the absolute reciprocal totient weights cost at most fixed powers of $L$. Similarly replacing $1/\varphi(d')$ by $1/d'$ and restoring the missing cross-site coincidences in the reciprocal sums cost $O_k(X^{-a})$ times at most log powers, using $\sum_{q>X^a}q^{-2}\ll X^{-a}$.

The density at each smaller inert prime $s$ is $2/(s-1)$ on units, with product of survivals $W_p$. The fundamental lemma at the level in (5) gives relative error $O_k(\epsilon_p)$ on decreasing $c_k$. The new neighbor roots at $p$ have combined density $2/(p-1)$. Together with the upper bounds for $x_p^-$ and $b_p$, these are precisely the first two lines of (3). The use of the nonnegative marked weight and the unit-restricted principal terms ensures that these relative errors multiply the indicated small masses.

## Comparison with the actual one-site laws

The algebraic identity
$$
   x_p^- - b_p - 2x_p^+/(p-1) = (1-2/(p-1))x_p^+
$$
matches the change of $V/v$. Apply (3) to
$$
        \frac{T_p^-}{V(p-)}-\frac{T_p^--H_p}{V(p)} .
$$
The coefficient of the first error $e_p$ is $O(1/(pV(p-)))$. The resulting variation agrees with that of $m' x_p^-/v(p-)$ to total absolute error $O_k(e^{-c_k/\delta})+o_X(1)$, because $V(p)^{-1}\ll L$ and $\sum_{p\le Y}\epsilon_p/p\ll_k e^{-c_k/\delta}$ after another change of constant.

For each of the other sites the normalized one-site moment differs from $m_{r_s}(X)$ by $O_k(e^{-c_k/\delta})+o_X(1)$ and has total absolute variation of that order. This follows from the [single-site part of the short-moment argument](band-survival.md#absolute-bounds-for-all-lower-moments), starting at cutoff one. To telescope their product against the marked-site moment, the latter needs bounded total variation independent of $\delta$. Through $Y_0=X^{\delta/s_0}$ of [the one-site calculation](band-survival.md#the-starting-distribution-and-its-survival), repeat that same short-moment argument at level $X^{\delta/8}$ even for $r_i=k$. The rounding cost summed with the new prime saves a power as $k b\le 1-\delta/4$ and $s_0$ can be taken greater than 16. The errors sum to $O_k(1)$ by grouping primes in bands $2^{-j-1}\delta L/s_0<\log p\le2^{-j}\delta L/s_0$. Above $Y_0$, every jump is $O_k(1/p)$ by the one-site upper sieves and the reciprocal sum is bounded in terms of $s_0$ only. This proves the needed total variation bound and hence (2). ∎

## The two remaining ranges under failure

Take $Z_*=X^{\exp(-C_0\sqrt{\log L})}$ with $C_0$ from the [joint sparse comparison](sifted-tails.md#statement). Fix any $2k+1$ nodes as in [the band test](band-survival.md#a-fixed-finite-set-of-tests), with its constants $K,c,\epsilon_0,\mu$, then take $\delta$ small enough for those nodes. For the two ranges of prime sizes take the following sets of triples from $\{0,\ldots,k\}^3$,
$$
 \begin{aligned}
 \mathcal J_+&=\{\mathbf r:\ \textstyle\sum_i r_i\ge k,\quad r_{(1)}+r_{(2)}\ge k/2\},\\
 \mathcal J_-&=\{\mathbf r\in\mathcal J_+:\ r_{(1)}>0\},\\
 D_p^\pm(z)&=\sum_{\mathbf r\in\mathcal J_\pm}
           (z-1)^{\sum_i r_i}(B_{\mathbf r}(p-)-B_{\mathbf r}(p)).
 \end{aligned}                                                     \tag{7}
$$

**Corollary 2.** If the strict count is $o(X/L)$ along a sequence, then on a subsequence there is one fixed node $z$ and one fixed choice of sign for which
$$
    \left|\sum_{U_X<p\le W_X,\ p\in I} D_p^\pm(z)\right|
                                     \ge \frac{c\mu}{16 K} .         \tag{8}
$$
Here $U_X\to\infty$, and throughout the interval the ratio $M(p-)/N(p-)$ of the measured top frequencies in [the first-drop condition (4)](band-survival.md#a-fixed-finite-set-of-tests) is between $1/2$ and $1-\epsilon_0$. The two possibilities are

* the minus sign with $W_X\le Z_*$, requiring **all three** indices positive,
* the plus sign with $Z_*\le U_X<W_X\le Y$. In this case
$$
      \sum_{Z_*<p\le Y,\ p\in I} (p-3)|D_p^+(z)|^2
                          \gg_{k,\delta,K} 1/\sqrt{\log L}.
$$

In fact take the interval and the maximizing node from [the band test, (4)](band-survival.md#a-fixed-finite-set-of-tests) and split the interval at $Z_*$ if necessary. One subinterval retains at least half the signed discrepancy in absolute value. In the expansion
$$
                    B_y(z)=\sum_{0\le r_i\le k}
                                  (z-1)^{\sum_i r_i} B_{\mathbf r}(y)
$$
one may delete every summand outside $\mathcal J_+$ **before summing over the primes**, with total absolute cost $O_k(e^{-c_k/\delta})+o_X(1)$ by (2). On the lower subinterval one may further delete every summand with a zero index in the signed interval sum, at cost $o_X(1)$ by [the two-part comparison (7)](sifted-tails.md#what-a-missing-atom-now-requires). This gives (8) for sufficiently small fixed $\delta$ since $\mu\asymp_k\delta^{3k}$. The signs and the nodes are drawn from finite sets, so both may be fixed along a subsequence. Above $Z_*$ use Cauchy and the bound $\sum_{Z_*<p\le Y}1/(p-3)\ll \sqrt{\log L}$ from Mertens. ∎

This identifies which terms of the actual perturbed multiplicative weights need a signed estimate. It does not prove cancellation for the mixed terms in (7).
