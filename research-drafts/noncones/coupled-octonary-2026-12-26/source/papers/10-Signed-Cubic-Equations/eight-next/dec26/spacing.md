# Which denominators can a smooth delta identity omit?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The question about three factors](../../../../research/cubic-transfers/Handoff-2026-12-26.md#what-a-negative-input-must-accomplish) · [Classical kernel and Fourier bound](../../nonary/circle.tex#L62-L106)

At the usual scale, **every reduced fraction up to a sufficiently small constant times the full denominator range is compulsory**. This holds even for numerator-dependent kernels, and there is a version for one-sided tests. The prime part alone retains the entire power loss of the ordinary termwise estimate in eight variables.

## Isolation of one reduced fraction

Let $Q\to\infty$, $C\ge1$ fixed, $e(u)=\exp(2\pi i u)$, and write
$$
 D(n)=Q^{-2}\sum_{r\le CQ}\sum_{b\bmod r}^*
                 e(bn/r)h_{r,b}(n/Q^2).
$$
Use smooth compactly supported functions, allowed to depend on $Q$, with
$$
 |\widehat h_{r,b}(t)|\ll_N (1+r|t|/Q)^{-N} \qquad(N\ge1) .           \tag{1}
$$
Here the Fourier sign is negative and the constants are uniform. Missing terms have zero kernel. Assume $D(n)=\mathbf1_{n=0}$ on the integers. If only an interval $|n|\le cQ^2$ is needed, multiply the kernels by a fixed smooth cutoff of $n/Q^2$ supported there and equal to one near zero. Condition (1) is preserved by convolution, and the conclusion concerns the cut-off kernels.

**Theorem 5.** Uniformly for each reduced $a/q$, $q\le CQ$ and $|t|\le Q/(2Cq)$,
$$
            \widehat h_{q,a}(t)=1+O_A((q/Q)^A)\qquad(A>0).           \tag{2}
$$
In particular there is a $\delta>0$ independent of $Q$ such that every $a/q$ with $q\le\delta Q$ occurs. For real $D$ satisfying only $D(n)\le0$ for $n\ne0$ and $\sum_n D(n)\ge c_0>0$, we still have
$$
           \operatorname{Re}\widehat h_{q,a}(t)
                     \ge c_0-O_A((q/Q)^A).
$$

**Proof.** Test $D$ against $e(-an/q-tn/Q^2)$. The result is one, or in the one-sided case has real part at least $\sum_n D(n)$. By Poisson summation it equals
$$
 \sum_{r\le CQ}\sum_{b\in\mathbf Z,\ (b,r)=1}
       \widehat h_{r,b\bmod r}\big(t+Q^2(ar-bq)/(qr)\big).
$$
The zero determinant gives just the term in (2). For each nonzero $m=ar-bq$, there are at most $1+CQ/q$ choices of $r$ since $a$ is a unit modulo $q$, and then $b$ is determined. At the Fourier scale in (1) the argument has absolute size at least
$$
                 |m|Q/q-r|t|/Q\ge |m|Q/(2q).
$$
Summing with $N>A+2$ proves the assertion. The same proof allows a factor $Q^\epsilon$ on the right of (1) at the cost of this factor on the error in (2). Thus even a fixed polynomial loss, independent of $N$, cannot omit moduli $q\asymp Q^{1-\sigma}$ for fixed $0<\sigma<1$. $\square$

## After the real integral

Take the [octonary window](../../radial/window.tex#L4-L46) with smooth top $F_3$, $Q=B^{3/2}$ and smooth nonnegative weight $w$ supported where $\nabla F_3\ne0$, positive at a real leading zero. Use exact equality in Theorem 5 with the cutoff equal to one also on all $f_B(z)=F(Bz)/B^3$ for $z\in\operatorname{supp}w$. For
$$
 J_B(t,u)=\int w(z)e(tf_B(z)-u\cdot z)\,dz,\qquad
 R_{q,a}(u)=\int\widehat h_{q,a}(t)J_B(t,u)\,dt
$$
we have, uniformly on $|u|\le1$,
$$
          R_{q,a}(u)=\int J_B(t,u)\,dt + O_A((q/Q)^A).
$$
Indeed $J_B$ decays rapidly in $t$ there by integration by parts, uniformly for large $B$. Apply (2) on its interval and (1) on the tails. The unweighted integral is the Fourier transform of $w\,d\sigma/|\nabla f_B|$ on $f_B=0$. On the patch this follows by a smooth change of coordinates and Fourier inversion. As $B\to\infty$ its value at zero tends to the positive real density and its first $u$ derivatives are bounded. Hence for some $\rho,\delta>0$,
$$
          \operatorname{Re} R_{q,a}(u)\gg1
             \qquad(q\le\delta Q,\ |u|\le\rho).
$$

For numerator-independent kernels the [Poisson formula](../../nonary/circle.tex#L107-L124) in eight variables, normalized by $B^5$, weights the complete sums $S_q(v)$ by $q^{-8}R_q(Bv/q)$. Even **after** the $t$ integral, the cost of substituting the square-root envelope $p^{9/2}$ and summing absolute values on primes off the dual alone satisfies
$$
 \sum_{\delta Q/2<p\le\delta Q}
 p^{-8}p^{9/2}
 \sum_{0<|v|\le\rho p/B,\ \Delta(v)\not\equiv0\bmod p}
                |R_p(Bv/p)|
      \gg \frac{Q^{1/6}}{\log Q}.
$$
Here $\Delta$ is the defining polynomial of the projective dual. For all large primes its reduction is nonzero. The box has side comparable to $Q^{1/3}$, so the polynomial zero bound over the residue field removes a vanishing proportion. Now use the prime number theorem and $Q\cdot Q^{-7/2}Q^{8/3}=Q^{1/6}$.

This lower bound concerns the cost of that estimate. It gives no lower bound for the actual traces. Even with numerator dependence, on $p\asymp Q^{1-\sigma}$ one may replace every $R_{p,a}$ by the same unweighted integral above with total error smaller than any power of $Q^{-1}$ on this box. The number and sizes of the finite sums are polynomial in $Q$. The resulting square-root envelope still costs $\gg Q^{1/6-11\sigma/2}/\log Q$ for $0<\sigma<1/33$.

Thus the suggested differencing on three comparable factors cannot handle the full range by a choice of smooth delta formula alone under (1). One needs arithmetic cancellation, a different scale or tails, or an identity using special information on the values of $F$. The theorem does not exclude an argument that exploits cancellation between different moduli.
