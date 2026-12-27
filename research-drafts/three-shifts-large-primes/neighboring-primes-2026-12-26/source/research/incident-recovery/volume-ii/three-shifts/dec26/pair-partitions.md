# The factorization at one clean site given almost all of the other

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Clean-pair asymptotics](pair-asymptotic.md) · [The divisor comparison](pair-transfer.md#the-comparison) · [Earlier single-site partition law](full-inert-parts.md#the-mass-of-inert-primes-and-the-largest-one) · [Finite checks](check_pair_partitions.py)

Choose $t$ uniformly among the parameters counted in (1) or (2) of the [pair theorem](pair-asymptotic.md). Thus $X<t\le2X$, $t\equiv3\bmod108$, $w=t-i$ and $v=t-j$ have no inert prime factors, and the remaining $u=t-l$ may be required to have none through $B=(\log X)^D$ for any fixed $D>0$. Put $B=1$ if this last condition is absent. Use $L=\log X$.

At a clean integer $w$ arrange the prime occurrences in descending order. Record the pairs $(\log p/\log w,\mathcal L_p)$ with $\mathcal L_p=S$ at a completely split prime and $\mathcal L_p=T$ at a transposition. The primes 2 and 3 can be given either label. Denote the list by $\mathcal P(w)$. For a metric put each mass in the coordinate of its label at its rank, with zero in the other coordinate, and use $\ell^1$ on these arrays. Equivalently one can form the list from the normalized shift $n_i=(t-i)/(3-i)$. Removing at most one prime among 2 and 3 and renormalizing changes the array by $O(1/L)$ since on the chosen progression both have bounded valuations.

Let $v_*$ be the **actual integer** left from $v$ by deleting all occurrences of the candidate primes of the [divisor comparison](pair-transfer.md#the-comparison). These are completely split, $1\bmod108$, and at most $\exp(L^{.46})$. In particular $v_*$ records the entire factorization above this bound and all transpositions at every scale.

## The conditional law

**Theorem.** Let $\mathcal P_\infty$ be a Poisson–Dirichlet partition of parameter $2/3$ with independent labels having probabilities $1/4$ for $S$ and $3/4$ for $T$. For every bounded continuous test $f$ on the labeled lists,
$$
  \mathbb E\left|\mathbb E(f(\mathcal P(w))\mid v_*)-
                              \mathbb E f(\mathcal P_\infty)\right|\longrightarrow0 .    \tag{1}
$$
The same holds interchanging the two sites. In particular
$$
         (\mathcal P(w),\mathcal P(v))
          \ \Longrightarrow\ \text{two independent copies of }\mathcal P_\infty .
$$
The conditional assertion is for each fixed test. In particular it does not assert total variation convergence of discrete lists to a continuous law.

We first give a uniform arithmetic form. Fix $0<\sigma<1/2$ and coefficients $|a_e|\le1$ on $1\le e\le X^{1-\sigma}$ composed entirely of allowed primes greater than $X^\sigma$. Allow $e=1$. Set
$$
      A(w)=\sum_{e\mid w}a_e,\qquad
      m_A=\sum_e\frac{a_e}e(1-\log e/L)^{-1/3}.
$$
Then uniformly in these coefficients and all $|g|\le1$,
$$
                   \mathbb E\big[(A(w)-m_A)g(v_*)\big]=o_\sigma(1).              \tag{2}
$$
The tests on the integer at the two sites can be chosen independently. The divisor coefficients are common to all values of $v_*$.

## Divisor weights on a clean integer

In the [comparison](pair-transfer.md#the-comparison), one can include allowed primes above $X^\sigma$ among the primes permitted in $d$. The proof is identical for these primes. They leave the centered function invariant at candidate primes, avoid the small primes and all marked groups in its divisor model, and are units modulo all periods used in the Mellin estimate. The support bound $d\le X^{1-\epsilon}$ still applies to the whole index.

We detail the necessary changes to the truncation argument since an index $e$ close to $X^{1-\sigma}$ leaves much less space for inclusion-exclusion. Use the notation $T_0=\exp(L^{.1})$ for the small cutoff called $T$ in the [pair theorem](pair-asymptotic.md#approximating-the-clean-test), so $T$ here can denote the transposition label. Put $y=X^\zeta$, $a=\zeta^{3/4}$, with $a<\sigma/8$. Replace the approximant $P$ there by
$$
    P_A(w)=\rho_{T_0}(w) U_s(w)
       \sum_{e\mid w}a_e\!
       \sum_{d\mid w,\ ed\le X^{1-a}}^{*}\mu(d).
$$
As before the star restricts to squarefree products of inert primes above $y$. The three index supports (the upper sieve, $e$, and $d$) are disjoint. Thus the index through $X^{1-a/2}$ has bounded coefficients. Write $m_{P_A}$ for the main term of the divisor polynomial after removing $\rho_{T_0}$. The error $E_A=|P_A-\rho A|$ is invariant under all candidate primes and bounded by fixed divisor powers.

The two upper bounds (4) of the pair theorem hold with $E_A$ in place of $E$, allowing $\Delta$ to depend on $\sigma$. Indeed apply (5) there under each $e\mid w$, with the cutoff on $d$ replaced by $X^{1-a}/e$, and sum in absolute value. For the first error the full level is unchanged and the extra reciprocal cost is bounded by
$$
              \sum_e1/e\le\prod_{X^\sigma<p\le X}(1-1/p)^{-1}\ll_\sigma1 .
$$
For the second error the needed bound is
$$
             \sum_{X^{1-2b}<ed\le3X}^{*} 1/(ed)\ll_\sigma b\zeta^{-1/3}
                \qquad(L^{-1/2}\le b\le a).
$$
Here the star is on $d$ and $e$ runs over its indicated support. In fact $\log d\ge(\sigma-2b)L$ so remove a prime of $d$ with the weight $\log p/L$, just as in (7) of the pair theorem. Apply the sieve (8) there on writing $w=edn$. Again $ed$ is coprime to all sieve primes. The last short range has the same bound by Hölder since any given $w\le 3X$ has at most $2^{2/\sigma}$ choices for $e$. All estimates are uniform in $a_e$.

On the one-site interval $(X,2X]$ without progression, for each such $e$ the identity $\rho(en)=\rho(n)$ gives
$$
 \frac1X\sum_{X<w\le2X}\rho(w) A(w)
    =(C_*m_A+o_\sigma(1)) V(X)
$$
by the one-site mean at $X/e\ge X^\sigma$ and Mertens. Consequently
$$
           m_{P_A}V(T_0)=(C_*m_A+O_\sigma(\Delta)+o_X(1))V(X).           \tag{3}
$$

In the [reversed comparison (9)](pair-asymptotic.md#reversing-the-comparison-on-the-error) use $E_A$ and bound $g(v_*)$ absolutely. In the forward comparison put $G(v)=\rho(v)g(v_*)$ times the required progression indicator. This is invariant under every candidate prime. For either third polynomial $W=U_b,L_b$ we obtain
$$
 \mathcal S(\rho(w) A(w) G(v) W(u))
   =m_{P_A}\mathcal S(\rho_{T_0}(w)G(v)W(u))
          +O_\sigma((\Delta+o_X(1))X V(X)^2 V(B)).
$$
Here $\mathcal S$ includes the smooth cutoff, coin weight and progression. The second sum is $\ll X V(T_0)V(X)V(B)$ in absolute value. Indeed use $B_*$ for $|W|$, upper sieve $v$ above $T_0$ at the level of (9) there, and count the smaller tests by CRT as in (6) of that proof. Thus (3) and the same calculation for $A=1$ cancel the two leading terms after subtraction with multiplier $m_A$.

To pass to the exact third test, note that $|A(w)|+|m_A|\ll_\sigma1$ throughout the interval. The error using $U_b$ is bounded by the same constant times the positive count with $U_b-L_b$, which is $O((e^{-c_3s}+\Delta+o_X(1))X V(X)^2 V(B))$ by (10) and the main term of the pair theorem. Remove the coins on the positive population, using the same boundedness. Pass to the sharp interval by bounding the endpoint strips by their clean-pair masses, as evaluated by the smooth asymptotic in the pair theorem. Letting the fixed errors tend to zero and dividing by that theorem proves (2).

## From divisors to partitions

Use [OpenAI's passage from factorial measures to size-biased sampling](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/08-poisson-dirichlet.tex#L14-L182) with the new one-site density. For detail, take $r$ ordered draws from the occurrences at $w$, without replacement, with probabilities proportional to log size. Pad by zeros if needed. First restrict the normalized sizes $x_b=\log p_b/L$ to a compact subset of
$$
                x_b>0,\qquad \sum_{b=1}^r x_b<1 .
$$
Repeated large primes have vanishing probability even on the clean-pair population by counting multiples of squares. The selection weights on this region are uniformly
$$
                (1+o(1))\prod_{b=1}^r \frac{x_b}{1-\sum_{j<b}x_j}.
$$
Indeed $\log w/L=1+O(1/L)$. For a fixed continuous compactly supported test of these sizes and labels multiply by the displayed weights and sum over all orders of the factors of $e$. The resulting coefficient is bounded in terms of the test and $r$, so after rescaling (2) applies with sufficiently small fixed $\sigma$.

By the prime theorem in the fixed field the reciprocal measures tend to $\delta_\lambda\,dx/x$ with $\delta_S=1/6$, $\delta_T=1/2$. Hence, against every $g(v_*)$ as in (2), the expectation of the test equals its integral against
$$
   \left(1-\sum_{b=1}^r x_b\right)^{-1/3}
       \prod_{b=1}^r\frac{\delta_{\lambda_b}\,dx_b}{1-\sum_{j<b}x_j}      \tag{4}
$$
times $\mathbb E g(v_*)$, up to a uniform $o(1)$. With $u_b=x_b/(1-\sum_{j<b}x_j)$, summing labels yields independent densities $(2/3)(1-u_b)^{-1/3}\,du_b$ on $(0,1)$. The labels are independent with probabilities $1/4,3/4$. In particular the integral is one. By exhausting the open simplex, positivity for $g=1$ removes the compact restriction, with the same error bound for $|g|\le1$. This proves the uniform assertion for every fixed number of draws.

In the limit the expected remaining mass after $r$ draws is $(2/5)^r$. Sort the drawn pieces and pad by zeros. This approximates the full labeled partition in probability in the successive limits. Indeed fix a positive size threshold. With probability tending to one as $r$ increases the remaining mass is below it. The sorted larger pieces are then already in place. The total mass in smaller pieces can be made arbitrarily small in expectation by decreasing the threshold, first for the limiting independent draws and then on the integers by convergence of finitely many draws and the remaining-mass bound. No positive limiting masses tie. The sorted limiting sequence is the defining size-biased construction of Poisson–Dirichlet$(2/3)$. This proves weak convergence and the uniform comparison against $g$ first for bounded Lipschitz tests. Bounded continuous tests follow by tightness of this convergent family and uniform approximation on compact sets. Taking $g$ equal to the phase that realizes the absolute conditional difference gives (1).

Finally $\log(v/v_*)/L\to0$ in probability. Apply the [factorial moment bound for the candidate product](pair-transfer.md#the-cost-of-the-coins) with threshold $X^\delta$ for each fixed $\delta>0$. It still takes at least $L^{.5}$ distinct candidate primes to exceed the threshold for large $X$. Repeated candidate primes occur on $O(X\exp(-L^{.27}))$ integers by summing prime-square multiples. Both exceptional sets are negligible after division by the clean-pair count. Thus the two labeled partitions of $v$ and $v_*$ are at distance tending to zero in probability. All retained pieces above any fixed positive threshold keep their ranks, the normalization changes by $o(1)$, and the small pieces are handled as above using the marginal law for $v$. Define the partition at $v_*=1$ arbitrarily. Apply (1) with a second bounded Lipschitz test on $v_*$ and then use marginal tightness. This proves the joint conclusion. ∎
