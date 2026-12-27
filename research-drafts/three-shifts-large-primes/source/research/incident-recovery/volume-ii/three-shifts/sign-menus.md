# The last inert prime after revealing every small factor

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Exact profiles](sign-profile.md) · [The earlier adaptive estimate](../Three-Consecutive-Cubic-Norms.tex#L3024) · [Three shifts](HANDOFF-2026-12-26.md)

Use the notation of [the profile theorem](sign-profile.md). At site $i$ let $S_i(\mathbf m,p)$ count the parameters with exact profile $\mathbf m$, one inert factor $p>w=X^{1/4}$ at $i$, of exponent one, and none elsewhere. Write $u_p=\log p/L$.

**Theorem.** Fix $0<\eta<1/10$. For sufficiently small fixed $\kappa>0$ depending on $\eta$, then sufficiently small fixed $\delta>0$ depending on $\kappa,\eta$, put
$$
 K(\mathbf m,p)=\frac{1.206\,b_0 H\nu(\mathbf m)}
                       {p(1-u_p)^{1/3}},\qquad
 b_0=\frac{e^{\gamma/3}4^{-1/3}}{\Gamma(2/3)}.
$$
For every $A>0$ one has
$$
 \sum_{D\le X^\kappa}
 \sum_{\substack{w<p\le X^{1-\eta}\\p\in I}}
 \big(S_i(\mathbf m,p)-K(\mathbf m,p)\big)_+
 \ll_{A,\eta,\kappa,\delta} X L^{-A}.
 \tag{1}
$$
In particular one may choose a different set of exceptional primes to discard at every full profile, using the observed counts to make the choices. The profile includes the exact valuations on both neighbors. Its effect is more than a change of cofactor weight in the [ordinary marked estimate](sign-transfer.md#transfer-for-a-bilinear-mark), since the selected prime table now varies with the modulus.

## Proof of the adaptive estimate

For each profile use any coefficients $0\le\alpha_{\mathbf m}(p)\le1$ supported on the indicated inert primes. In the weighted upper bound drop both neighbors' clean conditions above $w$ while keeping all three exact profiles. Fix the marked site's $m=m_i$, put $T=X/m$, $R=D/m$ and write $n_i=m p b$. The cofactor $b$ is clean and $Y$-rough. Assume $\kappa<\eta/100$, $\delta<\kappa$. Thus $b\gg X^{\eta-\kappa}$.

Use the two upper sieves and the same principal-term calculation as in the [profile proof](sign-profile.md#proof-of-the-profile-inequality), with inert level $X^{1/2-8\kappa}$ and allowed-prime level $X^\kappa$. The total modulus is at most $X^{1/2-6\kappa}$, including $R$. The marked variable $p b$ is a unit at each modulus prime, since these primes are inert through $w$ or in $G$ through $Y$. The zero restrictions on the cofactor and the strict lower endpoint on $p$ are used here.

### Summing the discrepancies

Denote the total modulus by $s$, including all prescribed powers, and the primitive conductor of a nonprincipal character by $q\mid s$. In particular $(q,6)=1$. At a given $s$ the choices of prescribed neighbor factors, sieve indices and assigned roots, with their absolute coefficient weights, cost $\ll\tau(s)^J$ for a fixed $J$. This follows by assigning the exponents of $s$ to the two prescriptions and sieve factors, with the bounded-depth absolute error weights of the [alternating sieve](../Simultaneous-Cubic-Fibres/surface/surface.tex#L78). The fixed class modulo $Q_i$ of $pb$ is separated into the finitely many classes for $p,b$.

Use dyadic blocks $p\asymp P$, $b\asymp B$, with $PB\asymp T$. Remove the product interval by truncated Perron as in [the marked proof](../Arithmetic-Records.tex#L747). This costs a logarithmic factor, leaving coefficients multiplied by phases of modulus one. The cofactor coefficients $\beta_b$ stay independent of the two neighbor prescriptions. The prime coefficients can vary with them. No imprimitive coprimality restrictions remain, by the unit observation above.

For $q\le L^M$, where $M$ is fixed and can be taken arbitrarily large, retain the original product interval and fix $p$. The twisted cofactor sums have arbitrary logarithmic savings uniformly over the intervals. Indeed isolate the largest prime $r$ of $b$, write $b=e r$ and fix $e$. The prime $r>Y$ is allowed, is at least the largest prime of $e$, and obeys only interval and fixed residue conditions besides its Frobenius class. The [small-conductor estimate](../Arithmetic-Records.tex#L623) applies separately to the two allowed classes. As $\log r\ge\delta L$, summing over $e$ costs at most one logarithm in the bound $O_N(B/L^N)$ with an arbitrarily large saving exponent, increased independently of the divisor weight. The sum over $q\le L^M$, their characters and the modulus weights costs at most fixed powers of $L$. In particular one can use
$$
 \sum_{s\le X,\ q\mid s}\frac{\tau(s)^J}{\varphi(s)}
 \ll_J \frac{\tau(q)^J}{\varphi(q)} L^{O_J(1)}.
 \tag{2}
$$

For $L^M<q\asymp Q\le X^{4\kappa}$, keep $q$ fixed first. Write $P_{\mathbf m}(\psi)$ and $B(\psi)$ for the prime and cofactor character sums on a separated block. For each prime table, ordinary character orthogonality at this **single** modulus gives
$$
 \sum_{\psi\bmod q} |P_{\mathbf m}(\psi)|^2
 \ll (P+q)P\ll P^2 .
$$
Indeed each residue class contains $O(1+P/q)$ possible summands. Cauchy on primitive characters therefore bounds the sum of absolute products for this table by
$O(P)(\sum_{\psi\bmod q}^* |B(\psi)|^2)^{1/2}$.
This bound no longer depends on the prime table, so we may now sum over $s$ by (2). Cauchy over $q$ and the primitive large sieve for the common cofactor sequence bound this conductor block by
$$
 \ll L^{O_J(1)}
 P\left(\sum_{q\asymp Q}\frac{\tau(q)^{2J}}{\varphi(q)^2}\right)^{1/2}
       ((B+Q^2)B)^{1/2}
 \ll L^{O_J(1)}T Q^{-1/2}.
$$
Here $Q^2\ll B$ by the exponent choices, and the divisor moment in parentheses is $\ll Q^{-1}L^{O_J(1)}$. Increasing $M$ absorbs the logarithms.

For $q\asymp Q>X^{4\kappa}$ one can afford to fix both neighbor prescriptions first. For each table the sum of $1/\varphi(s)$ with the absolute weights over multiples of $q$ is $\ll X^{o_X(1)}/Q$ by (2). Apply the primitive large sieve to both variables. Before summing over the at most $X^{\kappa+o_X(1)}$ tables, the estimate is
$$
 \ll X^{o_X(1)}
 \left(T/Q+T/\sqrt P+T/\sqrt B+\sqrt T\,Q\right).
$$
Since $P\gg X^{1/4}$, $B\gg X^{\eta-\kappa}$, $Q\le X^{1/2-6\kappa}$ and $T\ge X^{1-\kappa}$, a fixed power saving persists after this sum. Finally sum over the marked site's $m$ with $\sum 1/m\ll L$. This proves that all discrepancies together cost $O_A(X L^{-A})$, uniformly in the prime tables.

### Main terms

For each fixed $p$ apply [the rough clean cofactor estimate (4)–(5)](sign-profile.md#one-site-masses-after-removing-the-small-primes) in the required unit class with $r=1-u_p-\log m/L\ge\eta-\kappa$. Before the remaining sieves, the principal mass of the marked site at this prime, in units $(T/108)V_1(w)V_G(Y)$, is at most
$$
 \frac{b_0+o(1)}{p(1-u_p)^{1/3}}
$$
in the successive limits $X\to\infty$, $\delta\downarrow0$, $\kappa\downarrow0$ at fixed $\eta$. The change from $r$ to $1-u_p$ is uniform at this fixed endpoint. The remaining survival products restore $H\nu(\mathbf m)$, including the extra power test at each prime of $R$. The [alternating upper factor at two](../Simultaneous-Cubic-Fibres/direct/direct.tex#L74) is strictly smaller than $1.206$, leaving room for all the uniform limiting errors. Thus the main bound is at most $\sum_{\mathbf m,p}\alpha_{\mathbf m}(p)K(\mathbf m,p)$. Taking precisely the entries with positive excess proves (1). ∎

## Simultaneously disjoint choices under failure

Suppose $\sum_{\mathbf m} C(\mathbf m)=o(X/L)$ along a sequence. For sufficiently small fixed $\eta$, then $\kappa$, then $\delta$, the following holds outside a set of profiles of $\nu$-mass $o(1)$ among $D\le X^\kappa$.

* There are $\gg H\nu(\mathbf m)$ single-exception parameters with $X^{.319}<p\le X^{1-\eta}$, even after dropping **all** entries $(i,\mathbf m,p)$ with $S_i(\mathbf m,p)>2K(\mathbf m,p)$.
* Among these one may select $\lfloor X^{.319-2\kappa}\rfloor$ parameters per retained profile so that **all** selected inert obstruction primes across **all** profiles are distinct.

To prove the first assertion, the [profile inequality](sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites) retains a positive margin after restricting the last prime to $p\le X^{1-\eta}$. In detail, add to the cost there the indicator that $j=1$ and $p>X^{1-\eta}$. Its composite-cofactor contribution is $O(\eta^{2/3})$ in units $H\nu(\mathbf m)$ by the endpoint estimate for (3) there, using $1-u_p-\log m/L<\eta$. The distribution step for this cost is the ordinary one with a fixed prime interval and a common cofactor restriction. The prime-only case still costs $O(\delta^{2/3})$. Thus one may use $.0003$ in place of $.0004$ in that lower bound after choosing $\eta$ sufficiently small. The total mass of entries dropped for large individual counts is at most twice the total positive excess in (1), summed over the three sites. The clean count assumption and Markov's inequality with weights $\nu(\mathbf m)$ give the first assertion.

Each remaining prime can account for at most $O_\eta(H\nu(\mathbf m)X^{-.319})$ parameters at that profile, by summing the three bounds $2K(\mathbf m,p)$. Hence every retained profile offers $\gg_\eta X^{.319}$ distinct primes. There are at most $X^{\kappa+o_X(1)}$ profiles. A greedy choice of the requested number per profile excludes at most $X^{.319-\kappa+o_X(1)}$ already used primes, proving the second assertion. This holds in particular across all eight residual-sign families in [the profile theorem](sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites).
