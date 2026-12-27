# Power residues of the ratio of two clean integers

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The pair comparison](pair-transfer.md) · [The third sieve](third-centers.md) · [Conditional profiles](third-profiles.md) · [Finite checks](check_pair_residues.py)

Use the population of the [third-sieve theorem](third-centers.md#two-clean-sites-with-a-larger-third-sieve). Thus $X<t\le2X$, $t\equiv3\bmod108$, $w=t-i$ and $v=t-j$ are clean, and $u=t-l$ is clean through $Z$. Keep its notation
$$
 L=\log X,\qquad B=L^D,\qquad B\le Z\le Y=X^{\exp(-C\sqrt{\log L})}.
$$
The sites may be permuted freely. Take a uniform parameter from this population.

## A growing number of residue classes

**Theorem.** Fix $A>0$. Choose distinct primes $p$ in
$$
            \exp((\log L)^2)\le p\le\exp(L^A)
$$
and subgroups $K_p\subset\mathbb F_p^\times$ of indices $a_p\ge2$ with $\prod_p a_p\le L^2$. Record the cosets of $w/v$ in
$$
                  \mathcal G=\prod_p\mathbb F_p^\times/K_p.
$$
Use an extra symbol if any coordinate is a nonunit. Call this record $R$. Let $v_\circ$ be $v$ with all occurrences of candidate primes from **both** the [pair graph](pair-transfer.md#the-comparison) and the [third graph](third-centers.md#centering-an-arbitrary-test) deleted. Let $T$ be the vector of prime valuations of $u$ for $B<p\le Y$.

For all $|g|,|h|\le1$, uniformly in the choices above,
$$
 \mathbb E\left[
   g(v_\circ)\left(h(R,T)-\frac1{|\mathcal G|}
                            \sum_{r\in\mathcal G}h(r,T)\right)\right]=o(1).
                                                                    \tag{1}
$$
In particular $R$ is asymptotically uniform in expected conditional total variation given $T$. It is also asymptotically uniform in expected conditional total variation given $v_\circ$ alone. For this second conclusion one may replace $g(v_\circ)h(R,T)$ in (1) by any bounded test of $(R,v_\circ)$, taking the uniform average in its first argument. The two conditional conclusions are separate.

For example, the Legendre symbols of $w/v$ at $\lfloor2\log_2 L\rfloor$ chosen primes have the joint fair sign law up to $o(1)$ in total variation. These may all be primes of order $X^\delta$ for any fixed $\delta>0$ (use $A>1$). At a prime away from six the event $p\mid u$ selects one **specific** ratio on the units. Equidistribution among $L^2$ cosets does not give its probability to relative precision when $p$ has power size.

## Cancellation in one long variable

Write $\rho$ for the clean indicator on ordinary integers. Let $\chi$ be a Dirichlet character modulo $q\le\exp(L^{A_0})$ with primitive conductor at least $\exp(\tfrac12(\log L)^2)$, where $A_0\ge2$ is fixed. For some $\eta>0$ depending only on $A_0$, uniformly for $X^{1/2}\le U\le X^2$ and $|\tau|\le X^3$,
$$
                \sum_{n\le U}\rho(n)\chi(n)n^{i\tau}
                                 \ll U X^{-\eta}.                   \tag{2}
$$

Here are the analytic details. Use [OpenAI, *The extended Riemann hypothesis for Dedekind zeta functions*, theorem and corollary on Hecke functions](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L104-L117). Write $\varepsilon$ for the nonprincipal character modulo three. In the Eisenstein field use the cubic ideal character $\xi$ taking the primary generator of an ideal prime to six modulo two and sending $\omega$ to $\omega$, as in [the cubic trace](cubic-trace.md#the-two-weights). This character is of finite order with ray modulus dividing six, by multiplicativity of primary generators. Write $\chi_N$ for $\chi$ of the ideal norm. Then
$$
 \sum_n\frac{\rho(n)\chi(n)}{n^s}
  =L(s,\chi)^{2/3} L(s,\varepsilon\chi)^{-1/3}
           L_{\mathbb Q(\omega)}(s,\xi\chi_N)^{1/3} E(s).            \tag{3}
$$
The factor $E$ is bounded absolutely and uniformly on $\Re s\ge3/4$. Indeed at $p>3$ the coefficient identity after removing $\chi(p)$ is
$$
                 \rho(p)=\tfrac23-\tfrac13\varepsilon(p)
                                 +\tfrac13\lambda(p)
$$
by the split, inert and transposition values $2,-1,0$ of the cubic trace $\lambda$. The remaining logarithms cost $O(p^{-2\Re s})$ per prime, with bounded corrections at $2,3$.

None of the three characters is principal. For the first two use the large conductor. For the last one, conjugation fixes $\chi_N$ and inverts the nontrivial cubic character. The latter stays nontrivial on ideals prime to $6q$, by prescribing the primary generator modulo three, its nontrivial unit residue modulo two and unit residues at the remaining prime factors of $q$. Thus all three functions are holomorphic and nonvanishing in $\Re s>1/2$ by ERH and the usual nonvanishing on the one-line for nonprincipal characters. Missing Euler factors have no zeros there. Use logarithms continued from the Euler products.

Each function $F$ here has a polynomial bound in $q(2+|\Im s|)$ on $0.55\le\Re s\le4$. For the Dirichlet functions sum complete periods and use partial summation. For the Eisenstein function sum over primary generators, with weight periodic modulo $6q$ in both coordinates and of mean zero. Indeed multiply the variable by $\omega$ on the full two-primary component of $6q$, and act identically elsewhere. The norm is preserved modulo $q$, and the weight is multiplied by $\omega$. Counting in each residue class up to norm $U$ has boundary error $O(\sqrt U/(6q)+1)$, enough for the polynomial bound by partial summation.

For clarity, apply Borel–Carathéodory to $\log F$ on the circle of radius $1.45$ about $2+it$. The upper bound for its real part just proved and the Euler bound at the center give $\sup|\log F|\ll\log(2q(2+|t|))$ on radius $1.4$. On radius $1-\delta$ the Euler products give $O_\delta(1)$. By the three-circles theorem, on radius $1+\delta$ the bound becomes
$$
   \ll_\delta \big(\log(2q(2+|t|))\big)^{\theta},
   \qquad
   \theta=\frac{\log((1+\delta)/(1-\delta))}
                 {\log(1.4/(1-\delta))}.
$$
Take $0<\delta<1/8$ small enough that $A_0\theta<1$. Consequently (3) is bounded by $X^{o(1)}$ on $1-\delta\le\Re s\le2$ at heights through $2X^5$. Apply truncated Perron at a half-integer endpoint $\lfloor U\rfloor+1/2$, starting at $1+1/L$ with height $X^5$, to the series shifted by $-i\tau$. The bounded coefficients give error $O(UL^2/X^5)$ by summing the Perron kernel error on either side of the endpoint. Shift to $1-\delta$. The vertical integral is $O(U^{1-\delta} X^{o(1)})$ and the horizontal costs are $O(U X^{-5+o(1)})$. This proves (2).

We will also use (2) with a bounded periodic test of period at most a fixed log power and on subintervals of a dyad of scale $X^{1+o(1)}$. Split into residue classes $b\bmod d$, divide out $(b,d)$, and expand the resulting unit class in characters modulo $d/(b,d)$. The clean indicator is completely multiplicative, and twisting by a character modulo $d$ can decrease the conductor by at most $d$. In the applications the initial conductor is at least $\exp((\log L)^2)$ and only a fixed number of such twists occur. Thus the hypothesis of (2) holds with room, and the cost of the expansions is a fixed power of $L$.

## The graph with a large character

Put $Q=\prod_p p$ over the chosen primes. Then $Q\le\exp(L^{A_0})$ for large $X$ on taking $A_0>A+2$. In both graphs remove the primes of $Q$ from the candidate groups when forming the coins $\Omega_2,\Omega_3$ and lists. The number removed is $O(\log L)$. Every group prime is larger than any fixed log power eventually, so group masses and all prime character sums in the [character-cell calculation](pair-transfer.md#source-results-and-the-choice-of-primes) change by less than any inverse log power. Both [coin](pair-transfer.md#the-cost-of-the-coins) [estimates](third-centers.md#the-sharp-cutoff-and-the-joint-laws) still hold by the identical mass bounds. For $v_\circ$ continue deleting the original groups.

For any nontrivial character $\chi$ of $\mathcal G$, inflate it to a Dirichlet character modulo $Q$, extended by zero on nonunits. Its primitive conductor contains at least one of the selected primes. For either a fixed smooth interval cutoff $\Psi(t/X)$ supported inside $(1,2)$ or any translate by $O(1/X)$ in the argument, and any fixed $M_0$, take any divisor polynomial $W(u)$ of fixed log-power level and coefficient bound, on moduli prime to six. Then
$$
 \sum_t\Psi(t/X)\Omega_2(w,v)\rho(w)\rho(v)
                  \chi(w)\overline{\chi(v)}g(v_\circ)W(u)
                                     \ll_{M_0,\Psi} XL^{-M_0}        \tag{4}
$$
We will restore the actual $\rho_B$ only after adding the characters.

To prove this polynomial version use [the physical pairing and local Mellin estimate](pair-transfer.md#the-physical-pairing) with first core $\rho$ instead of the centered divisor polynomial there. The second core is $\rho(v)g(v_\circ)$ including the progression. Each polynomial term $b\mid u$ is expanded using opposite twists of conductor dividing $b$ as in (2) of the comparison. At the two physical endpoints the new large characters are also opposite. Their product is unchanged on stripping any shared product, since the removed candidates are precisely the potentially nonunit ones. No size of $Q$ is lost in the graph or in the norm estimates. Only the final first-endpoint energy bound changes.

In detail, in [the local Mellin integral (3)](pair-transfer.md#the-physical-pairing) use the sequence
$$
       \rho(w)\chi(w)\alpha(w) W_{\mathbf t}^{\mathbf b}(w)
$$
with $\alpha$ periodic of fixed log-power period. Keep $\chi$ separate from this periodic test. Extract a small marked prime $p_s$ as in [OpenAI, *The Poisson–Dirichlet Law for Prime Predecessors*, §6, extraction and exceptional times](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L681-L808). On writing $w=p_s n$ we have $\rho(w)=\rho(n)$ and $\chi(w)=\chi(p_s)\chi(n)$. Thus the small prime polynomial has only gained a bounded coefficient and all the residue splitting is still at the period of $\alpha$. The repeated-prime error, separation of dyads, Fourier tails and mean-square bounds are unchanged. This extraction can be used throughout the time range including zero.

For any required saving the normalized small prime polynomial is bounded by the needed inverse log power off $\exp(O(L^{.9}))$ unit intervals, by the cited factorial estimate. The remaining polynomial has scale $R_0=X^{1+o(1)}$ dominating the time length since the free product of big labels exceeds $p_s$ by more than every fixed log power. Thus its mean square suffices away from those intervals. On the exceptional intervals use the [truncated divisor model](pair-transfer.md#the-free-integer-in-the-mellin-estimate) for the remaining marked weight alone. Its squared error integrated over the whole time range after normalizing is smaller than any negative log power by the mean-square bound. Its coefficients satisfy
$$
          e\le\exp(O(L^{.47})),\qquad \sum_e|A_e|/e\le L^{O(1)} .
$$
For each $e\mid n$ write $n=e m$. The new factor in $m$ is exactly $\rho(m)\chi(m)$ times a bounded periodic restriction of fixed log-power period, up to the constant $\rho(e)\chi(e)$. Its scale $R_0/e$ is $X^{1+o(1)}$ and the frequency with retained twists is at most $X^3$. Equation (2) and the residue version following it give a power saving after normalization, also for smooth dyadic weights by partial summation. The reciprocal coefficient sum and the exceptional interval count preserve this saving. This proves the required energy estimate to every log precision and hence the polynomial assertion (4).

## Adding the characters before removing the weights

First use the fixed smooth cutoff. On units the bracket in (1) expands into at most $L^2$ nonprincipal characters of $\mathcal G$, each with a coefficient $h_\chi(T)$ bounded by one. The test of $(R,v_\circ)$ instead expands with coefficients $g_\chi(v_\circ)$ of the same bound. In either case we may treat a single term with factors $g_\chi(v_\circ)$ and $h_\chi(T)$ separately bounded by one. Nonunits cost $o(X/L)$ even without sieving by counting multiples of the selected primes on either endpoint.

Insert both coins. The loss on the original bounded bracket is $o(XV(X)^2V(Z))$ since each coin loss has that bound by [the same upper sieve](third-centers.md#the-sharp-cutoff-and-the-joint-laws). For the pair groups use the proof with their two kinds and $O(\log L)$ groups, retaining $Z\le Y<X^{.01}$ in the upper sieve.

Apply [the stronger centered estimate (2)](third-profiles.md#the-stronger-centered-estimate) with the third coin and with $m=1$, term by term. The product of opposite characters is invariant under the shared primes and has modulus at most one, which is all the proof there needs. Use the full clean endpoints, $g_\chi$ and the progression. The other coin $\Omega_2$ may be placed inside the revealed record because all pair group primes are at most $\exp(L^{.46})<Y$. Include the two third-site cutoffs and $h_\chi$ in the test. Truncating $T$ to indicators costs $O(X/B)$ per term by counting squares, and the fixed smooth cutoff is allowed by partial summation of the interval estimate. The latter estimate holds on any subinterval by changing the interval in the physical multiplier. Thus up to $O(XL^{-4})$ per term we have replaced $\rho_Z(u)h_\chi(T)$ by
$$
                \rho_B(u)\frac{V(Z)}{V(B)}\,\overline h_\chi ,
$$
where $\overline h_\chi$ is its coefficient mean under the independent indicator version of $\mu_Z$ in the conditional profile theorem. Here $\rho_B$ remains exact. The third coin can be removed from the **sum** after this replacement. On units the recombined expression apart from the common factor $V(Z)/V(B)$ is the corresponding bracket averaged over that same independent law, hence bounded by two. On nonunits all its terms vanish. Apply coin removal at $B$.

It remains to bound this recombined sum with the pair coin. Take upper and lower sieve polynomials $U_b,L_b$ for $\rho_B$ at level $B^s$ with $s$ sufficiently large and fixed as in [the pair theorem](pair-asymptotic.md#approximating-the-clean-test). Replace $\rho_B$ by $U_b$. Since the recombined multiplier is bounded by two, the cost before the common survival ratio is at most
$$
    2\sum_t \rho(w)\rho(v)(U_b-L_b)(u)
                  \ll (e^{-c_0s}+o_X(1)) X V(X)^2 V(B)              \tag{5}
$$
for some $c_0>0$. For (5) retain the exact two endpoint sieves through $B$ and insert a nonnegative upper sieve of level $X^{1/3}$ on them jointly above $B$ through $X^{.01}$. This supplies a factor $\ll V(X)^2/V(B)^2$ on disjoint prime support. For the remaining primes through $B$, use the [calculation (6)](pair-asymptotic.md#the-short-sieve-error) with $U_b-L_b$ at density $1/(p-2)$. It gives $\ll e^{-c_0s}V(B)^3$. More explicitly, the two endpoint sieves through $B$ can be evaluated by Bonferroni through $\lfloor L^{.1}\rfloor$ hits, using the next moment against the absolute coefficients. Those coefficients have polynomial-log reciprocal cost, the moment saves every log power and the summed moduli stay within $X^{1/3+o(1)}$. This proves (5). Now (4) applies to $U_b$ for each of the at most $L^2$ terms, with arbitrarily strong fixed saving after $s$ is fixed. Multiply back by $V(Z)/V(B)$ and then let $s\to\infty$. This proves cancellation in units $XV(X)^2 V(Z)$.

Approximate the sharp interval from the interior. Strips of fixed relative length $\delta>0$ cost $O(\delta X V(X)^2 V(Z))$ by an upper sieve through $X^{.01}$ at both clean sites and through $Z$ at the third. Let $\delta\to0$ and divide by the [third-sieve asymptotic](third-centers.md#two-clean-sites-with-a-larger-third-sieve). This proves (1) and the second variant. The two conditional conclusions follow by total variation duality. ∎
