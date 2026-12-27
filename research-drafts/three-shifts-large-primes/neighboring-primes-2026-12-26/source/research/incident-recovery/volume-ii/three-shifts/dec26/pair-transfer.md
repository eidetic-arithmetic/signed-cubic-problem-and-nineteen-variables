# Inert divisor tests to level one at a neighboring site

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Application to the clean pair and a third sieve](pair-asymptotic.md) · [Earlier level $.53$](full-pascadi.md#a-trilinear-comparison) · [Finite checks](check_pair_transfer.py)

The new comparison can read arbitrary weights on inert divisors of one integer up to $X^{1-\epsilon}$ against a full clean test on its neighbor. It uses a weight between zero and one which can be removed on the populations needed for the application. A third divisor of logarithmic size is permitted. The proof chooses dilation primes preserving the clean conditions and the progression, writes the third-site test using opposite character twists, and uses the length of the free integer left over after taking a long divisor.

Use $L=\log X$, $T=\exp(L^{.1})$ and $I,S$ the inert and completely split primes outside 6 in $\mathbb Q(\sqrt[3]2)$. Put $\rho_R(n)=\mathbf1_{p\nmid n\ (p\in I,\ p\le R)}$ and $\rho=\rho_\infty$. All estimates below are for $X\to\infty$.

## The comparison

Choose candidate groups from primes in $S$ congruent to $1\bmod108$. Each group is the intersection of this set with an interval $[\exp(u),\exp(2u))$. Take disjoint groups filling the two ranges
$$
   L^{.27}\le u<2u\le L^{.36},\qquad
   L^{.39}\le u<2u\le L^{.46}
$$
by successive doubling from the left endpoint, omitting the last incomplete piece. Each kind has $\asymp\log L$ groups, called small and big. Their masses $V_g=\sum_{p\in g}1/p$ are bounded above and below by positive absolute constants by the prime theorem for the fixed splitting field with $\zeta_{108}$ adjoined. For a group $g$ put
$$
    \omega_g(n)=\#\{p\in g:p\mid n\},\qquad
    W_g(n)=2^{1-\omega_g(n)}\omega_g(n)/V_g .
$$
Fix $c_0>0$ small enough that $c_0 W_g(w)W_g(v)\le1$ always. Independently for each group toss a coin of this success probability at the pair $(w,v)$. Write $\Omega(w,v)$ for the probability of at least $c_1\log L$ successes of each kind. The sufficiently small absolute constant $c_1>0$ is specified by the argument [below](#the-cost-of-the-coins).

**Theorem.** Fix $0<\epsilon<1$, $A,C>0$, $k\in\{-2,-1,1,2\}$ and a smooth function $\Psi$ compactly supported in $(0,\infty)$. Let $c_d$ satisfy $|c_d|\le\tau(d)^C$ with $d\le X^{1-\epsilon}$ supported on primes of $I$ above $T$, allowing $d=1$. Write
$$
 F(w)=\rho_T(w)\sum_d c_d\left(\mathbf1_{d\mid w}-\frac1d\right).
$$
Suppose $G(pv)=G(v)$ for every candidate prime $p$, and $|G(v)|\le L^C\tau(v)^C$. For any Dirichlet character $\chi$ modulo $b\le L^C$,
$$
 \sum_{w}\Psi(w/X)\Omega(w,w+k) F(w)G(w+k)
                   \chi(w)\overline{\chi(w+k)}\ll_{A,C,\epsilon,\Psi} XL^{-A}.       \tag{1}
$$
The sum uses positive arguments. The functions may vary with $X$. In particular $G$ may include $\rho(w+k)$, a prescribed class of $w+k$ modulo 108, and an arbitrary bounded test of all prime powers outside the groups.

For $c,k,c-k$ nonzero of absolute value at most two, (1) holds with the character pair replaced by any polynomial
$$
           B(w+c)=\sum_{b\mid w+c,\ b\le L^C}\lambda_b,\qquad
           (b,6)=1\ \text{on the support},\qquad |\lambda_b|\le L^C .                 \tag{2}
$$
Indeed $b\mid w+c$ forces both $w,w+k$ to be units modulo $b$, and on units is equivalent to $w/(w+k)\equiv c/(c-k)\pmod b$. Character expansion costs one in absolute coefficient sum per modulus. Increase $A$ in (1).

### Source results and the choice of primes

We use the following proofs of OpenAI at revision `25d68c07`.

* [Weighted Dilation Graphs, Smooth Shifted Primes, and Totient Fibers, §3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/02-transference.tex#L18-L208) (S), in particular [the endpoint pairing](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/02-transference.tex#L1260-L1285). This theorem permits arbitrary prime subsets in the indicated ranges with the stated mass bounds.
* [S, §4, ideal kernels](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/03-ideal-kernels.tex#L176-L438). We give the change needed for the prime subsets here.
* [The Poisson–Dirichlet Law for Prime Predecessors, §6](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex) (P), especially the [graph contracts and removal of shared labels](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L99-L377), the [local energy estimate](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L379-L561), and the [phase estimate on progressions](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/09-long-prime-appendix.tex#L244-L276). We use the [coin expansion of P, §7](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/07-extraction.tex#L516-L538).

In S, §4 the big groups are full prime intervals. Here the selected primes split completely in
$$
                    E=\mathbb Q(\sqrt[3]2,\zeta_{108}).
$$
Its maximal abelian subfield is $\mathbb Q(\zeta_{108})$. Indeed the degree-three extension over this subfield has group $C_3$, inverted by complex conjugation, so this subgroup equals the commutator. In the character frame of S, §4 use **one representative per equivalence class** of primitive characters of conductor at most $Q$ modulo twists factoring through $(\mathbb Z/108)^*$. Equivalently restrict the characters to the subgroup of profinite units equal to $1\bmod108$ and remove duplicates. The frame still has at most $Q^2$ members.

For any two distinct representatives their quotient has mean zero on the Galois subgroup fixing $E$ in the compositum with the needed cyclotomic field. In fact that subgroup projects onto the kernel of restriction to the cyclotomic intersection, and the preceding commutator calculation excludes triviality there. Thus for any $Q\le L^{O(1)}$ and any fixed $N$ the reciprocal sum of this quotient on the selected primes in **any subinterval** of a big group is $O_N(L^{-N})$. To see the uniformity use [OpenAI, Extended Riemann hypothesis for Dedekind zeta functions](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L85-L115) and the effective Chebotarev theorem under ERH (Lagarias–Odlyzko). For the compositum with $\mathbb Q(\zeta_m)$, $m\le Q^2$, the degree and log discriminant are $L^{O(1)}$ by the cyclotomic formula and the fixed field $E$. Even summing the class errors gives $O(x^{1/2}L^{O(1)})$ up to $x$ within the big ranges, which start at $\exp(L^{.39})$. Apply partial summation.

This proves the character-cell bound of S by holding all but one label fixed. On each retained log cell of mass at least $\xi$ the conditional character Gram matrix has ones on the diagonal and off-diagonals $O_N(\xi^{-1}L^{-N})$. Its norm is at most two for the fixed powers $Q,\xi^{-1}$ there. In the rational phase expansion at modulus $r\le Q$, each character on the products is represented exactly by its chosen member, since all these primes are $1\bmod108$ and exceed $Q^2$. Therefore the pointwise character reproduction has precisely the error $O_N(Q^2\xi^{-1}L^{-N})$ of S. The large-denominator bound uses only the product atom bound, from unique factorization and the lower bounds on $V_g$. The remaining [symmetric probe cancellation](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/03-ideal-kernels.tex#L439-L606) uses just the comparison estimate and independent slot laws. This establishes the residual ideal family of P, §6 for the present groups, including the separate factors on the two free label products.

### The physical pairing

Expand the coin probability by its successful sets, then expand each failure factor. As in P, §7 this costs $L^{O(1)}$ terms and coefficients. Each term uses a subset of the groups with at least $c_1\log L$ groups of each kind and supplies
$$
                  \prod_{g\ \mathrm{active}} W_g(w) W_g(w+k).
$$
Apply the graph argument separately to each such choice with one final slot per group, damping $1/2$ and shift $k$. Both cores $F,G$ are invariant under every active prime. The character factors need only be invariant **in product**, since the shared factor $D_R$ in P is a unit modulo $b$ and
$$
       \chi(D_R w)\overline{\chi(D_R w')}=\chi(w)\overline{\chi(w')}.
$$
The physical vectors include these characters individually before stripping. No character of the free displacement is inserted.

Here are the norm and error details for this application. The cores are bounded by fixed divisor powers times fixed log powers. Truncate the magnitude of $F$ at $\exp(\sqrt L)$ for the first physical vector, preserving invariance. This costs less than any logarithmic error by fixed divisor moments, also in any of the stripped sums with a fixed power of $L$ in weights, by Cauchy. The vectors are independent of the chosen lists, with the extra half damping as in P. For each physical list of product $P_*$, the squared norm sum on its multiples in a dyad of size $R$ is $\ll(R/P_*)L^{O_C(1)}$ by invariance and the divisor moment bound. Summing over normalized lists uses the reciprocal weights of total at most one. These norm exponents are independent of the number of probe slots. Thus the order of choice in P applies, first the requested pairing saving after dyadic costs, then the ideal family, then sufficiently many slots. For (1) take the smooth test $x\Psi(x)$ in the harmonic pairing and multiply by $X$.

After removing shared labels, the raw term is the desired marked correlation. Each comparison has shift $kD_A D_B$ with two nonempty free products of big labels. Restrictions on repeated or shared labels have the same negligible costs as in P, §6, since the product measures have atoms $\ll\exp(-L^{.27})$ per prime, $k$ is a unit at these primes, and the endpoint bounds used in restoring restrictions cost fixed log powers in mean square. Restore the full $F$ at this point.

Use the local energy reduction of P, §6. For clarity, after separating the two free log cells the scales satisfy
$$
 H'\ge\exp(2L^{.39}-O(1)),\quad H'\le\exp(O(L^{.46}\log L)),\quad
 R=XH',\quad H=H'/L^{C_6}.
$$
The free-product bilinear multiplier is the one in P at $k\theta$ instead of $\theta$, so the rational major arcs have denominators at most $|k|L^{C_6}$ and widths at most $1/H$. The minor arc and smooth separation estimates are unchanged. The second endpoint needs only its squared norm bound $O(R L^{O(1)})$. By P's local Mellin energy lemma it remains to prove, for every fixed $N$,
$$
 \int_{|v|\le LR/H}\left|R^{-1}\sum_{w}
    \psi(w/R)w^{i(v+\sigma)}\alpha(w) F(w)
                         W_{\mathbf t}^{\mathbf b}(w)\right|^2\,dv
           \ll_N L^{-N}.                                                     \tag{3}
$$
Here $\psi$ is smooth, supported in a fixed positive compact interval, and has fixed log-power derivative bounds. The twist $\sigma$ has fixed log-power size. The bounded periodic factor $\alpha$ combines $\chi$ and the rational additive phase and has period at most a fixed power of $L$. The marked weight is P's normalized list sum, with $t_g$ distinct ordered positions in group $g$, normalization $V_g^{-t_g}$, damping $2^{t_g-\omega_g(w)}$, and one bounded test $\mathbf b$ of the big-group lists. The $t_g$ are bounded and equal one in the small groups. In particular the whole weight is bounded by a fixed power of $L$.

### The free integer in the Mellin estimate

The factor $\rho_T(w) W_{\mathbf t}^{\mathbf b}(w)$ has, on every dyad, a divisor model $\sum_{e\mid w}A_e$ with
$$
          e\le\exp(O(L^{.47})),\qquad
          \sum_e |A_e|/e\le L^{O(1)}
$$
and normalized squared error $O_N(L^{-N})$ for every $N$. This is the [truncation in P, §6](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L563-L636), including the primes of $I$ through $T$ in the additional subset expansion with damping zero. The proof uses a cutoff of $\lfloor L^{.01}\rfloor$ additional primes and the fact that the sum of reciprocals in the whole expansion is $O(\log L)$. The same error holds in every fixed moment by increasing the constant in the exponential moment of the hit count. Consequently multiplying by the centered divisor polynomial still permits arbitrary log saving in normalized squared error, by Cauchy and fixed divisor moments. Every $e$ is coprime to every $d$ in $F$.

For $|v|\le L^{C'}$ with any fixed $C'$ insert this model. The term for $ed\mid w$ has continuous main term equal to $1/d$ times that for $e\mid w$. Indeed multiplication by $d$ permutes classes modulo the period of $\alpha$, since $d$ is supported above $T$. This remains true when $e$ shares primes with that period. The normalized sum-integral errors cost $R^{-1} L^{O(1)}$ per $(e,d)$ by total variation, hence $X^{-\epsilon+o(1)}$ in all since $\sum|c_d|\le X^{1-\epsilon} L^{O(1)}$. The centering cancels the main terms. This proves (3) on these times.

At higher times follow [P, §6, extraction and exceptional intervals](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L681-L808). Extract a small-group mark $p\asymp P$ where $L^{.27}\ll\log P\le L^{.36}$. The factor $F$ is unchanged on deleting it. A repeated mark contributes negligible normalized squared coefficient error by the exponential rarity of its square and fixed divisor moments. Split the two factors into classes modulo the period of $\alpha$ and separate the product height smoothly as in P. After fixed log-power costs and discarding Fourier tails, we have a normalized prime polynomial times a normalized residual polynomial at scale $R_0\asymp R/P$, with fixed log-power twists. The residual coefficient is the same $F$ times the mark weight with one fewer small slot and a residue restriction. All coefficient squared norms before normalization are bounded by their lengths times fixed powers of $L$, including for collapsed products by divisor moments.

Outside at most $\exp(O(L^{.9}))$ unit intervals the small polynomial has modulus at most $L^{-A_s}$ for any chosen fixed $A_s$, by the factorial moment argument of P (only bounded prime coefficients are needed). Since $R_0/(LR/H)\gg H/(LP)\to\infty$, the ordinary Dirichlet mean square for the residual factor handles these times. On the exceptional intervals apply the divisor model just proved to the residual sequence. Its error is negligible by the same mean square on the full time interval before restriction. Every term is now a progression of free integers at scale
$$
                    R_0/(ed)\ge X^{\epsilon-o(1)}
$$
or at $R_0/e$ in the subtracted term. A residue restriction after division gives either no class or one class modulo a divisor of the old period. The sum of absolute normalized coefficients costs only $L^{O(1)}$, by the reciprocal bounds for $e,d$.

Thus [the constant-term estimate of P, §6](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/06-correlations.tex#L877-L925) applies to **both** terms. Explicitly, between $L^{C'}$ and $\exp(L/(\log L)^2)$ the normalized residual sum is $O(L^{O(1)}(|v|^{-1}+X^{-\epsilon/2}))$ by the logarithmic phase integral, with variation error bounded by $(1+|v|)X^{-\epsilon+o(1)}$ times fixed log powers. Enlarge $C'$ beyond all the retained twists and integrate the square. Above this range the progression phase lemma of P applies since the free length exceeds $\exp(L/(\log L)^2)$, is below $2X^5$, and the twisted frequency lies between $\exp(L/(2(\log L)^2))$ and $4X^3$. The bound $L^{O(1)}\exp(-L/(\log L)^{O(1)})$ suffices even after summing all exceptional intervals. This proves (3). Taking its precision after the fixed graph and expansion costs proves (1). ∎

## The cost of the coins

For $w=t-i$, $v=t-j=w+k$ at distinct sites, the following two assertions suffice to remove the weight. In the independent residue model at all candidate primes,
$$
                     \mathbb E(1-\Omega(w,v))=o(1).                           \tag{4}
$$
In fact each prime in a group is assigned to the first or second integer with probability $1/p$ each, disjointly. The probability of exactly one hit at each endpoint in a group is bounded below absolutely, by summing over the two distinct primes and using the bounds on $V_g$. Hence unconditional success probabilities are bounded below and successes are independent between groups. Take $c_1$ smaller than half the resulting lower bound for the expected number of successes of either kind divided by $\log L$. Chebyshev proves (4).

On the integers of a fixed dyadic interval of size $X$, the product $a$ of all distinct candidate primes hitting either endpoint exceeds $X^{.01}$ on $O_A(XL^{-A})$ parameters for every $A$. Indeed at least $L^{.5}$ primes would have to occur. The factorial moment of order $m=\lfloor L^{.1}\rfloor$ counts ordered tuples, and the product of any such tuple is at most $\exp(L^{.56})$. Elementary CRT gives an upper bound $O(X(C\log L)^m)$ for the summed moment by adding the $2^m$ assignments. Divide by $(L^{.5}-m)^m$.

For each prescribed pair of hit sets with $a\le X^{.01}$, impose their divisibilities. Sieve out both remaining hit classes at all other candidate primes. One can simultaneously exclude all inert primes through $X^{.01}$ on the pair and through $L^D$ at the third site, for any fixed $D>0$. On $t\equiv3\bmod108$ each inert prime has two or three distinct roots and is coprime to the candidates. An upper sieve of bounded dimension at level $X^{1/3}$ gives at most
$$
              \ll X V(X)^2 V(L^D)\,
              \frac1a\prod_{p\ \mathrm{candidate},\ p\nmid a}(1-2/p),
       \qquad V(x)=\prod_{p\in I,\ p\le x}(1-1/p).
$$
Here all products in $V$ are over inert primes. The rounding errors per prescription save a power compared with $X/a$ and the survival products. The last two factors are exactly the independent probability of those hit sets. Summing with $1-\Omega$ and using (4) proves a loss $o(X V(X)^2 V(L^D))$ on this population.

We will also use (4) on shorter sieves with divisor polynomials. In that case truncate the exclusions at the other candidate primes after $\lfloor L^{.1}\rfloor$ terms of inclusion-exclusion. The error in the independent model is smaller than every negative log power, even relative to the exact survival, by the factorial denominator and total reciprocal cost $O(\log L)$. The resulting moduli apart from $a$ are $\le\exp(O(L^{.56}))$. Thus CRT gives the same independent probabilities to arbitrary log precision against any disjoint small-prime sieve of subpower level with subpower absolute coefficient sum and polynomial-log reciprocal cost. To bound errors for signed weights here, use the next binomial moment against the absolute coefficients of that sieve. There are at most $X^{.01+o(1)}$ prescribed pairs with $a\le X^{.01}$. For the omitted pairs the independent model has the same factorial bound as the integers. On the integers Cauchy and a fixed divisor moment also allow the omitted set to be discarded against divisor-power bounded weights.
