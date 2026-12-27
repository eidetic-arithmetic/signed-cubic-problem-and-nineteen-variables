# A sign on the split primes at a logarithmic modulus

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Alternating paths](free-paths.md#the-moment) · [The larger characters on individual primes](path-characters.md#the-joint-sign-law) · [Checks](check_path_split_signs.py)

For the growing path criterion we can use **one quadratic character of logarithmic conductor**, applied only to the completely split part above the free factors. Center at its own ordinary mean on the chosen population. Every tested position uses the same sign. The selection of the population above the small sieve needs just the products of primes **one modulo three**, without any splitting distinction. No inert test above the small sieve is used in selecting the paths or centering the signs.

The change is to choose the population **before** taking the long power. Averaging a single row over the character costs only a power of the logarithm. That accuracy would be insufficient for the growing moment itself.

## The population and the sign

Take the [rows and single range (5)](free-paths.md#the-moment) with $s=\lfloor L^{1/4}\rfloor$, $L=\log X$, $Z=X^\zeta$ and $U=X^{\sigma/(2s)}$, where $0<\sigma<\zeta/10$. Thus $U$ is the largest allowed length of the changing factor. Use $\mathcal P$ for that original population of rows $X<t\le 2X$, $t\equiv3\bmod108$, $n_i=(t-i)/(3-i)$, $i=0,1,2$. In particular all three $n_i$ avoid inert primes through $Z$. For the cubic field $\mathbb Q(\sqrt[3]2)$ let $I,S$ denote the inert and completely split primes outside six. Set
$$
 P(n)=\prod_{\substack{p>U\\p\equiv1\ (3)}}p^{v_p(n)},\qquad
 T(n)=\prod_{\substack{p>U\\p\in S}}p^{v_p(n)},\qquad
 D(n)=\prod_{p\in I}p^{v_p(n)} .
$$
Then $P(n_i)=T(n_i)D(n_i)$ on $\mathcal P$. Only in the proof will we use $D$. Denote $R_i=\mathbf1_{D(n_i)=1}$ and $m_J=\mathbb E_{\mathcal P}\prod_{i\in J}R_i$ for any subset of the three sites. All $m_J$ for $|J|\le2$ are bounded below by a positive constant by [the one-row input](free-paths.md#the-one-row-input), applied to all pairs with the same profile event.

Fix $B_0>4$. For primes $L^{B_0}\le q\le 2L^{B_0}$ write $\chi_q$ for the quadratic character modulo $q$. Put
$$
         W_i=\chi_q(P(n_i)),\qquad Y_i=\chi_q(T(n_i)).
$$
These are signs since $q<U$. For $\tau\in\{\pm1\}^3$ let $\mathcal P_{q,\tau}$ be the population satisfying $W_i=\tau_i$ at all three sites.

**Theorem 1.** For all but a proportion $o(1)$ of the primes $q$, simultaneously for every $\tau$ and every $J$,
$$
 \begin{aligned}
  \Pr_{\mathcal P}(\mathcal P_{q,\tau})&=1/8+o(1),\\
  \mathbb E_{\mathcal P_{q,\tau}}\prod_{i\in J}Y_i
                    &=m_J\prod_{i\in J}\tau_i+o(1).
 \end{aligned}                                                       \tag{1}
$$
The assertions include $J=\{0,1,2\}$ without any assumption about the triple count. Thus under failure every sign pattern gives a vanishing third product mean alongside nonvanishing first and second product means. Conversely a lower bound on the mean of $Y_0Y_1Y_2$ on the all-positive population, for a positive proportion of these moduli, would suffice for the strict lower bound.

### A source of fresh signs inside the sieve

For nonempty $K\subseteq\{0,1,2\}$ and arbitrary $J$, consider the integer
$$
             d_{J,K}=\prod_{i\in J}D(n_i)\prod_{i\in K}P(n_i).
$$
With probability $1-o(1)$ on $\mathcal P$ this is a nonsquare. Indeed at any specified site of $K$ the probability that **all** split primes in $(U,Z]$ have even valuations is
$$
                \ll_\zeta (\log U/\log Z)^{1/6}=o(1).              \tag{2}
$$
Apply [the multiplicative bound (4)](free-factors.md#the-upper-bound-for-absolute-errors) with all three small inert sieves, also excluding odd valuations at that site in the indicated split band. The first prime coefficients pay $\sum_{U<p\le Z,\,p\in S}1/p$, and $\#\mathcal P\gg X/L$. Any prime left with odd valuation occurs in no other site since it exceeds two. At its own site it cannot be in $D$.

When $K$ is empty, $d_{J,K}=1$ precisely on the clean event for $J$. The probability of a larger square is $O(L/Z)$, since this requires a prime square above $Z$ at a site, counted by multiples. For two independent rows, the probability that they share **any** prime above $U$ is $O(L^2/U)$ by summing the squared individual upper bounds $O(L/p)$ through $2X$. Consequently, off an event of probability $o(1)$, the product of the two copies of $d_{J,K}$ is nonsquare whenever both are greater than one.

For any nonsquare $d\le (2X)^{12}$ with primes above $U$, the [quadratic character estimate (2)](path-characters.md#quadratic-cancellation) gives
$$
                  |\mathbb E_q\chi_q(d)|
                       \ll L^{2-B_0/2}\log L=o(1).
$$
This is the Dirichlet GRH prime sum from [OpenAI, Corollary 1.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L85-L119) at a shorter conductor range. Expanding the square over two rows proves
$$
     \mathbb E_q\left|\mathbb E_{\mathcal P}
           \mathbf1_{d_{J,K}>1}\chi_q(d_{J,K})\right|^2=o(1).
$$
There are only finitely many choices of $J,K$. Thus for most $q$, the expectation of $\chi_q(d_{J,K})$ is $m_J+o(1)$ for $K$ empty and $o(1)$ otherwise. Expand $\prod_i\big((1+\tau_i W_i)/2\big)$ as a product of the three individual indicators, and use $Y_i=W_i\chi_q(D(n_i))$. The unique term with $K$ empty in the product with $\prod_{i\in J}Y_i$ has scalar $2^{-3}\prod_{i\in J}\tau_i$. This proves (1). $\square$

## The growing signed moment

Fix distinct sites $A,B,C$. In the population $\mathcal P_{q,\tau}$ use the very same change of factor as in [equation (1) of the path theorem](free-paths.md#rows-and-a-change-of-factor), requiring the new row also to belong to $\mathcal P_{q,\tau}$. The three additional conditions use just the ordinary signs $W_i$. Let $\gamma_{q,\tau}=\mathbb E_{\mathcal P_{q,\tau}}Y_C$, and write
$$
           H(t)=\tfrac12(Y_C(t)-\gamma_{q,\tau}).
$$
Take $2r$ rows, starting uniformly and changing at $B,A,B,\ldots,B$ in order. Use the moment
$$
        V_r(q,\tau)=
          \mathbb E\left[Y_A(t_0)\,Y_A(t_{2r-1})
                               \prod_{j=0}^{2r-1} H(t_j)\right].    \tag{3}
$$

**Theorem 2.** If the strict lower bound fails along a sequence, there is a fixed $\delta>0$ such that along that sequence, for all but a proportion $o(1)$ of the primes $q$ in the logarithmic interval,
$$
        V_r(q,\tau)\ge\delta^{2r}
             \qquad(\tau\in\{\pm1\}^3,\quad 1\le r\le s).           \tag{4}
$$
The same conclusion holds after the [path deletions](free-paths.md#which-changes-can-repeat-a-prime) in the new population, with a smaller fixed $\delta$. In particular all prime divisors above $\exp(O(s))$ are pairwise disjoint among the $2r+2$ tested integers. For each good modulus and pattern the number of contributing pairs of ends at $r=s$ is at least $X^{1+\lambda\sigma-o(1)}$ as in the path theorem.

**Proof.** On the new population each change at a pivot $i$ preserves $Y_i$ exactly because no prime above $U$ moves there. From (1) the one-row expectation is
$$
           \mathbb E_{\mathcal P_{q,\tau}}Y_A Y_B H
           =\tfrac12\tau_A\tau_B\tau_C
                 (m_{\{A,B,C\}}-m_{\{A,B\}}m_{\{C\}})+o(1).
$$
The first mass is $o(1)$ under failure, by $\#\mathcal P\gg X/L$. The product of the other two is bounded below by a fixed positive constant. Both endpoint functions have norm one. Apply [the positive square root argument (8)](free-paths.md#positive-averages-and-open-paths) with these $Y_A,Y_B,H$. Its only requirements are stationarity, the two pivot invariances and the indicated norm bounds. This proves (4).

For clarity, the deletion estimates do not require the row population to be specified entirely by small divisibilities. The conditional draw uses the reciprocal of the number of available divisors at a new row, independently of how its eligibility is decided. Its unnormalized weight is still at most one, every original choice of departing factor has at least the old row as a return option, and the population has size $\gg X/L$ by (1). Thus the discarded fiber estimate, the one-residue bound and the small-part bound in the cited proof all apply uniformly. The affine recovery and end count use only those deletions and the same band lengths. $\square$

The character here uses the split part alone above $U$, and its conductor is smaller than the primes allowed to repeat in the path argument. Formula (1) is a one-row estimate. It does not give independence of the split signs along the path after the ordinary positive-prime products have been fixed in sign. Proving $|V_s(q,+)|^{1/(2s)}=o(1)$ on a positive proportion of these logarithmic moduli remains sufficient and open.
