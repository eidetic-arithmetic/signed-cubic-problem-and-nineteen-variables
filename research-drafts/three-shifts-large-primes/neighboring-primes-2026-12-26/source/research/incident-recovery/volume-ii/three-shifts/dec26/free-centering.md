# A joint local law after fixing all but one factor

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Free integer factors](free-factors.md#the-sums) · [The two long tests](two-power-tails.md#statement) · [Checks](check_free_centering.py)

All small prime hits on both neighbors can be resampled jointly, retaining the hits at the given site. One can also prescribe a moving residue outside those primes, summed over moduli almost as large as the guaranteed length of the free factor. This works on individual summands with arbitrary bounded weights on the other factors. After summing these factors, a relative estimate at the sparse masks allows **all three sites to be centered simultaneously**.

## Local law with an outside congruence

Use $X<t\le2X$, $t\equiv3\bmod108$, $L=\log X$, $D=X/108$, $n_i=(t-i)/(3-i)$. Take any one [sum (2)](free-factors.md#the-sums) at site $i$ and choose any of its free factors $g$, with $g>X^d$ on the support, $0<d<1$. Write $n_i=M g$, with $\boldsymbol m$ the tuple of all the remaining factors including $h$, and $M$ their product. Denote the individual complex summand by $W(\boldsymbol m,g)$.

Let $\mathcal P$ be any subset of the primes $3<p\le Y$ with $\log Y\log L=o(L)$. Write $\mathcal H$ for the vector indicating at each such prime which of the three sites is hit, or none. At most one can be hit. Construct $\mathcal H^{(i)}$ from the actual hits at $i$ as follows.

* Keep every hit at $i$.
* At each other prime select either neighbor with probability $1/(p-1)$ each and select neither with the remaining probability, independently across primes.

For fixed $0<\epsilon<d$, let $q\le X^{d-\epsilon}$ have all prime divisors above $\max(3,Y)$. Include $q=1$. Choose any unit residue $a_q$ modulo $q$ and tests $|H_q(\boldsymbol m,\mathcal H)|\le1$. They can all vary with $X$. With sums over $t$ and its indicated factorizations, set
$$
\begin{aligned}
 S_q &=\sum_{t,\boldsymbol m,g} W(\boldsymbol m,g)
             \mathbf1_{n_i\equiv a_q\bmod q} H_q(\boldsymbol m,\mathcal H),\\
 T_q &=\frac1{\varphi(q)}
        \sum_{t,\boldsymbol m,g} W(\boldsymbol m,g)
             \mathbf1_{(n_i,q)=1}\,\mathbb E H_q(\boldsymbol m,\mathcal H^{(i)}).
\end{aligned}
$$
**Theorem 1.** For every fixed $A,B>0$,
$$
                   \sum_q\tau(q)^B|S_q-T_q|\ll_{A,B} X L^{-A}.     \tag{1}
$$
Constants may also depend on the fixed free sum and $\epsilon$. With no profile dependence the error is $O(X^{1-\epsilon+o(1)})$. In particular (1) allows the assignment of each prime power exactly dividing $q$ to a neighbor required to vanish modulo that power. The two shifts yield unit classes for $n_i$ and the number of assignments is absorbed by increasing $B$.

**Proof.** Freeze $\boldsymbol m$. We may suppose $(M,108q)=1$ since otherwise both terms vanish. The progression condition is a single unit class for $g$ modulo $Q_i=108/(3-i)$ and fixes $\lambda(g)$. After removing the other factors, the weight on $g$ has bounded supremum and variation, uniformly in $M$, by the smooth function of $\log g/L$ and the interval condition. The sum of absolute weights of the fixed tuples is $O(X^{1-d+o(1)})$ by $M\le2X^{1-d}$ and the divisor bound. The integral lengths weighted by their absolute coefficients sum to $O(X L^C)$ for some fixed $C$, by the harmonic sum of a fixed divisor power.

At $p\mid M$ the hit at $i$ is forced. Omit these primes. At every other $p\in\mathcal P$ the three hits correspond to three distinct classes of $g$, one zero. A uniform residue of $g$ gives precisely the same distribution of labeled hits as first retaining the zero class flag and then resampling by the rule above. These distributions are independent in the Chinese remainder model, also independent of the residue modulo $q$ and the class modulo $Q_i$.

Consider first a test specifying hits at $k$ distinct remaining primes and ignoring all other hits. In $S_q$ there is one class for each specified hit. In $T_q$ one uses zero for its own hit and the nonzero classes with weight $1/(p-1)$ for either other hit. The $\varphi(q)$ unit classes in $T_q$ have weights $1/\varphi(q)$. Thus the two integral main terms agree, and counting with bounded variation costs $O(1)$ per tuple and prescription on either side after removing the fixed coefficient. The same calculation applies to the absolute weight.

Take $K=\lceil C_1\log L\rceil$ with $C_1$ sufficiently large depending on the requested savings. Expand any function of the hit set by inclusion and exclusion from the empty set, keeping only subsets of size at most $K$. The coefficient on a labeled subset of size $k$ is at most $2^k$. There are at most $X^{o(1)}$ prescriptions even with these factors, since $K\log Y=o(L)$. Thus all the rounding costs so far, including summation over $q$, are $O(X^{1-\epsilon+o(1)})$.

For a realized set of $r$ hits the error is zero if $r\le K$ and otherwise is at most
$$
                   1+\sum_{k=0}^K 2^k\binom rk
                           \le (1+3^K)\binom rK .
$$
Apply the absolute weight calculation to this last factorial moment, including expectation in the resampled model. Apart from the same rounding costs the total error is at most a constant times
$$
 XL^C\sum_q\frac{\tau(q)^B}q\,
       (1+3^K)\frac{(3\sum_{p\le Y}1/p)^K}{K!}.
$$
The harmonic divisor sum costs a fixed log power. Mertens and the choice of $C_1$ give (1). The empty prescription alone proves the power estimate. $\square$

## A relative law on two sparse neighbors

From now on take $\mathcal P$ to be the inert primes $I$ outside six of $\mathbb Q(\sqrt[3]2)$ through $Y$. Write $\rho_Z$ for their avoidance up to $Z$, $\rho$ for complete avoidance and
$$
 V(Z)=\prod_{p\in I,\ p\le Z}(1-1/p),\qquad
 \mathfrak S=\prod_{p\in I}\frac{1-3/p}{(1-1/p)^3},\qquad
 \overline F=X^{-1}\sum_{X<n\le2X}F(n).
$$
Let $\mathcal H_*$ have no hits at $i$ and use the independent probabilities $1/(p-1)$ for each neighbor. For $3\le Z_j,Z_m\le Y$ let $E$ be the event that the two neighbors $j,m$ avoid hits through $Z_j,Z_m$ respectively. Put
$$
 v(E)=\prod_{p\in\mathcal P}\left(1-
      \frac{\mathbf1_{p\le Z_j}+\mathbf1_{p\le Z_m}}{p-1}\right).
$$

**Theorem 2.** Uniformly for $|H|\le1$ on all three hit lists and for both cutoffs,
$$
 \sum_t F(n_i)\mathbf1_E H(\mathcal H)
    =D\,\overline F\,\mathbb E[\mathbf1_E H(\mathcal H_*)]
                      +o\big(XL^{-1/3}v(E)\big).                   \tag{2}
$$
In particular for both cutoffs equal to $Y\to\infty$ and $H=1$,
$$
   \sum_t F(n_i)\rho_Y(n_j)\rho_Y(n_m)
      =D\mathfrak S\,\overline F V(Y)^2+o(X L^{-1/3}V(Y)^2),        \tag{3}
$$
since $(1-2/(p-1))=(1-3/p)/(1-1/p)$.

**Proof.** The ordinary mean is the correct one even though $n_i$ is restricted to a progression on a different interval. More precisely,
$$
               \sum_t F(n_i)=D\overline F+o(XL^{-1/3}).             \tag{4}
$$
Fourier invert the functions $uV_j(u)$ as in the [proof of (13)](free-factors.md#finite-separation-of-the-coefficients). For the moment bound the auxiliary frequencies by a fixed $R$. The resulting multiplicative function $B$ obeys [estimate (19)](free-factors.md#a-necessary-discrepancy-on-the-three-sites) for every $p\le2X$, since $|e^{is u(p)}-1|\le R u(p)$. Write $B=\rho*J$. Then
$$
 |J(p^a)|=|B(p^a)-\rho(p)B(p^{a-1})|
            \ll_R (1+a)^{C_k}\log p/L \qquad(a\ge1,\ p\le2X).
$$
The Euler product gives $\sum_{e\le2X}|J(e)|/e\ll_R1$ and restricting to $(e,6)>1$ gives $O_R(1/L)$. Also [Shiu at modulus one](https://arxiv.org/pdf/1102.1643#page=1) gives $\sum_{e\le z}|J(e)|\ll_R z/L$ for $X^{1/2}\le z\le2X$, since $\sum_{p\le2X}|J(p)|/p\ll_R1$.

Fix $0<\eta<1/4$. Terms $e>X^{1-\eta}$ in either convolution sum cost in absolute mean at most
$$
 X^{-1}\sum_{l\le2X^\eta}\rho(l)\sum_{e\le2X/l}|J(e)|
    \ll_R L^{-1}\sum_{l\le2X^\eta}\rho(l)/l
    \ll_R \eta^{2/3}L^{-1/3}
$$
for large $X$ by [the clean means (3a)–(3b)](../../Arithmetic-Records.tex#L649-L688). For $e\le X^{1-\eta}$ coprime to six the cofactor in the progression runs through a unit class modulo $Q_i$ on an interval at scale $X/((3-i)e)$. The progression count of $\rho$ is $1/108$ times the ordinary count on $(X/e,2X/e]$ up to $o_\eta(XL^{-1/3}/e)$. Use (3a) in the progression and the same Selberg–Delange calculation with modulus one for the ordinary interval. This is uniform since $X/e\ge X^\eta$ and a fixed dilation changes $V$ by a ratio tending to one. The $e$ sharing a factor with six occur only in the ordinary sum and cost $O_R(1/L)$ in absolute mean by the harmonic estimate. Sum, take $X$ to infinity and then $\eta$ to zero. Removing the Fourier box by the polynomial bounds in (13) and rapid decay proves (4).

The probability of $E$ can increase on an exceptional input with an inert divisor. Put $U(n)=\prod_{p\in\mathcal P,\ p\mid n}(1-2/(p-1))^{-1}$. We claim
$$
  \sum_t |F(n_i)| U(n_i)\mathbf1_{\rho_Y(n_i)=0}=o(XL^{-1/3}).       \tag{5}
$$
In the same Fourier box, at every positive power of $p\in\mathcal P$ multiply the absolute local coefficient of $B$ by $U(p)L/\log Y$. It remains polynomial in the exponent uniformly in $X,Y$ by the bound for $B(p^a)-\rho(p)^a$ and $\rho(p)=0$. The new first coefficients on these primes cost $O_R(1)$ in the prime harmonic sum by $\sum_{p\le Y}(\log p)/p\ll\log Y$. Thus [the multiplicative upper bound (4)](free-factors.md#the-upper-bound-for-absolute-errors) bounds (5) inside the box by $O_R(XL^{-1/3}(\log Y)/L)$, since at least one coefficient was inflated. For the tail retain only $U(p)=1+O(1/p)$ without inflation. This changes the prime cost by $O_k(1)$ uniformly in the frequencies, so the same Fourier tail estimate applies. This proves (5).

Apply (1) at $q=1$ with the test $\mathbf1_EH$. Its expectation after resampling agrees with the starred expectation if $\rho_Y(n_i)=1$. Otherwise the difference is bounded by $2v(E)U(n_i)$ by removing the factors at its own hits from $v(E)$. As this expectation depends only on $n_i$, the factorization sum recombines to $F(n_i)$ before we take absolute values. Equations (4) and (5) now give (2), since $v(E)\gg V(Y)^2\gg L^{-2/3}$. $\square$

## All three subtractions at once

Take $Y=X^{\exp(-C\sqrt{\log L})}$ as in the [third sieve](third-centers.md#two-clean-sites-with-a-larger-third-sieve). At each site take a fixed free sum $F_i$ and write
$$
       B_i=F_i-\frac{\overline F_i}{V(Y)}\rho_Y .
$$
**Theorem 3.** For every nonempty subset $J\subseteq\{0,1,2\}$,
$$
 \sum_t\prod_{i\in J}B_i(n_i)\prod_{i\notin J}F_i(n_i)
   =\sum_t\prod_i F_i(n_i)-D\mathfrak S\prod_i\overline F_i
                          +o(X/L).                                  \tag{6}
$$
In particular **the same three fixed sums on the same sequence** in [the failure theorem](free-factors.md#a-necessary-discrepancy-on-the-three-sites) give a sum of absolute magnitude $\gg X/L$ under all seven centerings. Their number, separation and order of free factors may be prescribed as there.

**Proof.** Expand the product. With one $\rho_Y$ use [(18)](free-factors.md#a-necessary-discrepancy-on-the-three-sites), with two use (3), and with three count the three excluded roots directly. The latter count is $D\prod_{p\in\mathcal P}(1-3/p)+O_A(XL^{-A})$ by the same factorial truncation as in (1). In every nonempty replacement, after including the mean multipliers but before its sign, the result is $D\mathfrak S\prod_i\overline F_i+o(X/L)$, since $|\overline F_i|\ll L^{-1/3}$. The signs of these terms sum to $-1$. $\square$

The local law keeps the entire cofactor tuple at a single site. After retaining the *other two* free sums too, their residual coefficients can change at primes larger than $Y$ when $g$ moves. Neither (1) nor (2) permits putting those coefficients into the test. One precise next question is whether the simultaneous subtraction in (6) makes the remaining correlation $o(X/L)$ for one order of the slots.
