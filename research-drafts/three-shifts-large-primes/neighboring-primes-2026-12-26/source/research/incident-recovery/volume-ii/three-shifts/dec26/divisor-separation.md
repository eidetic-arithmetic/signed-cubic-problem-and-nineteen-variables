# Separation of divisors on two of the three sifted sites

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Three-shift problem](HANDOFF.md) · [Sieve polynomials](pair-asymptotic.md#approximating-the-clean-test) · [Finite checks](check_divisor_separation.py)

Let $X<t\le 2X$, $t\equiv3\bmod108$, $w_i=t-i$ for $i=0,1,2$ and $L=\log X$. Write $I$ for the inert primes of $\mathbb Q(\sqrt[3]2)$ above three and $G$ for the other primes above three. Let $\mathcal A$ consist of rows with no $I$ divisor through $X^\delta$ at any site, for fixed $\delta>0$. In particular every strictly clean row belongs to $\mathcal A$.

## The gap and its consequence for a second row

**Theorem.** Fix $C>0$ and
$$
 0\le\beta<1-\tfrac43\log 2,\qquad
 \lambda=\tfrac43,\quad q=\frac{1-\beta}{\log2},\quad
 \sigma=q\log(q/\lambda)-q+\lambda>0.
$$
For $R$ large, the number of rows of $\mathcal A$ with divisors $a\mid w_i$, $b\mid w_j$ at any two distinct sites satisfying
$$
 M=\min(a,b,X/a,X/b)\ge R,\qquad |\log(a/b)|\le C(\log M)^\beta       \tag{1}
$$
is $\ll_{C,\beta,\delta,\varepsilon}(X/L)(\log R)^{-\sigma+\varepsilon}$ for each $\varepsilon>0$. The conclusion also holds for divisors of the normalized shifts $w_i/(3-i)$.

**Corollary.** Outside an exceptional set of the same order, for *every* other integer $t'$ in the same height interval, put
$$
 m=(w_i,t'-i),\qquad h=(w_j,t'-j),\qquad H=\min(m,h).
$$
If $H\ge R$, then
$$
 m h < X\exp(-C(\log H)^\beta),\qquad
 \frac{|t'-t|}{mh}>\frac{|t'-t|}{X}\exp(C(\log H)^\beta).            \tag{2}
$$
Indeed $(w_i,w_j)=1$ since $t$ is odd and $|i-j|\le2$, so $mh\mid t'-t$ and $mh\le X$. Take $a=w_i/m$ and $b=h$. Then $M\ge H/2$ and $a/b=w_i/(mh)$. Failure of the first inequality gives (1) with threshold $R/2$ and a larger fixed $C$. The same argument works for any divisors $m,h$ of the indicated gcds.

In the two-row change of variables write $w_i=ma$, $t'-i=ma'$, $w_j=ma+k$, $t'-j=ma'+k$. The spacing $|a'-a|/h$ is the left side of the second inequality. With the full gcds it is also the reduced denominator of $a(ma'+k)/(a'-a)$. In fact $(a,a')=1$ and $(ma+k,m)=1$, giving $(ma'+k,a'-a)=h$. Thus, choosing any allowed $\beta>0$, at polynomially large $m,h$ and fixed positive relative displacement the spacing exceeds every power of $\log X$ for almost every initial row on the $X/L$ scale. No hypothesis on the cleanliness of $t'$ enters this conclusion. Small displacement and large spacings remain available.

## A weighted count in a pair of dyadic intervals

We use the [upper block polynomials](pair-asymptotic.md#approximating-the-clean-test) with $s=120$ and even block orders $2\lfloor s(j+1)/12\rfloor$. They apply unchanged to any collection of at most three prohibited classes per prime $p\ge5$. Indeed the independent hit probabilities are at most $3/p$, so each block has bounded total probability and survival bounded below. The factorial bounds there show that the main term is at most a constant times the exact product. The coefficients are bounded by one and the level for primes through $Z$ is at most $Z^s$. On omitting all primes dividing $ab$ the coefficients on $(d,ab)=1$ are unchanged, since the blocks and cutoffs stay fixed.

Take $\kappa=10^{-6}$, $0<\delta_0<\min(\delta,\kappa/s)$, $Z=X^{\delta_0}$ and $D=X^\kappa$. Let $w=w_i$, $w_j=w+k$, $1\le |k|\le2$. For $A B\le4X$ and $\max(A,B)\le X^{.501}$, sum over $A\le a<2A$, $B\le b<2B$, $(a,b)=1$ with weights $\alpha(a)\alpha(b)$ for any $0\le\alpha\le1$. Count $a\mid w$, $b\mid w+k$. Require $w$ to avoid arbitrary fixed sets of $\nu(p)\le3$ residues modulo primes $5\le p\le Z$ with $p\nmid ab$. Dropping the progression after imposing $(a,b)=1$, the weighted count is
$$
 \ll X\sum_{a,b}\frac{\alpha(a)\alpha(b)}{ab}
          \prod_{5\le p\le Z,\ p\nmid ab}(1-\nu(p)/p)+O(X^{.9995}).    \tag{3}
$$
Here and below products with prime indices run over primes. When $AB\le X^{.999}$ the upper polynomial and CRT give the bound directly, with rounding error $O(AB D^{1+o(1)})$ since each index $d$ has at most $3^{\omega(d)}$ residue assignments.

For the remaining intervals use a fixed nonnegative smooth majorant $\Psi(w/X)$ compactly supported in $(1/2,3)$ and at least one on $[.99,2]$. Expand the upper polynomial. For fixed $d\le D$, $(d,ab)=1$ and forbidden residue assignment $r\bmod d$, the variable $n=w/a$ lies in a single class $n_0\bmod db$ with
$$
 \frac{n_0}{db}\equiv -k\frac{\bar a}{db}+(r+k)\frac{\overline{ab}}d
                     \pmod1.                                         \tag{4}
$$
Bars denote inverses modulo the respective denominators. Poisson summation gives the zero term $X\widehat\Psi(0)/(abd)$, which yields the main bound in (3) after recombination. The remaining terms have phase $e(h n_0/(db))$, $e(x)=\exp(2\pi i x)$, with multiplier
$$
 \frac{X}{abd}\widehat\Psi\left(\frac{h X}{abd}\right),\qquad h\ne0.
$$
Truncate at $|h|\le X^{.0001}$ with a negligible error by rapid decay since $abd\le16XD$. The multiplier and its first partial derivatives in $a/A,b/B$, including the mixed derivative, are bounded absolutely for $h\ne0$, again by rapid decay. Split $a,b$ into classes modulo $d$ so the second phase in (4) is constant. Two-variable partial summation reduces to rectangular sums with the first phase alone.

Use [Pascadi, *Sums of Kloosterman fractions and applications*, Corollary 4.9](https://arxiv.org/pdf/2611.34917#page=44) on the variables $a,db$ with zero extension to $N=\lceil X^{.502}\rceil$. The coprimality condition is exactly $(a,db)=1$, the restriction $(b,d)=1$ goes into the second sequence, and the numerator $-kh$ is nonzero. The product of the two sequence norms is at most $N$. The bound for each rectangular sum is therefore
$$
 \ll N^{2+o(1)}\left(N^{-1/12}+|kh|^{1/32}N^{-1/8}
                              +\sqrt{|kh|}/N\right)\ll X^{.963}.
$$
The cost $D^{3+o(1)}X^{.0001}$ of all residue splits, assignments, moduli and frequencies still gives (3).

## Paying for the number of available divisors

If $ab>X$ in (1), replace both divisors by $w_i/a,w_j/b$. The resulting product is at most $4X$, the log ratio changes sign up to $O(1)$, and the new minimum of the two divisors is at least $M/2$. Thus it suffices to consider shells
$$
 u\le\log\min(a,b)<2u,\qquad |\log(a/b)|\ll_C u^\beta,\qquad ab\le4X,
$$
where $u$ runs over powers of two with $u\gg\log R$, $u\ll L$. There are $O_C(u^{1+\beta})$ dyadic pairs of intervals meeting one shell. Enlarge to entire intervals. Their lower endpoints satisfy the conditions of (3) for large $X$ since $\beta<1$. Also $e^u/2\le a,b\le e^{3u}$ for large $u$.

Set $y=\exp(u/(\log u)^3)\le Z$, increasing the lower threshold for $R$ if necessary. Define
$$
 T=\#\{p\in G:p\le y,\ p\mid w_i w_j\}.
$$
The reciprocal densities of $I,G$ are $1/3,2/3$ by the fixed-field prime theorem. In the three-site sieve population the cost of $T\ge m_0=\lceil q\log u\rceil$ is
$$
                     \ll (X/L)u^{-\sigma}.                            \tag{5}
$$
Indeed put $\theta=q/\lambda-1>0$. On this event $\sum_{j=0}^{m_0}\binom{T}{j}\theta^j\ge(1+\theta)^{m_0}$. For each choice of $j$ primes with product $d$ there are $2^j$ assignments to the two sites, with $d\le y^{m_0}=X^{o(1)}$ as $u\to\infty$. For each assignment sieve the three inert roots through $Z$ on the resulting progression. The upper bound is $O(X/(dL))$ by the block polynomial and CRT, since $d$ is coprime to the inert indices. Summing costs
$$
 \ll \frac X L (1+\theta)^{-m_0}
               \exp\left(2\theta\sum_{p\in G,\ p\le y}1/p\right)
 \ll \frac X L u^{\lambda\theta-q\log(1+\theta)},
$$
as asserted.

On the other rows put $z=q/(2\lambda)\in(0,1)$. Majorize the restriction $T<m_0$ by $u^{-q\log z}z^T$. For each pair of coprime divisors take
$$
 \alpha(n)=\mathbf1_{\text{no }I\text{ prime through }y\text{ divides }n}
                z^{\#\{p\in G:p\le y,\ p\mid n\}}.
$$
This pays the factor in $z^T$ from the primes of $ab$. For all other primes, forbid the three inert roots through $Z$, and at each $G$ prime through $y$ independently forbid the two roots of $w_iw_j$ with probability $1-z$. Averaging gives the remaining factor in $z^T$. Dropping the inert conditions at primes of $ab$ above $y$ can only increase the bound.

Apply (3) for each choice of forbidden primes. In the product the omission of the primes dividing $ab$ loses at most
$$
 \prod_{p\mid ab,\ p\ge5}(1-3/p)^{-1}\ll(\log u)^3.
$$
Use Mertens up to $u$ and $\log(ab)\le6u$ above it. Restoring those primes, the average product is
$$
 \prod_{p\in I,\ p\le Z}(1-3/p)
 \prod_{p\in G,\ p\le y}(1-2(1-z)/p)
       \ll L^{-1}u^{-\lambda(1-z)+o(1)}.                               \tag{6}
$$
Independently, the one-variable bound on either interval is
$$
 \sum_{A\le a<2A}\frac{\alpha(a)}a
     \ll u^{-1+(2/3)z+o(1)}.                                          \tag{7}
$$
For (7) forbid residue zero for $I$ through $y$ and independently with probability $1-z$ for $G$ through $y$. Apply the same upper polynomial at level $y^s=A^{o(1)}$ before averaging. The exponent is the negative of $1/3+(2/3)(1-z)$.

Multiplying (6), two copies of (7), the tilt and the number of interval pairs, the resulting exponent of $u$ in units of $X/L$ is
$$
 1+\beta-\lambda(1-z)-2+\lambda z-q\log z+o(1)
    =-\sigma+o(1),
$$
using $2\lambda z=q$ and $1-\beta=q\log 2$. The errors in (3) remain power saving even after all logarithmic costs. Combining with (5) and summing the geometric series of shells proves the theorem.
