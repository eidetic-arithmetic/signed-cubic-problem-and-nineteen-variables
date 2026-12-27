# An entire small-prime profile with one shift fully clean

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Three shifts](HANDOFF-2026-12-26.md) · [Quadratic divisor transfer](sign-transfer.md) · [Central divisor strip](sign-hyperbola.md#restoring-a-central-divisor-strip)

## The law

Use the uniform probability space $X<t\le2X$, $t\equiv3\bmod108$. Write
\[
 n_i=(t-i)/(3-i),\qquad L=\log X,\qquad Z=\exp(L^{1/100})
\]
and permute the indices $i,j,k$ of the three sites arbitrarily. Let $\rho$ be the indicator of avoidance of **all** inert prime factors in $\mathbb Q(\sqrt[3]2)$, ignoring $2,3$. Write $\chi$ for the nonprincipal character modulo three, $r=1*\chi$ and
\[
 c_6=\sum_{(d,6)=1}\frac{\chi(d)}d,\quad
 F_p=1+\frac{\chi(p)}{(p-1)(1-\chi(p)/p)},\quad
 C(n)=\prod_{p\nmid 6n} F_p .
\]
As in [the bilinear formula](sign-transfer.md#transfer-for-a-bilinear-mark), take this Euler product in increasing prime order. All its factors and $c_6$ are positive.

**Theorem 1.** Under probability proportional to $\rho(n_i)r(n_j)$, the **entire vector** of valuations of $n_k$ at inert primes $p\le Z$ is within $O(L^{-1/150})$ in total variation of independent variables $V_p$ with
\[
        \Pr(V_p\ge a)=\frac{1}{\varphi(p^a)F_p}\quad(a\ge1).
                                                              \tag{1}
\]
The normalizing expectation is
\[
 \mathbb E[\rho(n_i)r(n_j)]\ \sim\
 2c_6\,\mathbb E[\rho(n_i)]\prod_{p\ {\rm inert}}\left(1+\frac1{p(p-1)}\right).
                                                              \tag{2}
\]

In particular with $V(Y)=\prod_{p\le Y,\ p\ {\rm inert}}(1-1/p)$,
\[
 \mathbb E\!\left[\rho(n_i)r(n_j)
        \mathbf1_{\forall p\le Z\ {\rm inert},\ p\nmid n_k}\right]
 \sim 2c_6\,\mathbb E[\rho(n_i)]\,V(Z)
            \prod_{p\ {\rm inert}}\left(1+\frac1{(p-1)^2}\right).
                                                              \tag{3}
\]
Indeed $V(Z)\asymp L^{-1/300}$ exceeds the total variation error. At an inert prime, multiplying the factor of (2) by $1-1/((p-1)F_p)$ gives $(1-1/p)(1+1/(p-1)^2)$.

**Theorem 2 (joint law).** The same total variation estimate holds for **all three vectors at all primes** $3<p\le Z$. At each prime draw a Haar-uniform $t_p\in\mathbb Z_p$ and tilt its law by the nonnegative weight
\[
 \rho(p^{v_i})r(p^{v_j}),\qquad v_l=v_p(t_p-l).
\]
Normalize separately at each prime and take the product of these laws. Here the $v_l$ also equal the valuations of the normalized sites since $p>3$. Different sites at the same prime are dependent. For every real function $W$ of the three vectors with $|W|\le1$, even varying with $X$, we prove
\[
 \mathbb E[\rho(n_i)r(n_j) W(n_i,n_j,n_k)]
  =2c_6\,\mathbb E[\rho(n_i)]
       \prod_{p\ {\rm inert}}\left(1+\frac1{p(p-1)}\right)
       \mathbb E_{\rm tilted}[W]
      +O(L^{-1/3-1/150}).                                  \tag{4}
\]
At an inert prime the first site is a unit. Given that unit condition, the untilted probability of $v_k\ge a$ is $1/\varphi(p^a)$ for $a\ge1$. This event forces $v_j=0$ and the conditional mean of $r(p^{v_j})$ is $F_p$. This gives (1).

The second weight has positive values at inert primes. Thus the three tests in (3) still leave two potentially dirty sites. The [exact profiles with one inert exception](sign-profile.md#proof-of-the-profile-inequality) use a different measure, admit a larger cutoff and give a one-sided estimate.

## A central strip retaining the sieve density

Put
\[
 H=L^{1/80},\qquad R=\sqrt X e^{-H},\qquad Y=X^{1/(10^5\log L)}.
\]
Let $I\subset[c_0X,C_0X]$ be an interval for fixed $0<c_0<C_0$. For $0\le m\le2$, let $E$ exclude any $m$ distinct nonzero residue classes at each inert prime $p\le Y$ outside six. We need
\[
 \sum_{n\in I\cap E}
 \left|\sum_{\substack{d\mid n\\ R<d\le\sqrt n}}\chi(d)\right|
 \ll X L^{-m/3-1/150}.                                      \tag{5}
\]
In using this estimate we will discard the restrictions at two and three **before** estimating the absolute moment. This leaves modulo three available for cancellation.

We record an elementary sieve bound used throughout. At each prime $p\le Y$ assign rejection weights in $[0,1]$ on at most three classes of total mass $b_p\le3$. Sum the product of survival weights over integers in an interval of length $D$. The result is
\[
 D\left(\prod_{p\le Y}(1-b_p/p)+O(L^{-100})\right)
     +O(X^{1/100}).                                        \tag{6}
\]
Indeed use the two Bonferroni polynomials of consecutive orders about $100\log L$, allowing independent random rejection to interpret the weights. Each has this estimate by CRT. The difference in densities is at most $(\sum b_p/p)^l/l!$ with $l\sim100\log L$, and $\sum b_p/p\le (3+o(1))\log L$. At most $(3Y)^{101\log L}$ rounded counts occur.

Write $V_m=\prod_{p\le Y,\ p\ {\rm inert}}(1-m/p)=L^{-m/3+o(1)}$. Removing the primes dividing $d$ increases this by the factor
\[
 J(d)=\prod_{p\le Y,\ p\ {\rm inert},\ p\mid d}(1-m/p)^{-1}
       \ll(\log L)^{O(1)}\quad (1\le d\le X^{O(1)}).
\]
Here and with the extra zero-class rejection below, split at $L^2$, using Mertens up to this bound and $\omega(d)\ll L$ above it.

### Support

The number of $n\in I\cap E$ with any divisor in $(R,S]$, $S=\sqrt{C_0X}$, is
\[
                   \ll X L^{-m/3-.055}.                    \tag{7}
\]
First discard $\Omega(n)>1.5\log L$ where factors count with multiplicity. The factors above $Y$ contribute less than $.01\log L$ except on $O(XL^{-100})$ integers. Repeated large primes cost $O(X/Y)$ and for $k=\lceil .01\log L\rceil$ distinct ones use
\[
 C_0X\left(\sum_{Y<p\le C_0X}1/p\right)^k/k!,
 \qquad \sum_{Y<p\le C_0X}1/p\ll 1+\log\log L.
\]
Each remaining integer in the discarded range contains a product of $l=\lfloor1.48\log L\rfloor$ primes at most $Y$. Write $z^\Omega=1*f$ for $z=3/2$, so $f(p^a)=(z-1)z^{a-1}$ for $a\ge1$. Summing $f(d)$ over $Y$-smooth divisors $d\le Y^l$ gives at least $z^l$ by considering the divisors of that product.
Apply (6) on multiples of each $d$. The omitted primes are precisely the inert primes dividing $d$, since zero is allowed. The count is
\[
 \ll Xz^{-l} L^{-m/3+o(1)}
       \prod_{p\le Y}\left(1+\frac{z-1}{p-z}\right)
      +O(X^{1/20})
 \ll X L^{-m/3+1/2-1.48\log(3/2)+o(1)}.
\]
Indeed $d\le X^{.001}$ and $f(d)\le d$, so all rounding errors fit.

Now write $n=dh$, $R<d\le S$, and use $z=3/4$ to majorize the condition $\Omega(n)\le1.5\log L$ by $L^{-1.5\log z}z^{\Omega(d)}z^{\Omega(h)}$. Bound the last factor above by $\prod_{p\le Y,\ p\mid h}z$. This is an extra rejection of $1/4$ at zero in the $h$ variable, disjoint from the $m$ nonzero classes wherever these apply. The product in (6) is $\ll L^{-1/4-m/3+o(1)}$ uniformly in $d$. The dyadic Selberg–Delange bound in the [original strip argument](sign-hyperbola.md#restoring-a-central-divisor-strip) gives
\[
            \sum_{R<d\le S} z^{\Omega(d)}/d\ll H L^{-1/4}.
\]
Hence the main bound has logarithmic exponent $-m/3-1/2+1/80+1.5\log(4/3)+o(1)$, strictly below $-m/3-.055$. The $O(S X^{1/100})$ total rounding before the factor $L^{-1.5\log z}$ is negligible. This proves (7).

### Signed square

The sum over $n\in I\cap E$ of the square in (5) is
\[
                \ll X L^{-m/3+3/80+o(1)}.                  \tag{8}
\]
Expand with $d=ga$, $e=gb$, $(a,b)=1$, $n=gabc$, weight $\chi(g)^2\chi(a)\chi(b)$. Require $R<ga,gb\le S$ and $n\ge\max((ga)^2,(gb)^2)$.

For $g\le X^{1/5}$ fix $g,a,c$ and sum in $b$. Its real range is an interval, since $(gb)^2\le gabc$ gives an upper bound. There are at most $X^{7/10+o(1)}$ such triples by $a\le S/g$ and $c\le C_0Xg/R^2$. Replace the sieve in $b$ by its upper polynomial from (6), omitting primes dividing $gac$. The absolute error is bounded by the sum of the upper minus the lower polynomial, dropping coprimality to $a$. On an interval of length $D$ this costs $O(D L^{-100}+X^{1/100})$. For the upper polynomial itself, each progression contributes $O(\tau(a))$ by Möbius inversion on $(b,a)$ and periodicity of $\chi(b)$, since the sieve moduli avoid three. Thus the upper polynomial costs $O(X^{1/100}\tau(a))$ in absolute value after summation. The sum of the interval lengths is $\ll X L^3$, by rounding and counting all $gabc\le C_0X$. This disposes of the small $g$ range.

For $g>X^{1/5}$ sum first in $c$ by (6). The number of triples $g,a,b$ is $\ll S^2 X^{-1/5}$, so the total errors are $\ll X L^{-97}+X^{.81}$. After removing $XV_m$, the main sum has terms
\[
 \frac{\chi(g)^2\chi(a)\chi(b) J(gab)}{gab}
  \frac{|I\cap[\max((ga)^2,(gb)^2),\infty)|}{X}.
\]
For $g>R$ take absolute values, costing $\ll L^{o(1)}(1+\log(S/R))^3$. For $g\le R$ factor off $J(ga)$ and expand the rest in divisors of $b$. This expansion uses squarefree products of inert primes at most $Y$ not dividing $g$ (we keep $(a,b)=1$), with coefficients given by products of $m/(p-m)$. Up to $S/g$ their absolute sum is $\ll (1+\log(S/g))^{2/3}$ by inert Mertens. Thus each partial sum in $b$ of $\chi(b)J(gab)/J(ga)$ with the coprimality condition is
\[
                 \ll \tau(a)(1+\log(S/g))^{2/3},
\]
by the same periodicity argument. The length factor is bounded and decreases in $b$. Partial summation against that factor times $1/b$ gains $g/R$. Summing in $a$ with $\sum_{a\le T}\tau(a)/a\ll(1+\log T)^2$, the remaining cost is
\[
 \ll \frac{L^{o(1)}}R \sum_{g\le R}(1+\log(S/g))^3
 \ll L^{3/80+o(1)}
\]
by dyadic grouping. This proves (8), and (5) follows from (7) and (8) by Cauchy–Schwarz since $(.055-3/80)/2>1/150$.

## Marking a clean integer without a fixed lower scale

Put $U=\exp(L^{1/4})$ and
\[
 A(n)=\sum_{\substack{p h=n,\ p\ {\rm allowed\ prime}\\ U\le p\le X/U}}
            \rho(h)\frac{\log p}L.
\]
This is nonnegative and at most $(1+O(1/L))\rho(n)$ on our intervals. We claim
\[
 \mathbb E\left[(1+r(n_j))\,|A(n_i)-\rho(n_i)|\right]
                \ll L^{-3/4+o(1)}.                         \tag{9}
\]
Indeed, for $d\le X^{1/10}$ coprime to six, pairing complementary divisors of $n_j\equiv1\bmod3$ gives
\[
 \mathbb E[r(n_j)\mathbf1_{d\mid n_i}]
  =\frac{2c_6}{d}\prod_{p\mid d}(1-\chi(p)/p)+O(X^{-1/2}\tau(d)).
                                                               \tag{10}
\]
The hyperbola sum counts divisors $a\le\sqrt{n_j}$ coprime to $6d$, by the unit progression and the pair of shifts. Each costs $O(X^{-1})$ in rounding and the diagonal costs $O(X^{-1/2})$. For the main term, average the reciprocal sum up to $\sqrt{n_j}$ over the real interval. The tail of $\sum_{(a,6d)=1}\chi(a)/a$ there costs $O(\tau(d)X^{-1/2})$ by periodicity and inversion. The formula with weight one in place of $r$ has main term $1/d$ and error $O(X^{-1})$.

Recover $\log n_i/L=1+O(1/L)$ on clean integers by adding the missing prime contributions. By (10), primes below $U$ cost $O((\log U)/L)$ and extra powers $p^a\le X^{1/10}$ with $a\ge2$ cost $O(1/L)$ by convergence of $\sum_p(\log p)/p^2$. Larger powers with $a\ge2$ divide at most $X^{1-1/20+o(1)}$ integers in total, by dyadic grouping and the $O(\sqrt T\log T)$ count of powers through $T$. The divisor bound suffices there.

Finally a prime above $X/U$ leaves a cofactor $\le2U$. Thus **the integer itself** has no prime divisor in $(2U,Y]$. Use the upper Bonferroni polynomial of (6) for this condition, applying (10) term by term. Its main density relative to $2c_6$ is
\[
 \prod_{2U<p\le Y}\left(1-\frac{1-\chi(p)/p}p\right)+O(L^{-100})
               \ll (\log U)/\log Y.
\]
The errors from (10) are $O(X^{-.48})$, since all moduli are below $X^{.01}$ and the same term count applies. The weight one gives the same bound. This proves (9).

## Uniform transfer for three vectors

By (9) replace $\rho(n_i)$ on the left of (4) by $A(n_i)$. Pair complementary divisors on the second site and replace $r(n_j)$ by $2\sum_{d\mid n_j,\ d\le R}\chi(d)$. The cost is $O(L^{-1/3-1/150})$ by (5) with $m=1$, plus $O(X^{-1/2})$ for the diagonal. Indeed for every inert $p\le Y$ the support of the mark excludes one nonzero class of $n_j$ modulo $p$.

Use Möbius inversion separately in the three variables to write
\[
 W(n_i,n_j,n_k)=\sum_{a\mid n_i,\ b\mid n_j,\ e\mid n_k} w(a,b,e).
\]
The coefficients vanish unless $abe$ has all prime factors in $(3,Z]$, and $|w(a,b,e)|\le2^{\omega(a)+\omega(b)+\omega(e)}$ without any multiplicativity assumption. Truncate at $\Omega(abe)\le M=\lceil10^5\log L\rceil$, whence $abe\le\exp(H/4)$ for all sufficiently large $X$. The discarded sum is supported on some $\Omega_{(3,Z]}(n_l)>M/3$, an event of probability $\ll 2^{-M/3}L$ by the positive divisor expansion of $2^{\Omega_{(3,Z]}}$ and $\Pr(f\mid n_l)\ll1/f$ for $(f,6)=1$. Indeed the expectation is bounded by a constant times $\prod_{3<p\le Z}(1+1/(p-2))$.
The absolute sum including the shortened divisor weight is $O(\tau(n_i)^2\tau(n_j)^3\tau(n_k)^2)$. Hölder with four equal exponents and $\mathbb E\tau(n_l)^{12}\ll L^{4095}$ gives error $O(L^{-100})$. The moment bound follows from $\tau^{12}\le\tau_{4096}$ and the elementary divisor sum bound.

### Distribution through the enlarged moduli

Fix $a$ and put $l=[d,b]e$, with brackets denoting lcm. The three numbers $a,[d,b],e$ must be pairwise coprime and prime to six. The last two divisibilities impose one unit class modulo $l$ on $n_i$. Since every prime of $a$ is below $U$, the divisibility $a\mid n_i$ in the marked sum forces $a\mid h$. Thus $n_i/a=p(h/a)$ is another bilinear mark at scale $T=X/a$ with cofactor coefficient $\rho(a(h/a))$ and a fixed-modulus unit progression. All possible unit classes at that fixed modulus can be treated uniformly.

Apply [the bilinear discrepancy estimate (2)](sign-transfer.md#transfer-for-a-bilinear-mark) to this mark through $l\le\sqrt T\exp(-H/2)$ with any fixed power saving in $L$. This covers $l\le Rbe$ by the truncation. The principal term for modulus $l$ is exactly
\[
       \frac{\mathbb E[A(n_i)\mathbf1_{a\mid n_i}
                     \mathbf1_{(l,n_i)=1}]}{\varphi(l)}.
\]
Here are the parameter changes in the proof.

* Both factors are $\gg U/a$ on the contributing dyadic blocks, which suffices for arbitrary logarithmic savings from both reciprocal square roots. The term $\sqrt T\,Q$ in the large sieve bound with conductor of size $Q$ is at most $T\exp(-H/2)$.
* At small conductors $q\le L^B$ we have $L\ll(\log p)^4$ on the mark. The [logarithmic-modulus prime theorem](../Arithmetic-Records.tex#L623) still gives arbitrary savings with the exponent for the prime variable increased. Removal of $O(L)$ primes per cofactor still costs a negligible amount.
* For fixed $a,l$, the variables $b,d,e$ all divide $l$. The absolute sum of coefficients is at most $2^{1+\omega(a)}\tau(l)^5$. In the original expectation the discrepancy at $l$ is $\ll1/(a\varphi(l))$ by the bounded mark, and its sum is $\ll_B L^{-B}/a$ for arbitrary $B$. Cauchy–Schwarz and $\sum_{l\le X}\tau(l)^{10}/\varphi(l)\ll L^{O(1)}$ absorb the divisor powers. Summing over $a$ costs at most $\sum_{a\le X}2^{\omega(a)}/a\ll L^2$. Apply this to the allowed Frobenius classes in turn.

### The local factors at the other two sites

For fixed $n=n_i$ and a retained term with $a\mid n$, $(b,e)=1$ and $(be,6n)=1$, we now need
\[
 \frac1{\varphi(e)}
 \sum_{\substack{d\le R\\(d,6en)=1}}\frac{\chi(d)}{\varphi([d,b])}.
\]
Up to additive error $X^{-1/4+o(1)}$, this equals
\[
 C(n)\prod_{p^u\parallel b}\frac{G_p(u)}{F_p}
      \prod_{p^v\parallel e}\frac{1}{\varphi(p^v) F_p},\qquad
 G_p(u)=\sum_{h\ge0}\frac{\chi(p)^h}{\varphi(p^{\max(h,u)})}.
                                                               \tag{11}
\]
Indeed separate $d=m d'$ with $m$ supported on the primes of $b$ and $(d',b)=1$. Apply [Euler product restoration](sign-transfer.md#transfer-for-a-bilinear-mark) up to $R/m$ with excluded primes dividing $6ebn$. Its proof only requires $6ebn\le X^{O(1)}$. Summing the error and extending the main term to every $m$ costs at most
\[
 R^{-1/2} X^{o(1)}
      \sum_{m\mid b^\infty}\frac{\sqrt m}{\varphi([m,b])}
   \ll R^{-1/2} X^{o(1)}
\]
by the local geometric series (bounded by an absolute constant per prime). The remaining product gives (11). There are $X^{o(1)}$ terms $a,b,e$ with coefficients $X^{o(1)}$, so the total error is negligible.

Fix the first vector to the valuations of $n$. At $p\mid n$ the other two valuations vanish. At $p\nmid n$ give the other two valuations the local law tilted by $r(p^{v_j})$ conditional on $v_i=0$, independently across primes. Write $\mathcal K W(n)$ for the resulting expectation of $W$ with its fixed first vector. At such a prime, prior to tilting, a positive exponent $s$ at either specific other site has conditional probability $p^{-s}$, and positive exponents cannot occur together. Thus $G_p(0)=F_p$ is the conditional mean of $r(p^{v_j})$, and for $u\ge1$ we have
\[
        G_p(u)=\sum_{s\ge u}r(p^s)p^{-s}
\]
by expanding $r$. Consequently (11) divided by $C(n)$ is exactly the probability of the two divisibilities under this conditional law.

Restore the omitted terms of the divisor expansion. Multiplying each absolute term by $2^{\Omega(abe)-M}$ on the tail bounds its cost in expectation by $O(L^{-100})$. Indeed $A$ is bounded, $C(n)\ll(\log L)^{O(1)}$ by the split at $L^2$, and $\Pr(a\mid n_i)\ll1/a$. Bound the remaining two conditional tails by (11) divided by $C(n)$ even at primes where incompatibility makes the actual probability zero. The Euler bound besides $2^{-M}$ and the uniform factors is
\[
 \prod_{3<p\le Z}\left(1+\sum_{s\ge1}2^{s+1}
 \left(\frac1{p^s}+\frac{G_p(s)}{F_p}
             +\frac1{\varphi(p^s)F_p}\right)\right)
 \ll (\log Z)^{16},
\]
since the coefficient of $1/p$ is at most $16$ and $p\ge5$. This proves the conditional transfer
\[
 \mathbb E[\rho(n_i)r(n_j)W]
   =2\mathbb E[\rho(n_i)C(n_i)\mathcal K W(n_i)]
                     +O(L^{-1/3-1/150}),                    \tag{12}
\]
using (9) once more to replace the marked sum by $\rho$.

## Averaging the first site

The [clean mean in unit classes](../Arithmetic-Records.tex#L652) gives, uniformly for $a\le\exp(H/4)$ coprime to six,
\[
 \frac{\mathbb E[\rho(n_i)\mathbf1_{a\mid n_i}]}{\mathbb E[\rho(n_i)]}
  =\frac{\rho(a)}a(1+O(L^{-1/2})).                          \tag{13}
\]
To specify the error, use [de la Bretèche and Tenenbaum, Theorem 1.2](https://arxiv.org/pdf/2010.12929#page=3) with prime harmonic majorant parameter one and prime error exponent four. The prime means of the fixed character twists in that passage are $2/3$ for the principal twist, $-1/3$ for $\chi$ and zero otherwise. This follows by averaging over the kernel of restriction to the splitting field, then using the quadratic cyclotomic intersection. Bounded coefficients give the prime-power conditions for every exponent strictly between $1/2$ and one. Thus the principal contribution at scale $T$ has relative error $O(1/\log T)$ and the remaining terms are $O(T/\log T)$ in absolute value by the expansion, sufficient for (13). Extract $a$ to change the unit class and the scale by a factor $1/a$, shifting the logarithm by at most $H/4$.

Consequently under the clean measure alone, the small-prime vector on the first site is within $O(L^{-.47})$ in total variation of the product of the Haar marginals tilted by $\rho$. Indeed under this product the divisibility probability is $\rho(a)/a$ for every supported $a$. Apply the single-variable version of the divisor expansion above to any bounded test of absolute value at most one. Through $\Omega(a)\le M$ the total multiplier of the error in (13) is bounded by
\[
     \prod_{3<p\le Z}(1+2/(p-1))\ll(\log Z)^2.
\]
Above the truncation use $\ll L^{1/3}/a$ for either divisibility probability and $2^{\Omega(a)-M}$ as before.

Write $C(n)=C(1)\prod_{p\mid n,\ p>3}F_p^{-1}$. The factors at divisors $p>Z$ contribute $1+O(L/Z)$ uniformly. The retained product is $\ll\log Z$ on **all** small-prime vectors since $F_p^{-1}\le1+1/p+O(1/p^2)$. We may therefore average $C(n_i)\mathcal K W(n_i)$ under the product of the clean marginals with error $O(L^{-.45})$ relative to the clean mass. At $p\le Z$, multiplying by the corresponding factor of $C(1)$ and the divisor correction simply weights a unit first site by $F_p$ and a nonunit first site by one. These are precisely the conditional means of $r(p^{v_j})$. The resulting joint law after normalization is the one in Theorem 2.

The normalizing factor per prime $p>3$ is $F_p$ at inert primes and $1/p+(1-1/p)F_p=(1-\chi(p)/p)^{-1}$ elsewhere. For $p>Z$ retaining $F_p$ instead of this latter expression changes the product by $1+O(1/Z)$ by absolute convergence of their ratios. At an inert prime $\chi(p)=1$, so the extra factor relative to $c_6$ is $(1-1/p)F_p=1+1/(p(p-1))$. This gives (4). Take $W=1$ for (2), and divide by that mass, of order $L^{-1/3}$, to obtain both total variation conclusions. ∎
