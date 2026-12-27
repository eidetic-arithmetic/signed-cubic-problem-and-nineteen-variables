# An arbitrarily short divisor and its long partner for the clean atom

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The three shifts](HANDOFF.md) · [Smooth Möbius approximation](smooth-atom.md) · [The complementary sign](full-transposition.md#detecting-a-single-transposition) · [Exact checks](check_short_long.py)

There is a signed divisor test for strict avoidance with the following features.

* At each integer one index lies below any prescribed power, and the other below a complementary power. Their product never exceeds the integer.
* The two coefficients use the **same bounded multiplicative function** after cancelling the greatest common divisor. There are no preliminary sieve masks, character signs of unknown cofactors or primality requirements on the indices.
* The test is nonnegative on clean integers. The total absolute error from the other rows of the three-shift problem is $O(X/\log^3 X)$, including with an arbitrary additional bounded weight. A version using unitary divisors is exact pointwise.

The test counts a fraction of the clean rows. The [equivalence](#which-clean-rows-the-marker-keeps) below permits the short power to be arbitrarily small even for a lower bound of unknown positive size. A separate [exact identity](#one-short-factor-in-a-prime-detection-identity) with a negative residual sign detects one transposition and an entirely split remainder.

## The ordinary divisor test

Use $X<t\le 2X$, $t\equiv3\bmod108$, $n_i=(t-i)/(3-i)$, $L=\log X$, $I$ the inert primes outside six in $\mathbb Q(\sqrt[3]2)$ and $\rho$ their complete avoidance. Let $d\parallel n$ mean a unitary divisor, i.e. $d\mid n$ and $(d,n/d)=1$. For a bounded twice continuously differentiable function $f$ supported in $[a,b]$ with $0<a<b<1$, write
$$
 m(u)=f(\log u/L),\qquad B_f(n)=2^{-\omega(n)}\sum_{d\parallel n} m(d).
$$
Here $\omega$ counts distinct prime factors. Thus $B_f$ is the mean over all subsets of the whole prime powers of $n$.

Use the multiplicative function $k$, with $k(1)=1$, given by

| prime | $k(p)$ | $k(p^2)$ | $k(p^h)$ for $h\ge3$ |
|---|---:|---:|---:|
| $p\notin I$ | $-1/2$ | 0 | 0 |
| $p\in I$ | $-1$ | $1/2$ | 0 |

Set $g=(d,e)$ and define
$$
 T_f(n)=\sum_{\substack{d\mid n,\ e\mid n\\de\le n}}
          k(d/g)k(e/g)\left(m(d)+\mathbf1_{de<n}m(n/e)\right).
                                                                    \tag{1}
$$
Both summands have $d\le X^b$ and $e\le n/X^a$. The equality case $de=n$ occurs only in the first summand. No information from outside $d,e$ and the ordinary real arguments of the weights occurs in the summands.

**Theorem 1.** For any three fixed such markers, possibly different, and any subset $J\subseteq\{0,1,2\}$,
$$
 \sum_t\prod_{i\in J}|T_{f_i}(n_i)-\rho(n_i)B_{f_i}(n_i)|
       \prod_{i\notin J}\rho(n_i)
                  \ll_{f_0,f_1,f_2} \frac{X}{L^{1+2|J|}} .          \tag{2}
$$
In particular,
$$
 \sum_t\left|\prod_i T_{f_i}(n_i)-
                   \prod_i\rho(n_i) B_{f_i}(n_i)\right|
                   \ll_{f_0,f_1,f_2} X/L^3 .                       \tag{3}
$$
The expression inside the second product uses both factors at each site. If in (1) we require $d\parallel n$ and $e\parallel n$, using $k(\operatorname{rad}(d/g))k(\operatorname{rad}(e/g))$ instead, the result equals $\rho(n)B_f(n)$ exactly for every positive integer $n$.

## Folding complementary pairs

First let $K(d,e)=k(d/g)k(e/g)$. It depends only on the differences $v_p(d)-v_p(e)$. In particular
$$
                  K(d,e)=K(n/e,n/d)\qquad(d,e\mid n).
$$
In the sum $\sum_{d,e\mid n}m(d)K(d,e)$ the part with $de>n$ is carried by this involution onto $de<n$, changing $m(d)$ to $m(n/e)$. Thus (1) is exactly the unrestricted sum. This argument also holds for the unitary version, since the involution preserves unitarity and the same primes divide the two quotients after cancelling their common factor.

In the unitary version, with $d$ fixed, sum first over $e$. A prime power present in $n$ contributes $1+k(p)$, whether or not it occurs in $d$. This is zero for an inert prime and $1/2$ otherwise. This proves the exact assertion. Equivalently the kernel before folding is the mean of $z(d)\overline{z(e)}$, where $z$ uses each prime just once, with phase $-1$ at an inert prime and independent equiprobable phases $\exp(\pm2\pi i/3)$ elsewhere. The squared modulus of the full local sum is zero or one.

Here is another way to see the cancellation. For a fixed phase choice set $H(x)=\sum_{d\parallel n,\ d<x}z(d)$, $F=\sum_{d\parallel n}z(d)$. For cutoffs $x_1<x_2$ off the divisors and $y_i=n/x_i$,
$$
 H(x_2)\overline{H(y_1)}-H(x_1)\overline{H(y_2)}
            =\overline F\,\big(H(x_2)-H(x_1)\big).
$$
Indeed $\overline{H(y)}=\overline{z(n)}(F-H(x))$ and $\overline{z(n)}F=\overline F$. Whenever there is an inert factor, the two columns of short and complementary long sums are proportional. Averaging this determinant selects the clean rows and the fraction of their unitary divisors in the interval. Formula (1) folds at the individual divisors, so there is no enlargement of the bound on $de$ even for a wide marker.

## Prime powers in ordinary divisors

Let $p^h$ be the exact power in $n$, $h\ge1$. For $0\le v\le h$ define the local row sum
$$
                R_{p,h}(v)=\sum_{w=0}^h k(p^{|v-w|}).
$$
Summing over $e$ first in the unrestricted sum gives the coefficient $\prod_{p^h\parallel n,\ h=v_p(n)}R_{p,h}(v_p(d))$ at $m(d)$, with one factor for each prime of $n$. For an allowed prime the row is $1/2$ at each endpoint and zero in the interior. For an inert prime the rows are
$$
\begin{array}{c|l}
 h& (R_{p,h}(0),\ldots,R_{p,h}(h))\\ \hline
 1&(0,0)\\
 2&(1/2,-1,1/2)\\
 h\ge3&(1/2,-1/2,0,\ldots,0,-1/2,1/2).
\end{array}
$$
In the last line there are $h-3$ zeros. The inert rows have total zero, first moment zero and absolute sum at most two. In particular the coefficient at $p^2$ in (1) removes the zeroth and first moments even at arbitrarily high inert powers.

It follows that $T_f=\rho B_f$ except possibly when the entire inert part $q$ of $n$ is greater than one and squarefull. In that case, at each fixed divisor of the allowed part, expand $f$ to first order in the added argument $\log d_I/L$, where $d_I$ divides $q$. Both terms vanish by the local moment identities. The remainder gives
$$
             |T_f(n)|\le \tfrac12\|f''\|_\infty
                              2^{\omega(q)}(\log q/L)^2.             \tag{4}
$$
These statements do not require the integer itself to be squarefree.

To sum over the three sites, first discard rows with some squarefull inert part $q>X^{.1}$. Their weighted contribution to (2) saves a power of $X$. Indeed all weights cost $X^{o(1)}$ by (4) and boundedness on clean rows. A prescribed $q\le2X$ on one site costs $O(X/q)$ rows by counting multiples. Use convergence of $\sum_{q\ \mathrm{squarefull}}q^{-3/4}$, immediate by the Euler product.

On the remaining rows prescribe the three inert parts $q_i\le X^{.1}$, using $q_i=1$ off $J$. They must be pairwise coprime since all inert primes exceed three. Put $Q=\prod q_i$. The prescription of divisibility gives one progression of length $O(X/Q)$ with $Q\le X^{.3}$. At inert primes through $X^{.01}$ not dividing $Q$ exclude the three roots. The dimension-one upper sieve at level $X^{1/3}$ and fixed-field Mertens give
$$
                \ll\frac{X}{Q L}
                       \prod_{p\mid Q}(1-3/p)^{-1}
$$
rows, the rounding errors being negligible uniformly on these progressions. Apply (4) and sum, using
$$
     \sum_{q\ \mathrm{squarefull}}
            \frac{C^{\omega(q)}(1+\log q)^2}{q}<\infty
$$
for each fixed $C$. This proves (2). Expand the difference in (3) and apply (2) to every nonempty $J$, proving (3). ∎

## Which clean rows the marker keeps

**Corollary 2.** Fix *any* $0<b<1$. The lower bound $\sum_t\prod_i\rho(n_i)\gg X/L$ is equivalent to the existence of a fixed $0<a<b$ and a fixed smooth function $0\le f\le1$ supported in $[a,b]$ for which
$$
                         \sum_t\prod_i T_f(n_i)\gg X/L.             \tag{5}
$$
In the test on the right one may use either ordinary or unitary divisors as specified in Theorem 1.

**Proof.** Sufficiency is immediate from (3). For necessity suppose the strict lower bound holds with constant $c>0$. Choose $0<\sigma<\min(b/4,.01)$ small depending on $b,c$. On the strict rows the total normalized log weight of all prime powers at one site whose base is at most $X^\sigma$ has sum
$$
 \sum_t\prod_i\rho(n_i)
     \sum_{p\le X^\sigma}\frac{v_p(n_l)\log p}{L}
                       \ll (\sigma+o_X(1)) X/L.                     \tag{6}
$$
In fact impose $p^j\mid n_l$ for each allowed prime power through $X^{.1}$ and use the three-root upper sieve through $X^{.01}$, giving $O(X/(p^j L))$. The normalized integers are units at two and three. Summing uses $\sum_{p\le X^\sigma}\log p/(p-1)\ll\sigma L$. For higher powers at these bases the unrestricted count $O(X/p^j)$ gives a power saving since $\sum_{p^j>X^{.1},\ p\le X^\sigma}p^{-j}\ll X^{\sigma-.1}$ by summing each geometric tail. This proves (6).

Thus, on choosing $\sigma$ sufficiently small, the loss from requiring this mass to be at most $b/2$ at all three sites is at most $cX/(4L)$. Now choose $a<\sigma/2$ sufficiently small. At each site require at least one allowed prime in $(X^{2a},X^\sigma]$. On strict rows the cost of failure at one site is
$$
 \ll \frac XL
      \prod_{\substack{X^{2a}<p\le X^\sigma\\p\notin I}}(1-1/p)
                      \ll \frac XL(2a/\sigma)^{2/3}.
$$
Use the same upper sieve with one extra root at these disjoint allowed primes and the fixed-field Mertens estimate. This loses at most $cX/(4L)$ over all sites for small enough $a$.

Choose $f=1$ on $[2a,b/2]$ inside the stated support. On every retained row, sample a uniform unitary divisor on each site. It includes the whole power of a specified prime from the required interval, and excludes all powers with bases above $X^\sigma$, with probability at least $2^{-1-2/\sigma}$ on each site. There are at most $2/\sigma$ such large prime bases for large $X$. This event puts the divisor in the plateau by (6) and the restriction on the individual row. Therefore $\prod_i B_f(n_i)$ is bounded below by a fixed positive constant on at least $cX/(2L)$ strict rows. Apply (3). ∎

## One short factor in a prime detection identity

Here a different choice of signs removes every failed row exactly. Let $R>1$ be squarefree and $\eta$ be multiplicative with values $\pm1$ on its primes, with at least one negative. For $1<x<R$, off the divisors, put $y=R/x$,
$$
 H(x)=\sum_{d\mid R,\ d<x}\eta(d),\qquad
 B(x)=\sum_{d\mid R,\ d<x}\eta(d)\frac{\log(x/d)}L .
$$
Then
$$
 \begin{aligned}
 H(x)B(y)+H(y)B(x)
   &=\sum_{\substack{d,e\mid R\\d<x,\ e<y}}
                   \eta(d)\eta(e)\frac{\log(R/(de))}L\\
   &=
 \begin{cases}
   \displaystyle\frac{\log p}L\,2^{\omega(R)-1}
               \#\{h\mid R/p:y/p<h<y\},&
                   \text{if $p$ is the only negative prime},\\
   0,&\text{otherwise}.
 \end{cases}
 \end{aligned}                                                     \tag{7}
$$
In particular for $\eta=-1$ on all primes it detects primality of $R$ and equals $\Lambda(R)/L$. For $\eta=-1$ on inert and transposition primes and $+1$ on split primes, take $\chi_{-3}(R)=-1$ and $(R,6)=1$. Then a nonzero value forces exactly one transposition and an entirely split remainder. The value is positive whenever the transposition is the only negative prime and exceeds $\max(x,y)$. With $\eta=-\chi_{-3}$ and at least one positive-sign prime the same formula detects a single positive-sign prime with only transpositions left.

To prove (7) observe that $\sum_{d\mid R}\eta(d)=0$, whence
$$
     H(x)=-\eta(R)H(y),\qquad
     B(x)-\eta(R)B(y)=
                       \sum_{d\mid R}\eta(d)\frac{\log(R/d)}{L}.
$$
The second identity splits the signed linear function $\log(x/d)$ at $x$ and uses the vanishing constant term. Multiply by $H(y)$. Expanding the logarithm on the right over primes of $R/d$ leaves only a possible unique negative prime $p$, with coefficient $2^{\omega(R)-1}$. In that case pairing $h$ and $p h$ gives the indicated count for $H(y)$. This proves (7). The short cutoff $x$ may be arbitrarily small compared with $R$.

The [finite checks](check_short_long.py) test the folded kernel at every individual unitary marker through 700, ordinary rows through exponent ten, and each logarithmic coefficient of (7) on the indicated finite lists. The signed lower bound (5) remains open. The condition $de\le n$ concerns one site. The three least common multiples $[d_i,e_i]$ together can still have product much larger than the interval length.
