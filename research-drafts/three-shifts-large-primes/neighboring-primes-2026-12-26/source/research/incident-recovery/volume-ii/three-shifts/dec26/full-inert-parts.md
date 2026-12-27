# All three inert parts inside the elementary counting range

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[One exceptional prime](../sign-profile.md) · [Three marked primes](../cofactor-moments.md) · [Integer certificate](full-check-inert-parts.py)

Take $X<t\le 2X$, $t\equiv3\bmod108$ and $n_i=(t-i)/(3-i)$ for $i=0,1,2$. Let $I,S,T$ denote the inert, split and transposition primes above three in $\mathbb Q(\sqrt[3]2)$. Write
$$
    D_i=\prod_{q\in I}q^{v_q(n_i)},\qquad D=D_0 D_1 D_2 .
$$

**Theorem.** Choose the class $\tau_i\in\{S,T\}$ at each site independently. For all sufficiently small fixed $\zeta>0$ there are $\gg_\zeta X/\log X$ distinct $t$ with all of the following properties.

* Each $n_i$ has a prime divisor $p_i\in\tau_i$ in $(X^{.249},X^{.2495}]$.
* Every prime of $D$ lies in $(X^\zeta,X^{.33}]$.
* $D_i<X^{.498}$ for **each** $i$ and $D<X^{.998}$.

One can also require $D$ squarefree. The triples of primes $(p_0,p_1,p_2)$ realized with these properties have reciprocal mass $\sum 1/(p_0p_1p_2)\gg 1$.

Thus every obstruction together fits below the elementary counting level, and the entire obstruction at any one site fits below the half level in a marked estimate. The earlier one-exception result permits an inert prime as large as the site itself. Here there can be several inert primes. The two conclusions are separate.

## One whole cofactor with two more prime divisors

Put $L=\log X$, $y=X^\zeta$ and call $\mathcal P_i$ the primes in the chosen interval and class. Let
$$
 m_i=\sum_{p\in\mathcal P_i}1/p,\qquad
 V(y)=\prod_{\substack{q\le y\\ q\in I}}(1-3/q),\qquad
 M=\frac X{108}V(y)m_0m_1m_2 .
$$
Each $m_i$ tends to a positive constant by the prime theorem for the fixed field. Use uniform probability on tuples $(t,p_0,p_1,p_2)$ with $p_i\in\mathcal P_i$, $p_i\mid n_i$ and $(D,\prod_{q\le y}q)=1$. We take $X\to\infty$ and then $\zeta\downarrow0$. The number of tuples is $(1+o(1))M$ by CRT and the fundamental lemma. The product of the three marked primes is at most $X^{.7485}$, so sieve level $X^{.1}$ suffices. Throughout, $o(1)$ in these limits refers to vanishing upper limits of errors.

For any one site $i$ consider $h=n_i/p_i$. Under the tuple law the distribution of $(p_i,h)$ for the following tests can be calculated on that single site. Use a subinterval of $\mathcal P_i$ and any bounded function $H(h)$ of modulus at most one. The normalized expectation of the product of these tests equals
$$
 \frac{
  \displaystyle\sum_{t}\sum_{\substack{p\mid n_i\\p\text{ in the subinterval}}}
       H(n_i/p)\,\mathbf1_{D_i\text{ has no prime through }y}}
 {(X/108)m_i\prod_{q\le y,\ q\in I}(1-1/q)}
       +o(1).                                                     \tag{1}
$$
The numerator uses the original progression and interval with no neighboring tests.

Indeed, mark $n_i=p h$ and retain the other two primes as divisors on their different sites. Apply the [marked prime estimate](../sign-transfer.md#transfer-for-a-bilinear-mark), in the form with the [principal sum restricted to units](../Prescribed-factors.md#a-lower-bound-with-three-prescribed-divisors). The sieve level for the two remaining small tests can be $X^{.0004}$ since the two named primes together have product at most $X^{.499}$. The full modulus is at most $X^{.4994}$. Each assignment imposes one unit class, and the possible assignments and factorizations at the same modulus cost fixed divisor powers. The fixed progression is handled by separating fixed unit classes on the factors $p,h$. Both factors have power lengths and the small-conductor saving is on $p$. The cofactor condition and $H$ are common to every modulus. Hence the distribution error saves arbitrary logarithmic powers.

In the principal sum the marked integer is a unit at the inert sieve primes. The factor for coprimality to the other named primes can be discarded at negligible cost. For a fixed such prime $q$ the extra divisibility restricts the count of marked integers to $O(X/q)$ since each has at most four marks. Its principal factor $1/\varphi(q)$ makes the cost summable with a power saving, even including the sieve divisor sums with reciprocal weights. We can also use $1/q$ instead of $1/\varphi(q)$. The remaining inert sieve has two exclusions of density $1/(q-1)$, and
$$
 (1-1/q)(1-2/(q-1))=1-3/q .
$$
The fundamental lemma supplies vanishing relative errors. For signed weights the gap is bounded by the unsigned one, evaluated by the same distribution estimate. This proves (1). It also allows an arbitrary fixed finite collection of subintervals, with different cofactor functions on each.

## The mass of inert primes and the largest one

For the chosen site let $U_i=\log D_i/L$ and $J_i=\max_{q\mid D_i}\log q/L$, using zero for an empty maximum. We give their joint marginal law. It is important here to retain the sizes of the factors in the cofactor after the marked prime has been removed.

In the limiting law let $v$ have measure proportional to $dv/v$ on $(.249,.2495)$ and set $s=1-v$. Starting with remaining length $s$, repeatedly take a uniform fraction of the remaining length and subtract it. Give each resulting piece independently the inert label with probability $1/3$. The total and maximum of the inert pieces give the limiting pair $(U_i,J_i)$. This description holds separately at each site. It requires no independence across sites.

To prove the description, order the primes of $h$ by random successive draws without replacement, selecting each occurrence with probability proportional to its log. Use zero after all occurrences are exhausted. For any fixed number $k$ of draws first restrict to distinct primes $q_\ell$ with exponents $u_\ell=\log q_\ell/L$ satisfying
$$
 u_\ell>\epsilon,\qquad \sum_{\ell=1}^k u_\ell<1-v-\epsilon .
$$
Take $\zeta<\epsilon$. Repeated factors in this range are negligible by the count of multiples of prime squares. With these primes prescribed at $i$ as well as $p_i$, the remaining cofactor is in one unit progression of fixed modulus and has length $\gg X^\epsilon$. The small inert sieve on that cofactor with level $X^{\epsilon/2}$ has the same survival product as in (1), since all prescriptions exceed $y$. The summed rounding errors save a power of $X$ by the bound on $v+\sum u_\ell$, with fixed divisor powers for multiplicity. The selection probabilities give the factors $u_\ell/(s-\sum_{a<\ell}u_a)$ up to vanishing errors on this restricted region. The prime reciprocal measures cancel the numerator $u_\ell$ and supply the class probabilities. The resulting law, conditional in the integral on $v$, is
$$
       \prod_{\ell=1}^k \frac{du_\ell}{s-\sum_{a<\ell}u_a}
$$
with independent labels. To use (1), first take rectangles with disjoint interiors strictly inside the region and approximate the bounded continuous weights there. Equivalently in selection denominators one can use $\log h/L$ instead of $s$ directly. The law of $v$ follows from the same one-site count for $k=0$.

The computed mass for all labels increases to one as $\epsilon\downarrow0$ since each successive choice is uniform on the remaining interval. Positivity then restores the entire distribution for fixed $k$. The mean remaining length after $k$ choices in the limit is at most $2^{-k}$. This also bounds the expected errors from retaining only $k$ pieces for the total and maximum. Sending $k\to\infty$ proves the asserted marginal limit.

Write $F$ for the distribution function of $\operatorname{Beta}(1/3,2/3)$. At unit initial length the total inert fraction $Z$ has this law. In fact $Z$ has the law of $B V+(1-V)Z'$ with $B$ Bernoulli of mean $1/3$, $V$ uniform on $(0,1)$ and $Z'$ an independent copy, all independent. For $m\ge1$ the moments therefore satisfy
$$
     m\mathbb E Z^m=\tfrac13\sum_{j=0}^{m-1}\mathbb E Z^j .
$$
Subtracting the preceding recurrence gives the beta moments. They determine the law on $[0,1]$.

For $g=.33$ and $x\le b=.498<2g$, the limiting probability at length $s$ that $U_i\le x$ and $J_i\le g$ is
$$
 F(x/s)-\mathbf1_{x>g}\int_g^x
             F\big((x-t)/(s-t)\big)\frac{dt}{3t}.                 \tag{2}
$$
Indeed on $U_i\le x$ there is at most one inert piece above $g$. Select the first piece with probability proportional to its length as above. For any event depending only on the unordered pieces and their labels, weighting a selected inert piece $t>g$ by $s/t$ counts such pieces without the selection bias. This follows already for the finite cofactor, with $\log h/L$ in place of $s$. The limiting first length is uniform and the remainder has the law at length $s-t$. To justify passage at a cutoff, the total has continuous law and every piece has continuous law, so the positive maximum has no atoms. This proves (2). The probability is decreasing in $s$ by scaling the same list, so it is bounded below by its value at $r=.751$.

## A joint bound from the three marginals

Set $a=.25$ and
$$
  C_i=\mathbf1_{J_i\le g}
             \min\big(1,(b-U_i)_+/(b-a)\big).
$$
Averaging (2) over $a\le x\le b$ gives
$$
 \liminf\mathbb E C_i\ \ge\
 \frac{A(b,r)-A(a,r)-\displaystyle\int_g^b A(b-t,r-t)\frac{dt}{3t}}{b-a}
       >\frac{2+.0018}{3},\qquad
 A(x,s)=\int_0^x F(u/s)\,du .                                     \tag{3}
$$
Here and in (3) the lower limit uses the stated successive limits. Thus $\sum_i C_i>2$ on a positive fraction of the tuples, since the sum is at most three. On that event every $J_i\le g$ and every $U_i<b$. Moreover
$$
     \sum_i U_i
       \le 3a+\sum_i(U_i-a)_+
       < 3a+(b-a)=.998 .
$$
This gives all three conclusions at once. Multiplicities are bounded by $4^3$. Repeated primes above $y$ cost $o_\zeta(X/L)$ by counting multiples of squares. For each fixed triple of marked primes the original CRT progression and an upper sieve at level $X^{.1}$ give $O(X V(y)/(p_0p_1p_2))$ parameters. Summing over the realized triples proves the reciprocal mass assertion. ∎

For [the rational check of (3)](full-check-inert-parts.py), the beta density is $\sqrt3/(2\pi)$ times $z^{-2/3}(1-z)^{-1/3}$. With $z=x/s$ the integrated function after removing $\sqrt3/(2\pi)$ is
$$
 x z^{1/3}\sum_{j\ge0}
       \frac{9 c_j z^j}{(3j+1)(3j+4)},\qquad
 c_0=1,\qquad c_{j+1}=c_j\frac{3j+1}{3j+3}.
$$
After 36 terms the remaining series is at most $z^{36}/(1-z)$. The loss integrand is decreasing since $b-t$ and $(b-t)/(r-t)$ both decrease. The check uses an upper left sum on 512 intervals.

The size bound concerns the actual product of all inert divisors. Even given a tuple from this theorem, a new parameter with the same inert divisors prescribed can acquire others. An argument removing all of them must control that possibility.
