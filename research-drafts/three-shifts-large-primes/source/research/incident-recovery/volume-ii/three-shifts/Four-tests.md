# A four-test inequality and its exact limit under dilation

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The fixed-progression obstruction](Weighted-labels.md) · [The local tests](../Simultaneous-Cubic-Fibres.tex#L62)

## A compatible four-test configuration

Let $m>0$ be a multiple of $1296$. Use the four values
$$
 t=m/2+3,\qquad m/4+3,\qquad m/6+3,\qquad m+8 .
$$
In each triple of consecutive integers $t,t-1,t-2$, check the valuations at primes $p\ge5$ where $2$ is a noncube modulo $p$ (the inert primes). Say a site passes when each of these valuations is divisible by three. The stronger test excluding every inert prime also works.

At $2,3$ all four tests are admissible for the original local problem. For the first three, $t\equiv3\pmod{108}$. In the last, $t\equiv8\pmod{16}$, giving $v_2\binom t3=3$, and $t\equiv8\pmod{27}$ gives $\binom t3\equiv56\equiv2\pmod9$. These suffice by the [local criterion](../Simultaneous-Cubic-Fibres.tex#L76). The other primes see one common family of sites $m+v$ because $2,4,6$ are units there. The tests use
$$
 \{2,4,6\},\quad\{4,8,12\},\quad\{6,12,18\},\quad\{6,7,8\}.
$$
Take $6$ as the common vertex of the first, third and fourth tests, with the remaining test $\{4,8,12\}$ as the base.

Write $b_v=1$ if site $v$ fails, zero otherwise, and
$$
 B=2 b_6 + b_2+b_4+b_7+b_8+b_{12}+b_{18}.
$$
**Inequality.** The indicator of a successful test somewhere is at least $(3-B)_+/3$. Indeed, if the common site fails then a failure on the base is needed to kill every test. If the common site passes then three disjoint pairs must each contain a failure. Both alternatives cost at least three.

On any probability space with these identifications, the probability of success somewhere is at least $(3-\mathbb E B)_+/3$. In particular, if every failure has probability at most $1/3$, the lower bound is $1/9$, without any independence hypothesis. The threshold $3/8$ in the uniform upper bound on the individual failure probabilities is sharp. To see this, label the base points $x_i$ and their respective opposite partners $y_i$, writing $h$ for the common site. With probability $3/8$ fail $h$ and one uniformly chosen $x_i$. Otherwise fail one point in every pair $\{x_i,y_i\}$, choosing the set of failing $x_i$'s uniformly of size one with probability $4/5$, size two with probability $1/5$. Every test fails, and each vertex has marginal failure probability $3/8$.

Thus allowing another locally admissible progression can destroy the [simultaneous failure construction for affine families through three](Weighted-labels.md#all-fixed-affine-dilations-on-the-regular-progression). For example it cannot consistently impose failure in this configuration when each of seven lists has just one unresolved prime of bad probability $1/3$ and all other factors are acceptable.

## The loss in using this inequality

The inequality has positive score only when **at least five distinct sites pass**, since the total vertex weight is eight and four sites can carry at most five. For the fixed four tests there are $O(X/(\log X)^{5/3})$ such integers $m\le X$ by the upper sieve proved below. Thus one cannot take a probability space of $\gg X/\log X$ distinct such parameters with uniformly positive expected score. In particular the abstract $1/3$ input fails at the required scale.

One might restore the missing factor by summing over many different tests joined by rational dilations. The next theorem rules out this particular repair even when the dilations depend on $X$.

**Theorem.** Fix $0<c<C$. Use $T,T-1,T-2$ as the base, $X<T\le2X$, $T$ an integer. For each $i=0,1,2$ attach another triple of consecutive integers, all in $[cX,CX]$. One position in the attached triple is proportional as an affine function of $T$ to $T-i$. A second position is proportional to $T-R$ with one common $R\in\mathbb Q$ outside $\{0,1,2\}$. The third is a new position. Require seven distinct rational roots in the entire diagram. Count every choice of the rational dilations and orders separately.

At each vertex, declare a pass only if the actual values at all its occurrences pass the inert valuation test above. The number of diagrams scoring positively is
$$
 O_{c,C}\big(X/(\log X)^{5/3}\big).
$$
This holds even without restrictions at $2,3$ and with arbitrary extra tests for passing. The hypothesis of distinct roots is part of the assertion.

**Proof.** Write $R=A/B$ in lowest terms, $B\ge1$, and $D_i=iB-A$. The two positions in the $i$th attached triple are
$$
 s_i(T-i),\quad s_i(T-R),\qquad
 s_i=\frac{e_i B}{D_i},\quad e_i\in\{-2,-1,1,2\}.
$$
Indeed they have identical slopes and differ by $e_i$. The third then has only a bounded number of choices. Since $s_i$ is bounded above and away from zero in terms of $c,C$, we have $|D_i|\asymp_{c,C} B$ and $|A|\ll_{c,C}B$. Integrality forces
$$
 T\equiv i\pmod{q_i},\qquad q_i=|D_i|/\gcd(D_i,e_i).
$$
Here $\gcd(D_i,B)=1$ and $\gcd(D_i,D_j)\mid i-j$. Consequently the compatible $T$ lie on one progression of modulus $q=\operatorname{lcm}(q_0,q_1,q_2)\asymp_{c,C} B^3$.

A bound by $X/q+1$ does not suffice for large $B$. Put $H=BT-A$. Each $D_i$ divides $2H$, and their only possible common factor in pairs is a single two between $D_0$ and $D_2$. Hence
$$
 J=16H/(D_0D_1D_2)\in\mathbb Z,\qquad
 0<|J|\ll_{c,C} X/B^2,\qquad JA^2\equiv16\pmod B .
$$
The last relation follows by reducing modulo $B$ and cancelling $A$. For given $B,J$ there are $O_{c,C}(\tau(B))$ choices of $A$. For odd prime powers in $B$ the quadratic congruence has at most two roots since $A$ is a unit. At powers of two, after dividing out at most $16$, one has at most four roots modulo the reduced power and at most $16$ lifts per root. Use $|A|\ll_{c,C}B$. The equation for $J$ determines $T$. For every fixed $0<\epsilon<1$, the entire contribution with $B>Y$ is therefore
$$
 \ll_{c,C,\epsilon}X\sum_{B>Y} B^{-2+\epsilon}
 \ll_{c,C,\epsilon} X Y^{-1+\epsilon}.
$$
Take $Y=(\log X)^4$ and $\epsilon=1/4$.

For $B\le Y$, parametrize the progression by $T=T_0+qu$, $0\le T_0<q$. Select any five passing vertices and one actual form at each. The five integer affine forms of $u$ have nonzero slopes, pairwise distinct roots and coefficients $O_{c,C}(B^3)$.

Here is the upper sieve with its dependence on the coefficients. Omit primes up to $7$ and all primes dividing a slope or pairwise determinant. Their product $M$ is $O_{c,C}(B^{K})$ for an absolute $K$. At any remaining inert prime $p$, exclude the $5(p-1)$ residue classes modulo $p^2$ where one of the five forms has valuation exactly one. This is necessary for passing. On an interval of length $N\asymp_{c,C} X/q$, the counts at squarefree $d$ have main term
$$
 N\prod_{p\mid d}\frac{5(p-1)}{p^2}
$$
and error bounded by $5^{\omega(d)}d$ by the Chinese remainder theorem.

For detail, the Selberg upper bound with divisor support $d\le N^{1/10}$ is at most
$$
 \frac{N}{\sum_{d\le N^{1/10}} \mu^2(d)\prod_{p\mid d}g(p)}
 +O\left(\sum_{d\le N^{1/5}}15^{\omega(d)}d\right),
 \qquad g(p)=\frac{5(p-1)}{p^2-5(p-1)}.
$$
Here all the indices use only the retained inert primes. This is the ordinary Selberg square with local density $5(p-1)/p^2$ and minimizing coefficients of magnitude at most one. In the error, three choices per prime cover the pairs of indices with a given least common multiple. To bound the denominator below, expand $\prod_{p\le N^\sigma}(1+g(p))$ for a sufficiently small fixed $\sigma>0$. Under the normalized product its mean $\log d$ is at most $5\sum_{p\le N^\sigma}\log p/p\le(5\sigma+o(1))\log N$. Thus at least half the product lies below $N^{1/10}$ for $\sigma<1/100$. The prime harmonic sum in the inert class is $\tfrac13\log\log x+O(1)$ by fixed-field Chebotarev. Restoring the omitted primes to the product costs at most $O_{c,C,\epsilon}(B^\epsilon)$ for every fixed $\epsilon>0$, since $\prod_{p\mid M,\,p>7}(1+O(1/p))\ll_\delta M^\delta$ for every $\delta>0$. We obtain the upper bound
$$
 \ll_{c,C,\epsilon} B^\epsilon \frac{X}{B^3(\log X)^{5/3}} .
$$
There are $O_{c,C}(B)$ choices of $A$, boundedly many orders and boundedly many ways to choose the five sites. Summing over $B$ completes the proof. ∎

**Scope.** This argument treats proportional affine sites shared as whole integers up to rational scaling. A prime can also recur as a proper factor in unrelated values without this proportionality. The congruence for $JA^2$ need not hold for that form of sharing.
