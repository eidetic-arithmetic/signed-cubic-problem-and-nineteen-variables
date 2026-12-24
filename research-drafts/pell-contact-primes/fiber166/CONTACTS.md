# Simultaneous prime tests on the Pell candidates

## A bound before the square test

Start with integers $x,y,M$ with $xM=y^2-2$, $X\le |x|<2X$, $X\ge 2$. Use the [Pell coordinates](ORBITS.md#a-necessary-and-sufficient-orbit-test) and [two cubic readings](MIXED-LINES.md#2-proof)
$$
 u=3x-1,\quad k=x-3M,\quad q=3k+1,\quad d=k^2-24,
$$
$$
 R=x^3-2,\qquad S=2x^3+6xM+4-M^3,\qquad H=x^2-3y^2+M.
$$
Require $H>0$. The remaining test is $H=z^2$. Count triples, so for example different Pell origins for the same triple count once.

**Theorem.** Require $H$ to be a square in $\mathbb Z_p$ simultaneously at every prime dividing
$$
                         x M u q y R S k d .
$$
There are $O(X/(\log X)^{9/2})$ surviving triples. Testing only for a square modulo each such prime already gives this estimate. The sum of $1/|x|$ over survivors above $B\ge 3$ is $O((\log B)^{-7/2})$ by dyadic summation. The result uses neither isolation nor a surface height theorem. For just $u,q,R,S$ the exponent in the count is 2. In both statements arbitrary fixed bad primes can be omitted.

The [simple prime bound](../descent/contact-primes.md#what-the-primes-tell-us) forces many split contacts in logarithmic mass on $R$. The additional link here is
$$
 u y^2+xH=R,\qquad 9H+53=uq,\qquad
 RS=2(3y^2+H)^3-y^6 .
$$
In particular the *same* exceptional cubic roots govern both $R$ and $S$. This does not require knowing a proposed $z$.

## An empty level passes all nine tests

At $x=1286914$, take $y=222766$, $M=38561$. Then $q=3513694$ and $H=1507273609689$. The seed $(r,w)=(x+3M,2y)$ has $r^2-3w^2=d$ and $6w^2\le d$, so the exponent is zero in a balanced presentation. Both $R$ and $S$ are squarefree. The [exact check](check_contacts.py) verifies local squares at all 19 primes in the union including $2,3,53$, to arbitrary precision. The obstruction at 19 lies outside that union. There is no other solution at this level. The only roots of 2 modulo $x$ are $\pm y$, and $u(x-y)^2>R$ excludes the next possible magnitude.

This example is inside the [previously excluded range](POLAR.md#1-exterior-regions). It separates the tests logically. It does not give an unbounded family escaping them.

## Local calculation

On $Y:xM=y^2-2$ over $\mathbb F_p$ discard reductions where one of the nine readings vanishes and $H$ is a nonsquare. Omit finitely many bad primes throughout. Write $\chi$ for the quadratic character. The following table gives the number discarded on each row, divided by $p$, up to $O(p^{-1/2})$. Let $b_p$ count roots $a^3=2$ with $\chi(1/a-3)=-1$.

| Zero reading | Restriction | Contribution |
|---|---|---|
| $x$ | $y^2=2$, $H=M-6$ | $(1+\chi(2))/2$ |
| $M$ | $y^2=2$, $H=x^2-6$ | $(1+\chi(2))/2$ |
| $u$ | $x=1/3$, $9H=-53$ | $(1-\chi(-53))/2$ |
| $q$ | $9y^2=3x^2+x+18$, $9H=-53$ | $(1-\chi(-53))/2$ |
| $y$ | $H=(x^3-2)/x$ | $1/2$ |
| $R$ | $x=a$, $H=(1/a-3)y^2$ | $b_p$ |
| $S$ | $M=a(x+a)$, $y^2=a(x^2+ax+a^2)$, $H=(1/a-3)y^2$ | $b_p$ |
| $k$ | $y^2=x^2/3+2$, $H=x/3-6$ | $1/2$ |
| $d$ | $k^2=24$, $3y^2=(x-k/2)^2$ | $2\,\mathbf1_{\chi(6)=\chi(3)=1}$ |

Indeed $-S=\prod_{a^3=2}(M-ax-a^2)$, and on each line in the last row $H=(k+1/3)x-k/3-6$ is nonconstant. Nonrational components contribute only at intersections. In particular two conjugate lines of $S$ meet over the remaining cubic root $x$ with $M=-x^2$, so $y=H=0$ there. The displayed components are distinct and meet in boundedly many points. Smooth affine conics here have $p+O(1)$ points. For $y=0$ the character sum has squarefree quartic $x(x^3-2)$ after clearing a square. For $k=0$ weight the sum over $x$ by $1+\chi(x^2/3+2)$ and use the squarefree cubic character sum. These give the indicated errors by Weil's bound.

Every row has prime harmonic mean $1/2$, meaning its sum with weight $1/p$ through $L$ is $\tfrac12\log\log L+O(1)$. For $d$ use independence of the squareclasses 3 and 6. For $b_p$ put $K=\mathbb Q(a)$, $a^3=2$. The element $1/a-3$ is negative at the real embedding. Thus adjoining its square root doubles the degree. The count $2b_p$ is twice the number of degree-one primes of $K$ above $p$ minus the number of degree-one primes of the extension. Apply the prime ideal Mertens theorem in both fields. Higher residue degrees cost a bounded sum. No independence between the two cubic readings is assumed.

## Counting on one integral basis

Here are details ensuring that the local counts apply to a common integer triple. Use only the first basis in [Tangent §17](../../../research/tensor-galois/diophantine/Tangent-Tensors.tex#L3914-L3942). The form with Gram entries $x,y,M$ is primitive of discriminant 8, hence properly equivalent to $\operatorname{diag}(1,-2)$ by narrow class number one of $\mathbb Q(\sqrt2)$ (norm Euclidean, with a unit of norm minus one). Primitivity follows from the determinant and the impossibility of both diagonal entries even with $y^2\equiv2\pmod4$. Write the columns as $(a,c),(b,e)$ of determinant one. Multiplication by powers of $3+2\sqrt2$ and a sign makes $a\asymp T=\sqrt X$ positive and $|c|\ll T$: put the positive first embedding in $[2\sqrt{|x|},2(3+2\sqrt2)\sqrt{|x|})$ and use the norm. Since $H>0$ gives $|y|\ll X$, solving $ab-2ce=y$, $ae-bc=1$ gives $|b|,|e|\ll T$.

Over an odd finite field each Gram matrix has $p-\chi(2)$ such bases by the norm-one group (equal determinant gives isometry, and a reflection adjusts the sign). At most two bases have $a=0$ since $x=-2c^2$ then fixes $c$ up to sign and the other entries follow. Discard a bad matrix only when $a$ is a unit modulo the prime. Its resulting bad proportion $g(p)$ in $\mathrm{SL}_2(\mathbb F_p)$ is the table sum divided by $p$ up to $O(p^{-3/2})$.

For clarity count a containing box $A T\le a\le B T$, $|b|,|c|\le C T$ with $0<A<B$ fixed and $e=(1+bc)/a$. For squarefree $m$ and each prescribed determinant-one residue with $a$ invertible modulo $m$, the count is
$$
 \frac{(2CT)^2\log(B/A)}{\zeta(2)|\mathrm{SL}_2(\mathbb Z/m)|}
 +O_\epsilon(T^{3/2+\epsilon}).
$$
Indeed for each allowed $a$, impose $bc=-1\pmod a$ on the two progressions of step $m$. Completing the interval sums gives main term $(2CT/m)^2\varphi(a)/a^2$ and error $O_\epsilon(a^{1/2+\epsilon})$ by the Weil bound for Kloosterman sums. In detail the normalized Fourier coefficients on either progression, indexed after multiplying frequencies by $m$ modulo $a$, are $O(1/(1+|h|))$ at centered frequencies. For the nonzero pairs the extra factor $\gcd(h,j,a)^{1/2}$ costs at most $O(\tau(a)\log^2(2a))$ by summing over common divisors, including pairs with one zero frequency. Rounding the two lengths costs $O(1)$ per $a$. Finally expand $\varphi(a)/a=\sum_{l\mid a}\mu(l)/l$ and sum $1/a$ in the prescribed class. This gives $\log(B/A)/(m\zeta(2)\prod_{p\mid m}(1-p^{-2}))+O(\log(2T)/T)$ for the sum of $\varphi(a)/a^2$.

By CRT the simultaneous bad count for $m$ thus has multiplicative density $\prod_{p\mid m}g(p)$ and error $O_\epsilon(m^3 T^{3/2+\epsilon})$. Summing errors through $T^{1/20}$ still saves a power. The upper-bound fundamental lemma of the combinatorial sieve now applies at that level, sifting up to a sufficiently small fixed power of $T$. Its dimension is $9/2$ by the harmonic sums and $g(p)\ll1/p$. The Euler product is $\ll(\log T)^{-9/2}$, proving the claim.

## The missing bound

A first hit at height $X$ contributes only $1/X$ to the reciprocal sum. The tail estimate can accommodate that at arbitrarily large $X$. The [six private supports](SUPPORT.md#what-the-height-input-buys) and the [prime stream](PRIME-STREAM.md#1-the-answer-in-three-different-senses) likewise supply no upper cutoff for $q$. The open question is whether the common integer root can be forced or excluded beyond a computable level. Even complete local roots on these nine moving supports leave that step.
