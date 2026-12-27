# A unique transposition above the square root next to a clean integer

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Quadratic divisor comparison](cubic-trace.md#rough-complementary-divisors) · [A large prime on a clean pair](giant.md) · [Small parts](../sign-profile.md)

Write $X<t\le2X$, $t\equiv3\pmod {108}$, $g_i=3-i$, $n_i=(t-i)/g_i$, $Q_i=108/g_i$, $L=\log X$. Permute $i,j,k$ arbitrarily. Use $I,S,T$ for the inert, split and transposition primes of $\mathbb Q(\sqrt[3]2)$ above three, and $G=S\cup T$. Thus the character $\chi$ modulo three is negative exactly on $T$. Write $\rho$ for complete avoidance of $I$ and $R=1*\chi$.

**Theorem.** Fix sufficiently small $0<\kappa\le10^{-6}$ and then sufficiently small $\zeta>0$. Put $y=X^\zeta$. There are $\gg_{\kappa,\zeta} X/L$ distinct parameters with all these properties.

* $n_i$ is clean and $n_k$ avoids inert primes through $y$.
* The entire part $b$ of $n_j$ supported through $y$ is clean, $b\le X^\kappa$ and $\chi(b)=-1$.
* The squarefree quotient $n_j/b$ has **exactly one** transposition prime $p$, and $p>X^{.53}$.

Alternatively one can require $p>X^{.5005}$ and, simultaneously, a prime above $X^{.4}$ on the fully clean site $i$. The other factors of $n_j/b$ all have positive sign. They can still be inert. The assertion is compatible with a large inert obstruction on $k$.

## Detecting a single transposition

For $z=n_j/b$ define
$$
 D(z)=\frac1L\sum_{d\mid z}\chi(d)\log(z/d).
$$
If $z$ is squarefree with $\chi(z)=-1$, then
$$
 D(z)=\begin{cases}
 (\log p/L)R(z/p)&\text{if }p\text{ is its only transposition prime},\\
 0&\text{otherwise}.
 \end{cases}                                                       \tag{1}
$$
Indeed expand $\log(z/d)$ over the primes of $z/d$. Each resulting complementary sum $R(z/p)$ vanishes if any transposition remains. On the rough range $|D(z)|\ll 2^{2/\zeta}$. Repeated factors of $z$ cost $O(X/y+\sqrt X)$ distinct parameters, negligible at fixed $\zeta$.

Use successive limits $X\to\infty$, $\zeta\downarrow0$, $\kappa\downarrow0$. Write $V_A(u)=\prod_{3<q\le u,\ q\in A}(1-1/q)$ with $A=*$ for all primes and $C(a)=e^{-\gamma a}/\Gamma(1+a)$. Define
$$
 B=\sum_b\frac1b,\qquad
 J=\prod_{q\in I,\ q\le y}\frac{1-3/q}{(1-1/q)^3},
 \qquad
 M=\frac X{108}B C(-1/3)V_I(X)V_*(y)V_I(y)J,
$$
where $b$ ranges over the $G$-supported $y$-smooth numbers of negative sign through $X^\kappa$. Then $B\sim 1/(2V_G(y))$ in these limits. Under the geometric law proportional to $1/b$ before the sign and size restrictions, the sign mean tends to zero by the divergent harmonic mass of $T$ and $\mathbb E\log b=O(\zeta L)$. In particular $M\asymp\zeta^{-2/3}X/L$.

Let $A$ be the event that $n_i$ is clean, optionally also requiring a prime above $X^{.4}$ there. Write $\alpha$ for its limiting fraction among clean integers in the induced unit class and interval. Take $\alpha=1$ in the first case. Let $\mathcal U_A$ impose $A$, the sieve on $k$ and the stated exact restrictions on $b$. We prove
$$
                \sum_{t\in\mathcal U_A}D(z)=(\alpha+o(1))M.           \tag{2}
$$

### The complementary sum

With the smooth $H_1(x)+H_1(1/x)=1$ of [the rough complementary divisor estimate](cubic-trace.md#rough-complementary-divisors), the exact negative sign gives
$$
 D(z)=\frac{\log z}L+
 \sum_{d\mid z,\ d>1,\ P^-(d)>y}\chi(d)H_1(d/\sqrt z)
                     \frac{\log z-2\log d}L .                        \tag{3}
$$
Indeed use $\chi(z/d)=-\chi(d)$ to pair the two logarithms. The constant term is $1+O(\kappa+1/L)$. The remaining sum contributes $o(M)$ on $\mathcal U_A$ by exactly the comparison for (7) there. Here are the changes in that comparison.

Insert the [subpower transposition divisor](multiplicative.md#reading-all-but-one-prime-and-choosing-the-table-at-the-erased-prime) on $i$ with its reciprocal multiplicity. Its exceptions on the three small sieves are $o_\zeta(X/L)$. The extra condition on $i$, if present, is read on the cofactor alone. In (6) of [the quadratic comparison](cubic-trace.md#positive-mass-for-the-quadratic-divisor-weight) the bound on the unsigned polynomial gap still holds since the restriction decreases it and the upper estimate there already sums over both signs. The rough divisor sum in (3) is bounded by $O(2^{2/\zeta})$ even on the expanded tests. This loss is absorbed by the gap $O(\exp(-c\kappa\zeta^{-1}\log(1/\zeta)))$ at fixed $\kappa$. The new logarithmic factors separate as bounded weights in $d,b$ and $n_j$. In the last one replace $\log n_j$ by $\log(g_i n_i/g_j)$ up to $O(1/X)$, separating the two factors of $n_i$. All diagonal, overlap and nonzero phase estimates there are unchanged for these bounded factors. After replacing $\mathbf1_{d\mid z}$ by $1/d$, the sum is negligible by partial summation in the largest prime of $d$ as there, including $\log d/L$ in the smooth weight. This proves the assertion about the nonconstant terms.

### Normalizing the constant term

We give the precise principal product since its constant matters. As in (6) of the same proof, use level $X^\kappa$ for the tests on $z,n_k$, after imposing $b\mid n_j$. The subpower marked estimate gives total error $O_C(XL^{-C})$ for every fixed $C$, including the optional restriction. The principal sum over integers $n=n_i$ satisfying $A$ has factor
$$
 \frac{\mathbf1_{(n,b)=1}}{\varphi(b)}
 \prod_{3<q\le y}(1-h_q),\qquad
 h_q=\begin{cases}
  2/(q-1)&q\in I,\\
  1/q&q\mid b,\\
  0&q\mid n,\\
  1/(q-1)&\text{otherwise}.
 \end{cases}
$$
The fundamental lemma gives vanishing relative errors. The divisor insertion can be dropped in the principal sum as well. Its omitted part has vanishing fraction of the clean mass, by the one-site sieve, and the product after normalization below has bounded second moment.

Divide by $V_*(y)V_I(y)J/b$. The inert factors cancel. At $q\in G$ the resulting factors are
$$
 \frac{\mathbf1_{q\nmid n}}{1-1/q}\quad(q\mid b),
 \qquad
 \frac{1-\mathbf1_{q\nmid n}/(q-1)}{1-1/q}\quad(q\nmid b).
$$
For any fixed finite set of such primes, divisibility under $A$ has the independent limiting probabilities $1/q$. Indeed removing a fixed allowed divisor changes the unit class and dilates the interval by a constant. Both the [clean mean](../../Arithmetic-Records.tex#L653) and the optional prime calculation below apply unchanged. Each displayed factor therefore has limiting mean one and so does their finite product, uniformly in $b$.

For detail on the tail take $n$ first under the clean law and $b$ independently with mass $1/(bB)$. Products of the factors are bounded by $J_c(n)J_c(b)$, where $J_c(w)=\prod_{q\mid w}(1+c/q)$ for an absolute $c$. All fixed moments are bounded, for $n$ by the [squarefree expansion](cubic-trace.md#positive-mass-for-the-quadratic-divisor-weight) there and for $b$ by the geometric law. The chance of a shared prime above $H$ is $O(1/H)+o_X(1)$ by the union bound, since $q\le y$ and each divisibility probability is $O(1/q)$. Outside that event the absolute log of the tail product is at most a constant times
$\sum_{q>H}(q^{-2}+(\mathbf1_{q\mid n}+\mathbf1_{q\mid b})/q)$, of expectation $O(1/H)$. Thus the tail changes the mean by a vanishing amount by uniform integrability. The optional restriction only decreases absolute errors. This proves $\#\mathcal U_A=(\alpha+o(1))M$ and hence (2).

## The price of a short transposition

For $.25\le a\le .53$, the part of (2) with $p\le X^a$ in (1) is at most
$$
 (K(a)+o(1))M,\qquad
 K(a)=\frac{2\pi}{3\sqrt3}
 \left(3^{1/3}\int_0^{1/4}(1-v)^{-1/3}\,dv+4^{1/3}(a-1/4)\right).   \tag{4}
$$
We keep complete cleanliness at $i$ for the upper sieve but drop its optional prime test. We use two levels of distribution, with a change at $v=\log p/L=1/4$.

### A norm in a progression

Fix $b$ and $p\in T$, $y<p\le X^a$. Write $z=p h$ and $H=X/(bp)$. The height condition puts $h$ in an interval of length $H/g_j$ in the unit class $(bp)^{-1}\bmod Q_j$ of positive sign. Majorize by counting with weight $R(h)$, requiring roughness of $h$ through $y$. For the moment impose the inert tests at $i,k$ only through $y$. The expected main term is
$$
          U_{bp}=\frac{2X}{108bp} V_*(y)V_I(y)^2 J.                  \tag{5}
$$
In fact the mass is $(1+o(1))U_{bp}$ uniformly. To see this, use the Eisenstein norm $N(x)=x_1^2-x_1x_2+x_2^2$ with weight $1/6$ on all representations. For units modulo six this counts $R(h)$. Before the small sieve the area and class factor give $2L_6 X/(108bp)$ with $L_6=L(1,\chi)(1-\chi(2)/2)$. For instance $L(1,\chi)=\pi/(3\sqrt3)$, and a unit norm in the required class has $3\cdot2^{e-1}$ preimages modulo $2^e$ and $2\cdot3^f$ modulo $3^f$ for $2^e3^f=Q_j$, by nonsingular lifting from $2$ and $3$.

For every prime $q>3$ a prescribed nonzero norm has proportion $(1-\chi(q)/q)/q$, and the proportion avoiding zero is $(1-1/q)(1-\chi(q)/q)$. At inert primes $q\le y$ the tests on $i,k$ each exclude one further distinct nonzero norm since $bp$ is a unit there. Consequently the full local product through $y$ equals
$$
  V_*(y)V_I(y)^2J\prod_{3<q\le y}(1-\chi(q)/q).
$$
The last factor tends to $1/L_6$. Apply the fundamental lemma at level $X^\kappa$ as in [the lattice estimate](cubic-trace.md#exact-tests-and-the-lattice-upper-bound). Its elementary boundary error is negligible uniformly since $H\ge X^{.47-\kappa}$.

### Up to the quarter power

Assume now $p\le X^{1/4}$. For the remaining test on $i$ use squarefree products $d$ of inert primes above $y$. The condition $d\mid n_i$ prescribes a unit norm modulo $d$. The relative density is
$$
                 g(d)=\prod_{q\mid d}((1-1/q)/q).
$$
Smooth the interval for $h/H$ from above with an arbitrarily small fixed excess in its integral. For any one residue of $x$ modulo $m=Q_j s$, where $s\le X^\kappa$ is the small sieve index, the nonconstant terms of Poisson summation modulo $md$ contribute
$$
                          \ll d^{1/2+o(1)} .                          \tag{6}
$$
Indeed the transform of the unit norm fibre at frequency $c$ is bounded by $d^{1/2+o(1)}(c_1,c_2,d)^{1/2}$. At a prime factor impose the norm by additive characters. For a nonzero dual vector the zero multiplier gives zero, and completing two quadratic squares at the other multipliers gives a Kloosterman sum with one parameter a unit. Apply Weil and use the trivial bound at the zero vector, then CRT. Scaling the smooth lattice weight leaves the prefactor $H/(md)^2$ and decay $(1+|c|/U)^{-4}$ with $U=md/\sqrt H$. The sum of this decay times $(c_1,c_2,d)^{1/2}$ over $c\ne0$ is $O(U^2\sum_{r\mid d}r^{-3/2})$ by summing over $r\mid c_1,c_2,d$. This proves (6).

Even all $m^2$ residue classes and all $s$ allow level
$D=H^{2/3}X^{-10\kappa}$ for $d$ with divisor-power weights. The total error is $O(X^{3\kappa+o(1)}D^{3/2})=o(H L^{-C})$ for any fixed $C$. The small upper sieve can therefore be multiplied by the Selberg upper square at this level. The small sieve main factor is as in (5), up to its vanishing error and the arbitrary smoothing loss.

The [Selberg denominator calculation](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L72) gives an upper bound
$$
 (1+o(1))U_{bp}\frac{V_I(X)}{V_I(y)}
                  \frac{((1-v)/3)^{-1/3}}{C(1/3)}.                 \tag{7}
$$
Indeed use primes $y<q\le X$ in the denominator with log cutoff $\log\sqrt D/L$. The survival product is $(1+o(1))V_I(X)/V_I(y)$ since $g(q)=1/q+O(q^{-2})$. As $\zeta\downarrow0$ the law of the independent selected log sizes tends to the Poisson sum of intensity $du/(3u)$ on $(0,1]$. Its distribution function at $0<x\le1$ is $C(1/3)x^{1/3}$, and the cutoff differs from $(1-v)/3$ by $O(\kappa)$. Continuity on a compact interval gives uniformity. We let the smoothing excess tend to zero.

### Above the quarter power

For $X^{1/4}<p\le X^a$ we prove the sum of (7) with $((1-v)/3)^{-1/3}$ replaced by $4^{1/3}$, including the weights $\log p/L$. This time distribute $ph$ as a bilinear product for each $b$. Use $p\in T$ with the indicated weight and $h$ rough through $y$ with weight $R(h)$. Both lengths exceed $X^{.24}$ and the latter coefficient is bounded in terms of $\zeta$. Split into the finitely many unit classes modulo $Q_j$. The [marked estimate with the principal term restricted to units](../sign-transfer.md#transfer-for-a-bilinear-mark) applies through $X^{1/2-4\kappa}$, with arbitrary logarithmic saving relative to $X/b$. Its small conductor bound uses the fixed prime class on $p$ with partial summation. All distribution moduli are composed of inert primes, and the large sieve on imprimitive multiples just restricts $h$ to units there. The total multiplicity per $ph$ is bounded at fixed $\zeta$, so the same Cauchy insertion of divisor powers applies. The errors sum over $b$ at harmonic cost $O(L)$.

Apply a small upper sieve through $y$ at level $X^\kappa$ on $i,k$ and the Selberg upper square at level $X^{1/2-5\kappa}$ on $i$ above $y$. In the principal term for fixed $ph$, the small densities are $2/(q-1)$ and the larger densities $\mathbf1_{q\nmid h}/(q-1)$. For the larger ones use Selberg coefficients chosen for $1/(q-1)$. Removing the primes dividing $h$ changes the expanded main term by $o_\zeta(1)$ in absolute value, uniformly. Indeed each has size above $y$ and the sum of absolute coefficient times density over indices divisible by any such prime is $O_\zeta(L^C/y)$ for some fixed $C$ by the divisor-power bound. The Selberg multiplier relative to $V_I(X)/V_I(y)$ is now $(4^{1/3}+o(1))/C(1/3)$.

The initial mass for each $p$ before the small tests on $i,k$ is $(1+o(1))2X V_*(y)/(108bp)$ by the same norm count as (5), imposing only roughness. The small survival product $\prod_{q\le y,\ q\in I}(1-2/(q-1))=V_I(y)^2J$ restores (5). This proves the claimed second bound.

Finally multiply by $\log p/L$, sum the two bounds and divide by $M$. The prime theorem on $T$ gives $dv/2$ for $\sum_p(\log p)/(pL)$, cancelling the two in (5). The remaining prefactor is
$$
 \frac1{C(-1/3)C(1/3)}
       =\Gamma(2/3)\Gamma(4/3)=\frac{2\pi}{3\sqrt3}.
$$
This proves (4).

## The margins

For a prime threshold $X^c$, $c=.4$, define
$$
 E(x)=x^{2/3}\sum_{r\ge0}\frac{2x^r}{3r+2}.
$$
The [clean prime calculation](giant.md#the-cost-of-missing-the-large-prime) and inclusion-exclusion give the optional fraction in (2) as
$$
 \alpha=E(1-c)-\int_c^{1-c}
            \frac{E(1-c/(1-u))}{3u(1-u)^{1/3}}\,du.                  \tag{8}
$$
There are at most two such primes. Removing one has intensity $2\,du/(3u(1-u)^{1/3})$ relative to the clean count. For the unordered pair divide by two and repeat the same first moment with threshold exponent $c/(1-u)$ on the remaining integer. The ranges where the remaining cofactor has size below $X^\epsilon$ can first be omitted, with error $O(\epsilon^{2/3})$ by summing the last prime against the clean reciprocal bound as in [the one-site masses](../sign-profile.md#one-site-masses-after-removing-the-small-primes). Prime squares here are negligible. This proof works on any fixed unit class and with endpoints rescaled by fixed positive factors.

The [integer check](full-check-transposition.py) gives
$$
 K(.53)<.995,\qquad K(.5005)<.938,\qquad \alpha\text{ in (8)}>.939.
$$
Subtract (4) from (2). Each alternative leaves a strictly positive lower bound in units $M$. By (1) the multiplicity is bounded at fixed $\zeta$. This proves both assertions for distinct parameters. ∎
