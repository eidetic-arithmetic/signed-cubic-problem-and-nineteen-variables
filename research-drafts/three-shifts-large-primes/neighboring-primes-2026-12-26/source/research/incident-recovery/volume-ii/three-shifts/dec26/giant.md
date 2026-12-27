# Two completely clean sites with a prescribed site carrying a prime above the square root

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[One-exception profile inequality](../sign-profile.md) · [Earlier lower bound for a clean pair](../../Arithmetic-Records.tex#L856) · [Cubic trace and parity](cubic-trace.md)

Fix any permutation $i,j,k$ of the three positions. Write $X<t\le2X$, $t\equiv3\pmod{108}$, $g_i=3-i$, $n_i=(t-i)/g_i$, $L=\log X$. Write $I$ for the inert primes of $\mathbb Q(\sqrt[3]2)$ and $G$ for the other primes above three. An integer is clean if it has **no** inert prime divisor.

**Theorem.** Fix $\eta>0$ sufficiently small, then $\kappa>0$ sufficiently small, then $\delta>0$ sufficiently small. Put $Y=X^\delta$. There are $\gg_{\eta,\kappa,\delta} X/L$ distinct parameters with
$$
 n_i, n_j\ \text{both clean},\qquad
 n_j=a q,\quad q\ \text{prime},\quad X^{.51}<q\le X^{1-\eta},
 \qquad n_k\ \text{clean through }Y .                               \tag{1}
$$
The **entire** cofactor $a\ll X^{.49}$ is clean. For instance the big prime can be required at the middle site while the specified other clean site is the left one. Either positive or negative sign modulo three can be prescribed for each of the three residual integers after removing all primes through $Y$, independently.

Here is the quantitative profile statement. Use the [exact small parts $m_i$, their product $D$ and probability $\nu$](../sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites). Thus $\nu$ is the local law given simultaneous inert avoidance through $Y$, and each $m_i$ uses $G$ primes through $Y$ with their full powers. Put
$$
 w=X^{2/7},\qquad
 H=\frac X{108}\prod_{p\in I,\ p\le Y}(1-3/p)
                \prod_{p\in I,\ Y<p\le w}(1-2/p)\asymp_\delta X/L .
$$
Let $C(\mathbf m)$ count (1) at that exact profile. For every $A>0$,
$$
       \sum_{D\le X^\kappa}
        (.001 H\nu(\mathbf m)-C(\mathbf m))_+
                      \ll_{A,\eta,\kappa,\delta} X L^{-A}.             \tag{2}
$$
In particular outside profiles of $\nu$-mass $o(1)$ among these, the **set of actual primes** $q$ realized at each profile has reciprocal sum $\gg_{\eta,\delta}1$. There are consequently $\gg_{\eta,\delta} X^{.51}$ different names at each such profile.

The large prime can be split or a transposition. This argument does not control which of the two classes is realized. In contrast to the even outcome in the [trace calculation](cubic-trace.md), there is no allowance for two or more inert factors at $j$. The residual after removing $m_j$ can contain transposition primes here. Site $k$ may still have an inert divisor larger than $Y$.

## The cost of missing the large prime

Use the successive limits $X\to\infty$, $\delta\downarrow0$, $\kappa\downarrow0$, $\eta\downarrow0$. Errors denoted $o(1)$ below have this meaning. Use limiting upper and lower multipliers for sieving a dimension $d$ sequence at parameter $s$, denoted by $U_d(s),L_d(s)$. The [integer certificate](check_giant.py) gives the following strict bounds for the finite alternating sieve specified below:
$$
 L_{2/3}(7/2)>.99525,\qquad
 U_{1/3}(7/4)<1.05993,\qquad U_{1/3}(7/2)<1.00011 .                  \tag{3}
$$
Define
$$
 B=\frac{e^{\gamma/3}}{\Gamma(2/3)}(2/7)^{1/3}>.58958,
 \qquad
 E=\frac23\int_{.51}^1\frac{du}{u(1-u)^{1/3}}>.80265 .
$$
The proof pays for **every** input lacking the desired prime at $j$ or the clean condition there, using the complementary cost $U_{1/3}(7/2)-BE$. At $i$ the cost is $U_{1/3}(7/2)-B$. The resulting margin is
$$
 .99525-1.05993\big(2(1.00011)-.58958(1+.80265)\big)>.00165.          \tag{4}
$$

For the single-site calculation fix a site $l=i$ or $j$, $m=m_l$, $T=X/m$, and count $h=n_l/m$ in the induced interval and unit class modulo $108/g_l$. Require $h$ free of all primes through $Y$ and of inert primes through $w$. Use units
$$
           M_m=\frac{T}{108}\prod_{p\in I,\ p\le w}(1-1/p)
                              \prod_{p\in G,\ p\le Y}(1-1/p).
$$
The total upper multiplier is $U_{1/3}(7/2)+o(1)$ by the ordinary upper sieve on the inert primes at level $X^{1-3\kappa}$ and the fundamental lemma on $G$ at level $X^\kappa$. The CRT rounding errors are negligible uniformly since $T\ge X^{1-\kappa}$.

The clean mass in these units is $B+o(1)$ by [the rough clean count (4)–(5)](../sign-profile.md#one-site-masses-after-removing-the-small-primes) at remaining exponent $1-\log m/L$. The clean mass with a prime in (1) is $BE+o(1)$. Indeed remove this unique prime first. In each induced unit class on the remaining cofactor the same count is uniform since its exponent is at least $\eta-\kappa+o_X(1)$. The resulting factor at $q$ is
$$
           \frac{B}{q}(1-\log m/L-\log q/L)^{-1/3}
$$
up to a uniformly vanishing relative error in the indicated limits. Summing over $q\in G$ gives the integral by the prime theorem with density $2/3$. Truncating at $1-\eta$ costs $O(\eta^{2/3})$ in the final limit. This proves the two one-site costs above.

## Distributing the costs against both remaining tests

Allow arbitrary weights $0\le v_{\mathbf m}\le1$ on profiles with $D\le X^\kappa$. First impose the exact profiles and sieve $i,j$ through $w$, leaving $k$ sifted through $Y$. The mass is at least
$$
      (L_{2/3}(7/2)-o(1)) H\sum v_{\mathbf m}\nu(\mathbf m)
                   -O_A(X L^{-A}).
$$
Indeed impose divisibility by the three $m_l$, a single progression modulo $108D$. The remaining tests through $Y$ cost three exclusions at each inert prime, three at $G$ primes not dividing $D$ and one extra valuation test at a prime dividing $D$. Sieve these at level $X^\kappa$ by the fundamental lemma. Their product with the divisibility density restores the local factor of $H\nu$. For inert primes in $(Y,w]$ there are two forbidden classes. Apply the lower sieve at level $X^{1-3\kappa}$ and combine with the small-prime sieve by the [two-sieve inequality](../sign-profile.md#proof-of-the-profile-inequality). The summed CRT errors are $O(X^{1-\kappa+o_X(1)})$. The alternating sieve bounds for the shortened prime range are justified below.

Subtract failures at each of $i,j$ separately. For fixed $l,m$ as above charge $h$ if it fails the desired condition at $l$. For composite squarefree $h$ split the charge over all prime divisors $p$ with equal weights $1/\omega(h)$, writing $h=p b$. The coefficient is a sum of a bounded number of products of prime interval and class tests and bounded cofactor functions. Indeed use $1/(1+\omega(b))$, require $b$ rough through $Y$ and free of inert primes through $w$, and test whether $p$ and $b$ are clean and whether either contains a prime in the given interval. For the prime this last condition is the interval itself. Use this separated formula also when $p\mid b$ and discard the discrepancy on repeated prime factors. The latter cost $O(X^{1-\delta}+\sqrt X)$ in the original distinct parameters up to a constant depending on $\delta$, since the complete profiles are unique and $h$ is $Y$-rough. In each one-site mass at fixed $m$ their cost is likewise $O_\delta(T/Y+\sqrt T)$ before normalization.

The [marked estimate with exact profiles](../sign-profile.md#proof-of-the-profile-inequality) now applies as follows. The prime and cofactor are both at least $Y$, and all factors are units at the modulus primes since the moduli use only $G$ primes through $Y$ and inert primes through $w$. Put $R=D/m$. For the other two prescriptions and sieves the total modulus is at most $R X^\kappa X^{1/2-4\kappa}\le X^{1/2-2\kappa}$, below $T^{1/2}$ by a fixed power. Use level $X^\kappa$ through $Y$ and $X^{1/2-4\kappa}$ on the remaining inert primes through $w$. All the prescribed residues are units. At each total modulus the profile and sieve assignments including the extra prime powers have fixed divisor-power cost. The small-conductor estimate applies to $p$ separately on each of the boundedly many prime classes and intervals, with arbitrary logarithmic saving since $p>Y$. At larger conductors apply the primitive multiplicative large sieve to the separated prime and cofactor sums after Perron for the product interval, as in [the bilinear proof](../sign-transfer.md#transfer-for-a-bilinear-mark). The errors sum to $O_A(XL^{-A})$ for every $A$ after summing over $m$ with total harmonic cost $O(L)$.

On the remaining two sites the local costs through $Y$ are $2/(p-1)$ at inert primes and at $G$ primes not dividing $D$, zero at primes of $m$, and $1/p$ at primes dividing $R$ in addition to the prescription density $1/\varphi(R)$. Thus the normalized factors restore $H\nu$ exactly as in the cited profile proof. For $Y<p\le w$ inert only the other member of the chosen pair is tested. Its density is $1/(p-1)$, restoring $1-2/p$ together with the marked site's factor. Its upper multiplier is $U_{1/3}(7/4)+o(1)$. The small-prime multiplier is $1+o(1)$.

For $h$ prime charge everything. In its prescribed progression sieve for primality and inert avoidance on the other member of the pair through $X^{1/50}$, and for the full exact tests on the remaining sites through $Y$. This upper sieve has bounded dimension and level $X^{1/3}$. For $p\le Y$ the local product on the marked site replaces the two products in $M_m$ there by the same $1-1/p$, with the same local corrections on the other sites. Above $Y$ the marked-site survival product replaces inert avoidance through $w$ by primality through $X^{1/50}$. Its ratio to the old product is $O(\delta^{2/3})$ by Mertens, and truncating the other inert test at $X^{1/50}$ costs a bounded factor. Thus the prime-only mass is $O(\delta^{2/3} H\nu(\mathbf m))$ plus $O(X^{1/3+o_X(1)})$ per profile.

Combining the two charges with (3)–(4) gives the weighted lower bound with $.001$ in (2). Select weights supported on the profiles of positive deficit. To get each residual-sign assertion use the [independent limiting signs under $\nu$](../sign-profile.md#L33-L39) and $\mathbb E_\nu\log D=O(\delta L)$.

For the assertion about names, a given $q$ imposes one more class on the progression of step $108D$, leaving length $\asymp X/(Dq)\gg X^{\eta-\kappa}$. Keep the exact tests through $Y$ and the two inert tests through $X^{\eta/10}$, with $\delta<\eta/10$. An upper sieve of level $X^{\eta/3}$ bounds the count by $O_\eta(H\nu(\mathbf m)/q)$ including rounding, since the local product above $Y$ changes only by a bounded factor and $q>X^{.51}$. Summing over realized names and applying (2) gives the claim.

## Verifying the sieve constants

Use the [alternating recursion](../../Simultaneous-Cubic-Fibres/surface/surface.tex#L78) for $d=1/3,2/3$. It uses only the dimension in the survival product, the Selberg upper estimate and least-prime subtraction. Start with lower deficit $l=1$, upper excess $u=1/F_d(s/2)-1$ in the notation of [the Selberg distribution](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L72). Use six passes of
$$
  l\leftarrow\min(l,\mathcal Tu)\ (s>1),\qquad
  u\leftarrow\min(u,\mathcal Tl)\ (s\ge1),\qquad
  1+u(s)\leftarrow\min(1+u(s),s^{-d}(1+u(1)))\ (0<s<1),
$$
where $\mathcal T f(s)=s^{-d}\int_s^\infty f(v-1)\,d(v^d)$. Then $L_d=1-l$, $U_d=1+u$. The absolute error weights have bounded divisor-power cost at this fixed depth as in the [direct sieve](../../Simultaneous-Cubic-Fibres/direct/direct.tex#L74). At each fixed positive parameter the same bounds hold if the primes through $Y$ are omitted and then $\delta\downarrow0$. Indeed truncating the initial segment can only decrease the Selberg multiplier by thinning. On fixed compact ranges of the integration variable the subtracted primes remain above $Y$ in the successive limits. For the tail start at a fixed large parameter with the fundamental lemma, whose error times the polynomial survival ratio goes to zero with that parameter. In each fixed recursion one may first round parameters down on a fixed mesh, using the zero lower bound at the first cell above one and the Selberg bound at positive residual parameters. The upper growth at zero is integrable because $d<1$. This proves the asserted limiting bounds. The strict margins permit arbitrarily small losses in the levels.

[The certificate](check_giant.py) uses mesh $1/1600$ and integer scale $10^{12}$. It only needs $F_d(x)\ge C_0(d)\min(x,1)^d$, where $C_0(d)=e^{-\gamma d}/\Gamma(1+d)$, and $1-F_d(s/2)\le300e^{-3s/2}$ by the moment at three. The latter is checked from the power series for the Poisson log moment. The product and exponential remainders for $C_0$ are as in [the earlier certificate](../../Simultaneous-Cubic-Fibres/advance/certificate.py#L16). The left sums use decreasing functions and outward-rounded increments. For $s\ge15$ the initial upper excess is at most $600e^{-3s/2}$, and for $s\ge15$ the first updated lower deficit is also bounded by this expression by integrating the upper bound starting at $s-1\ge14$. The same estimates hold for every later iterate by monotonicity. Thus the unnormalized tail from 16 in each update is below $10^5(2.71)^{-24}$. Finally $B=C_0(-1/3)(2/7)^{1/3}$, and the first 32 positive terms of
$$
 E=(.49)^{2/3}\sum_{r\ge0}\frac{2(.49)^r}{3r+2}
$$
suffice for (4).
