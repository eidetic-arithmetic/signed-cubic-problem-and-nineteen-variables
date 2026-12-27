# Counting integral values over the coefficient curves

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The theorem and the coefficient surface](cubic-selections.md#what-is-counted)

Keep [the notation of (1)–(5)](cubic-selections.md#measuring-coincident-roots). A base point is denoted by $y\in B(\mathbf Q)$, with $s(y)\ne0$. Use the same primitive integral scaling for all six entries and $x$, and put
$$
 M=\max_i(|b_i|,|c_i|),\qquad
 A=\log\max(1,|x|/M),\qquad F(x)=x^3-6h_0x+d_0 .
$$
Let $h$ be a height at $y$ of degree one, the ordinary logarithmic height for $\mathbf P^1$. We use
$$
              \log M=d h+o(h)
$$
and the analogous statement for any fixed divisor with its degree. These are the curve height comparisons, with bounded errors in genus zero. In genus one the errors are $O(\sqrt{h+1})$ by the height pairing. In what follows, bounded-height base points can be put aside. Displays using $o(h)$ allow bounded terms.

For large $h$ at most one real zero $P$ of $s$ is close to $y$. Use disjoint fixed small neighborhoods. Write $\lambda$ for the positive part of minus the logarithm of local distance to this zero and $m,w,\delta$ for its multiplicities. Off the neighborhoods take $\lambda=0$ and omit all terms containing it. Thus
$$
             \log |s(y)|=3dh-m\lambda+o(h).                       \tag{7}
$$
Here $s(y)$ is the primitive-scale **value**, with no removal of contents. For $B=\mathbf P^1$ one has $\lambda\le a_P h+o(h)$, by the integer determinant at a rational point and Roth's theorem at an irrational one. For an elliptic base $\lambda=o(h)$. Indeed apply [OpenAI's Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L251-L280) on the curve with the reduced divisor of all zeros of $s$ and $S$ containing infinity. The canonical height term is bounded and the finite truncated count is at most the divisor height minus the archimedean proximity plus a bounded error. The exceptional points form a finite set for each tolerance.

## What integrality buys at every prime

In local coordinates over a zero $P$, let $e$ be the order of approach on the base at a finite prime, normalized by $\operatorname{ord}_p p=1$. Outside a fixed finite set use integral smooth models, separated zeros and a local frame for $L$. The primitive normalization is a unit change from this frame. The three roots of $F$ in the frame are the three negative conjugates of $b_0\rho+c_0\rho^2$. The condition $s(y)\mid F(x)$ forces $x$ to agree with at least one root to order $\ge w_P e$.

Indeed the sum of the orders of the differences is at least $m_P e$. Off the nodes at most one order is positive. Over a node at most two are positive. If $w_P=\delta_P$, their maximum suffices. Otherwise their minimum is at most $\delta_P e$ by the [order of contact](cubic-selections.md#measuring-coincident-roots). At a bad prime the same argument holds up to an additive bounded loss. To see this, work in a finite splitting field. Near each zero use a uniformizer and a regular frame. A nonzero local function of order $j$ has valuation $je+O(1)$ there. The six entries have no common zero so the change to primitive coordinates has bounded valuation. Away from the zero neighborhoods the denominator has bounded valuation by compactness. This also handles zeros not defined over the local field of the base point.

Consequently for a fixed $y$ all possible integers $x$ are in at most $\exp(o(h))$ residue classes for a common modulus $N_y$ satisfying
$$
                \log N_y=(d+C)h-w\lambda+o(h).                   \tag{8}
$$
In detail, use the product of $p^{w_P e}$ at the good primes with positive contact. Their exponents are integral after excluding the ramified primes. At a bad prime round the corresponding exponent down after subtracting a fixed sufficiently large bound and truncate at zero. For any one choice of a nearby root the ordinary integers in the resulting ball belong to at most one class. At the good primes there are at most three choices per prime dividing $s(y)$, which costs $\exp(o(h))$ by (7) and the elementary divisor bound. The fixed bad primes cost only a constant. The sum of the local logarithms is the finite part of the height of $W=\sum w_P P$ up to bounded error, proving (8).

On the real axis $|F(x)|\le X|s(y)|$ puts $x$ in at most three intervals of length at most $2(X|s(y)|)^{1/3}$, by the closest root. Combining with (7) and (8), the number of possible integers at this base point is at most
$$
 \exp(o(h))\left(1+X^{1/3}\exp\{-Ch+(w-m/3)\lambda\}\right).
                                                                    \tag{9}
$$
The first summand requires a separate height bound. Summing it without using the congruences again would lose control of the infinitely many coefficient choices.

## Extracting the same congruence in the canonical class

Compactify the total line bundle $L$ to a ruled surface $Y$ with infinity section $E$ and projection $\pi$ to $B$. Its canonical class satisfies
$$
                 K_Y+E=-E+\pi^*(K_B-L).
$$
This follows by the fibre coordinate differential, with double pole at infinity and cotangent transition $L^{-1}$. The height of $E$ at our points is $A+O(1)$. Indeed the infinity local height is the positive logarithm of the size of the fibre entry relative to the maximum of the six sections. The primitive integral normalization makes every finite contribution zero, up to bounded model errors.

Include as boundary $E$ and the reduced fibres over the zeros of $s$. Over each such $P$, blow up along each root section of $F$, starting at its intersection with the fibre. Continue along its strict transform for a total of $w_P$ blowups on that path. Coincident centers are blown up just once. These are successive point blowups, with no new centers on the strict transform of the initial fibre after the first step. A section is transverse to the current fibre component at its center and avoids the preceding crossing, as is seen by dividing the difference from the section by the base uniformizer. The construction is invariant under Galois, so it descends. On the resulting smooth projective surface $Y'$ take **only the strict transforms** of the boundary, forming $D$. The distinct strict fibres are disjoint and each meets infinity transversely, so this is a simple normal crossings divisor.

Relative to the pullback of the old log canonical class, the first exceptional curve has coefficient zero. Each next step on a path increases this coefficient by one. In terms of total transforms this adds one copy of the exceptional divisor of each step after the first. Denote the resulting effective sum by $J$. At a finite good prime the root agreement through order $w_P e$ makes the point avoid the strict fibre and gives at least $(w_P-1)e$ in $J$. For example in the local coordinate $l$ on the base and fibre difference $v$ from a chosen section, the successive coordinates are $v/l^j$. In each of the first $w_P$ steps the new exceptional divisor contributes $e$ in its total transform. At bad primes the lower bound loses at most a constant by the same argument with bounded coordinate errors. Alternatively, the sum of the first $j$ exceptional total transforms on this path up to evaluation of contact is measured by $\min(je,\operatorname{ord}_p v)$, the order of $(l^j,v)$. This calculation uses local Weil functions and remains valid up to bounded terms at the fixed bad places.

At the real place let $r$ be the maximum of the positive parts of the negative logarithms of distances to the three roots in the local frame. With $\lambda=0$ set the gain below to zero. Otherwise $J$ contributes at least
$$
             G_\infty=\min((w-1)\lambda,(r-\lambda)_+)
$$
up to bounded error, by the same local chart calculation. Complex roots are allowed when evaluating the local functions over a splitting field. The finite contributions to $J$ give the finite part of the height of $W-\operatorname{rad}(\operatorname{div}s)$ as a lower bound up to $O(1)$. Thus
$$
 h_{K_{Y'}+D}\ge
  -A+(C+2g-2)h-(w-1)\lambda+G_\infty+o(h).                         \tag{10}
$$

Apply [OpenAI's effective truncated Vojta inequality](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L251-L280) on $Y'$ with degree bound one and with the bad primes excluded. At every good prime the strict fibre is avoided as just shown. So is infinity by integrality of $x$. The truncated count is zero. A big height for the error is $O(h+A+1)$ by pulling back a sufficiently positive twist of $E$ from $Y$. For any fixed tolerance $\theta>0$, outside a fixed proper closed subset we obtain
$$
       (C+2g-2)h\le A+(w-1)\lambda-G_\infty+
                        O(\theta(h+A))+o(h).                      \tag{11}
$$
The constants multiplying $\theta$ can be fixed independently of the tolerance. Its additive constant is absorbed in $o(h)$.

We need both the size and the local cancellation in $F/s$. Uniformly for $3<t\le X$,
$$
                     3A+(w\lambda-r)_+\le\log X+O(1).             \tag{12}
$$
For large fibre coordinate the monic cubic has size comparable to its cube in the local frame. For a bounded coordinate its negative log size is at most $r+\delta\lambda+O(1)$ if $w>\delta$, since the second closest root has that contact bound and the third stays separate. If $w=\delta$ use $2r+O(1)$ instead when $r\le w\lambda$. When $r>w\lambda$ and $A$ is bounded the assertion follows from $t>3$. This proves (12), also off the chosen neighborhoods. Since
$$
             (w\lambda-r)_++3G_\infty\ge(w-1)\lambda ,
$$
we get the required bound
$$
 \log X\ge 3(C+2g-2)h-2(w-1)\lambda
              -O(\theta(h+\log X))-o(h).                         \tag{13}
$$
In particular a repeated zero is paid for to its full required order at finite places. At infinity the loss depends on the closest real zero only.

## The count on the base

On an elliptic base $\lambda=o(h)$ and $C>0$ by [the degree estimate](cubic-selections.md#measuring-coincident-roots). Thus (13) gives $h=O(\log X)$ for small enough tolerance. There are at most polynomially many such points in $\log X$ by the Mordell–Weil theorem and the positive definite canonical height on the free part. The sum of the first terms of (9) is $X^{o(1)}$. The coefficients of $X^{1/3}$ in the second terms are summable over **all** base points and their sum over $h\ge R$ is exponentially small in $R$, since the number of base points with height at most $h$ is polynomial in $1+h$.

On the rational base set $b=\lambda/h$, taking $b=0$ off the neighborhoods. For $0\le b\le a_P$ the linear function
$$
                    D(b)=3(C-2)-2(w-1)b
$$
is positive and satisfies $D(b)>3(2-b)$. Indeed this holds at zero and at the other endpoint by [the real-point bound (5)](cubic-selections.md#the-cost-at-the-real-point). The minimum gap over our finitely many intervals is positive. The actual $b$ exceeds the allowed range by at most $o(1)$. Thus first $h=O(\log X)$ by (13), with the implied factor uniform as $\theta$ decreases. Since $(2-b)/D(b)$ is uniformly below $1/3$, choosing a sufficiently small fixed tolerance gives, for some $\gamma>0$,
$$
                    (2-b)h\le(1/3-\gamma)\log X+O(1).             \tag{14}
$$

Group heights and proximities into intervals of length one. Each such box contains at most $O(1+\exp(2h-\lambda))$ rational base points. In a bounded chart their mutual spacing is at least a constant times $\exp(-2h)$ by the integer determinant. There are $O((1+\log X)^2)$ relevant boxes. By (14) the first terms in (9) now cost $O(X^{1/3-\gamma/2})$ in total. For the second terms use
$$
 C-(w-m/3)b
 \ \ge\ C-\tfrac23 w b
 \ \ge\ (2-b)+2-\tfrac23 b
$$
on the allowed range, by $D(b)\ge3(2-b)$. Thus the exponential weight in (9) more than pays for the number of points in a box. Since $2-2b/3\ge2/3$ on that range, the coefficients of $X^{1/3}$ in (9) sum to $O(\exp(-\kappa R))$ over **all** $h\ge R$ for some $\kappa>0$. This last calculation uses no exclusion from (13).

## What about the exceptional curves?

A vertical component contributes at most the fixed-coefficient bound. On the normalization of a nonvertical exceptional curve the formula (1) gives a rational function $t$. Ignore constant functions and the finitely many points lost in normalization or definition. We can work on a geometrically integral component over $\mathbf Q$, since distinct conjugates meet in a finite set. On its function field one has
$$
                      t/(t-1)=N_{K/\mathbf Q}
                 \left(\frac{x+b_0\rho+c_0\rho^2}
                             {x+b_1\rho+c_1\rho^2}\right).
$$
Here the norm is taken after extending constants. The degree of $t$ is at least three. Otherwise every closed point above zero has degree one or two, so the constant cubic field remains a field of degree three over its residue field. The order of a norm there is divisible by three, impossible for a zero in a fibre of degree at most two.

By Siegel's theorem integral values at rational points are finite unless the normalization is rational with at most two geometric poles of $t$. For clarity, the map to the affine line obtained by deleting the poles is finite. Integral $t$ therefore makes the point integral outside a fixed finite set in affine coordinates, by monic equations. One may instead use [OpenAI's Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L251-L280) on the normalization with the reduced pole divisor whenever the log canonical degree is positive.

On a rational curve with a rational point write $t$ as a quotient of coprime homogeneous forms of the same degree in primitive integer coordinates. The denominator divides a fixed nonzero integer at integral values, by the two homogeneous Bézout identities with powers of the coordinates on the right. With one pole, send it to infinity. The rational parameter has bounded denominator and the polynomial has degree at least three, giving $O(X^{1/3})$ values. With two rational poles each of two independent linear forms is bounded, giving finitely many possibilities. With two conjugate poles a fixed irreducible quadratic form has one of finitely many nonzero integer values. Parameter height is polynomial in $X$ by the height formula for a map of projective lines. The quadratic norm equation in this range has $O(1+\log X)$ solutions by ideal factorization and the unit theorem.

It follows that, up to $O(X^{1/4})$ outputs, all exceptional curves give values of finitely many **cubic polynomials** on rational arguments. Each belongs to the extended class. Apply the same norm argument to $(t-i)/(t-j)$ at each point above $i$. Every factor of degree one or two must occur to order divisible by three, and a simple cubic factor must give the cubic field $K$. This proves the assertion.

Together the estimates have the following consequence, used in [summing over the polynomials](selection-asymptotic.md#the-series). For any fixed $\sigma>0$ there is $\eta>0$ such that, apart from $O(X^{1/3-\eta})$ integers and values of the finitely many extended cubics just identified, every integer counted by the theorem is obtained with $M\le X^\sigma$. Indeed $\log M=d h+o(h)$ on each of the finitely many base curves. The summability of the coefficients of $X^{1/3}$ in (9) also holds with a power saving in the lower cutoff on $M$, including for base points in the projections of the exceptional curves.
