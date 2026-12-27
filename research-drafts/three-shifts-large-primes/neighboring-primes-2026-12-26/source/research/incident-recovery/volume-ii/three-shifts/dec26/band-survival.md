# Where a common transposition-prime count would have to change

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The strict problem](HANDOFF.md) · [Pouly on the initial distribution](affine-tails.md#direct-deduction-from-pouly) · [A different test below the square root](tail-marginals.md) · [Finite checks](check_band_survival.py)

Choose an arbitrarily small positive exponent. One can test the strict lower bound using a **single count of ordinary primes in one interval below that power**, summed over all three shifts. The count needs only the class two modulo three. The cubic tests occur on a separate, arbitrarily shorter initial interval. All three multiplicative weights can be identical and arbitrarily close to one on the sifted rows.

There is a version testing only the new forbidden residue at one prime at a time. It starts with a positive density given by Pouly. If the strict lower bound fails, then at a set of inert primes going to infinity there is a fixed total excess over the sum of the three **actual one-site** predictions, while the population being followed still has its natural size. This holds for every choice of the short interval below. All moments of order less than the indicated integer $k$ have negligible total excess, even in absolute value.

## The two intervals

Use $X<t\le 2X$, $t\equiv 3\pmod{108}$, $n_i=(t-i)/(3-i)$ for $i=0,1,2$, $L=\log X$, $D=X/108$. Write $I$ for the inert primes outside six in $\mathbb Q(\sqrt[3]2)$ and $T$ for the primes outside six congruent to two modulo three. In particular $T\cap I=\varnothing$. Define
$$
 V(y)=\prod_{p\le y,\ p\in I}(1-3/p),\qquad
 A_y(t)=\mathbf1_{p\nmid n_0n_1n_2\ (p\le y,\ p\in I)} .
$$
Use $V(p-),A_{p-}$ for the versions with the endpoint excluded. We have $V(y)\asymp1/\log(2y)$ by fixed-field Mertens. Write $C_X=\sum_t A_{2X}(t)$.

Fix **any** integer $k\ge 2$, then a sufficiently small constant $\delta>0$. Set
$$
 Y=X^\delta,\quad a=(1-\delta/2)/k,\quad b=(1-\delta/4)/k,
 \qquad \mathcal P=T\cap (X^a,X^b].
$$
Take $\delta<1/(10k)$. Let $R_i$ count distinct primes in $\mathcal P$ dividing $n_i$ and put $R=R_0+R_1+R_2$. Define
$$
 m=\tfrac12\log(b/a),\qquad
 \mu=(m^k/k!)^3\asymp_k\delta^{3k}.
$$
All three integers have $R_i\le k$ for large $X$, since $(k+1)a>1$. When $R_i=k$, the product of the counted primes leaves a cofactor $\le 2X^{\delta/2}<Y$. It follows that
$$
                   A_Y(t)\mathbf1_{R=3k}\le A_{2X}(t).             \tag{1}
$$
There are no tests of primes between $Y$ and $X^a$, or beyond $X^b$. Taking $k=3$ already puts the entire test below the cube root.

Use the polynomials
$$
 P_y(z)=\frac{1}{D V(y)}\sum_t A_y(t) z^{R(t)},\qquad
 \Delta_p(z)=\frac{1}{D V(p-)}
  \sum_t A_{p-}(t)z^{R(t)}
            \left(\frac p3\mathbf1_{p\mid n_0n_1n_2}-1\right)
                  \quad(p\in I,\ p\le Y).                          \tag{2}
$$
Thus $P_{p-}-P_p=3\Delta_p/(p-3)$. The count weight is the product over the three sites of **the same** multiplicative function $z^{\#\{q\in\mathcal P:q\mid n\}}$. At $0<z<1$ the product is positive and at least $z^{3k}$. One may also use $|z|=1$.

For the one-site reference let $A_{i,y}$ test the same inert primes just on $n_i$, put $v(y)=\prod_{p\le y,\ p\in I}(1-1/p)$ and set
$$
 Q_{i,y}(z)=\frac{1}{D v(y)}\sum_t A_{i,y}(t)z^{R_i(t)},\quad
 Q_y=\prod_i Q_{i,y},\quad B_y=P_y-Q_y,\quad
 E_p=\frac{p-3}{3}(B_{p-}-B_p).
$$
Thus $E_p=\Delta_p-\frac{p-3}3(Q_{p-}-Q_p)$. This subtraction is important. After $k$ marks the remaining cofactor has scale between constant multiples of $X^{\delta/4}$ and $X^{\delta/2}$. Its one-site survival relative to $v(Y)$ can differ from one by a fixed amount.

## A fixed finite set of tests

Take any distinct $z_0,\ldots,z_{2k}$ with $|z_j|\le1$ and $z_j\ne1$. They can all lie in any prescribed open interval just below one, or on an arbitrarily short arc. Put
$$
 \lambda_j=\left((z_j-1)^k\prod_{h\ne j}(z_j-z_h)\right)^{-1},
 \qquad K=\sum_j |\lambda_j|.
$$
Choose $\delta$ sufficiently small depending on $k$ and the chosen points. Let $M(y)=[z^{3k}]P_y(z)$, $N(y)=[z^{3k}]Q_y(z)$. We give absolute constants $0<c<C$ below with
$$
                       c\mu\le N(y)\le C\mu \qquad(1\le y\le Y)
$$
for all large $X$. Put $\epsilon_0=c/(16C)$.

**Theorem 1.** If $C_X=o(X/L)$ along any sequence, then for all sufficiently large $X$ in that sequence
$$
 \max_{0\le j\le 2k}|P_Y(z_j)-Q_Y(z_j)|\ge \frac{c\mu}{2K}.        \tag{3}
$$
In fact there is an interval of inert primes $U_X<p\le W_X\le Y$ with $U_X\to\infty$ on which
$$
 \begin{split}
 \frac12\le \frac{M(p-)}{N(p-)} &\le 1-\epsilon_0,\\
 \max_{0\le j\le 2k}
 \left|\sum_{U_X<p\le W_X,\ p\in I}
                    \frac{3 E_p(z_j)}{p-3}\right|
                &\ge\frac{c\mu}{4K}.                               \tag{4}
 \end{split}
$$
Consequently a sufficient estimate for $C_X\gg X/L$ is the strict upper bound $<c\mu/(4K)$ on the upper limit of the maximum in (4) over **all** intervals of primes through $Y$, without the first condition of (4). Alternatively it suffices to beat (3) on the single final cutoff. These conditions need no asymptotic independence at the final cutoff.

**An individual-prime consequence.** Pass to a subsequence with the same index $j$ in (4). For every fixed positive function $g(p)$ on $I$ with $\sum_{p\in I}g(p)/p<\infty$,
$$
         \max_{U_X<p\le W_X,\ p\in I}\frac{|E_p(z_j)|}{g(p)}
                 \longrightarrow\infty .                          \tag{5}
$$
For example take $g(p)=(\log\log p)^{-1-\epsilon}$ with any fixed $\epsilon>0$. The tests involve the **first** inert hit, and the normalization in (2) is that of the actual small sieve immediately before it. This conclusion does not require an error with any fixed negative power of $\log X$.

## The starting distribution and its survival

Write $[z^r]$ for coefficient extraction in powers of $z$. For every **fixed** $B\ge1$,
$$
                      M(B),N(B)\longrightarrow \mu,\qquad P_B(z)-Q_B(z)\to0\quad(|z|\le1) .                    \tag{6}
$$
Indeed the prescribed band uses primes above $X^a$ with fixed $a>0$. The three values $R_i$ can be tested separately in [Pouly, Theorem 1.4](https://hexagonmath.org/pdf/2612.02133v1#page=3), as in [the affine application](relaxed-marginals.md#passing-to-several-forms). The restriction through $B$ is a fixed periodic multiplier with relative mean $V(B)$ by CRT. The one-integer probability of $k$ hits tends to $m^k/k!$. Count the unordered tuples of $k$ different primes by divisibility, since no further prime fits. Every tuple has product at most $X^{1-\delta/4}$, so summing the elementary rounding errors costs $O_k(X^{1-\delta/4})$. The reciprocal prime sum tends to $m$ and repeated primes have negligible reciprocal mass. For a fixed individual site one can count with a fixed sieve directly by CRT. The same argument gives all lower binomial moments of that site, and hence its full polynomial, with the same limit on any fixed unit progression of modulus supported on two and three. Pouly for the three count weights now gives the last assertion too. Scaling the dyadic variable by a fixed constant is permitted by using the affine comparison at a smaller lower exponent.

For the uniform bounds on $N(y)$ put $C_*=e^{\gamma/3}/\Gamma(2/3)$, with Euler's constant $\gamma$. Choose a sufficiently large absolute $s_0>8$ so that the fundamental lemma for the one-root sieve at parameter $s_0/8$ has relative error at most $1/4$. For $y\le Y_0=X^{\delta/s_0}$ take the same tuples at a single site. For each product $d$, sieve its cofactor at level $X^{\delta/8}$. The main term is $(D/d)v(y)$ with relative error at most $1/4$, and the rounding error is $O(X^{\delta/8+o(1)})$, negligible uniformly since $X/d\ge X^{\delta/4}$. Thus $[z^k]Q_{i,y}$ is between $1/2$ and $2$ times $m^k/k!$ for large $X$.

At $Y_0<y\le Y$, use the preceding upper count at $Y_0$ and $v(Y_0)/v(y)\le 2s_0^{1/3}$. For the lower bound require the whole cofactor to be clean. In fact $n_i=d h$ puts $h$ in the fixed unit class $d^{-1}\bmod 108/(3-i)$, at scale comparable to $X/d$. The [one-site mean (3a)](../../Arithmetic-Records.tex#L649) gives $(C_*+o(1))(D/d)v(X/d)$ such rows, uniformly over the fixed classes and these scales. Moreover
$$
               v(X/d)/v(y)\ge (1+o(1))(2/s_0)^{1/3}.
$$
Consequently one may take
$$
 c=\min(1/4,\tfrac12 C_*(2/s_0)^{1/3})^3,\qquad C=(4s_0^{1/3})^3 .
$$

Uniformly for $p\in I$ through $Y$, $|z|\le1$, both $|P_{p-}(z)|$ and $|\Delta_p(z)|$ are bounded by an absolute constant for all sufficiently large $X$. For the first assertion sieve on the progression through the primes below $p$. For the second also impose $p\mid n_0n_1n_2$, giving three progressions of step $108p$. A level $X^{1/3}$ upper sieve on each has the same survival product $V(p-)$, with rounding errors $O(X^{1/3+o(1)})$, negligible against $X V(p-)/p$. The same bounds hold for the individual coefficients and the analogous one-site polynomials. Thus each jump in $M,N$ is $O(1/p)$ and each jump in their quotient is $O_{k,\delta}(1/p)$.

Under failure, $M(Y)=o(1)$ by (1). Let $W_X$ be the first inert prime where $M/N$ drops below $1/2$. The last prime strictly before $W_X$ where $M/N$ is above $1-\epsilon_0$ tends to infinity by (6). Take $U_X$ to be the next inert prime after this last prime. The jump bound gives $U_X<W_X$ for large $X$, $M(U_X)/N(U_X)=1-\epsilon_0+o(1)$ and $M(W_X)/N(W_X)=1/2+o(1)$. This proves the first line of (4), and
$$
 \sum_{U_X<p\le W_X,\ p\in I}\frac{3}{p-3}[z^{3k}]E_p(z)
          \ge (c/2-\epsilon_0 C)\mu+o(1).                         \tag{7}
$$
Indeed the sum is $(N-M)(W_X)-(N-M)(U_X)$.

Let $h_p$ be the conditional probability of $p\mid n_0n_1n_2$ given $A_{p-}=1$ and $R=3k$. Use $h_{i,p}$ for the probability of $p\mid n_i$ given $A_{i,p-}=1$ and $R_i=k$ alone. Then
$$
                 \sum_{U_X<p\le W_X,\ p\in I}
                  (h_p-\textstyle\sum_i h_{i,p})
                             =\log(2(1-\epsilon_0))+o(1).
$$
Indeed $M(p)/M(p-)=(1-h_p)/(1-3/p)$, with the analogous one-site identity using $1-1/p$. All probabilities are $O_{k,\delta}(1/p)$ by the same upper sieves and the lower bounds for the conditioning masses throughout the interval. Take logarithms of the quotient identities. The linear local factors cancel and the quadratic terms cost $O_{k,\delta}(\sum_{p>U_X}p^{-2})$.

## Absolute bounds for all lower moments

For any $0\le r<k$ we have
$$
 \sum_{p\le Y,\ p\in I}\frac{3}{p-3}
       \left|[(z-1)^r]\Delta_p(z)\right|
                   \ll_k e^{-c_k/\delta}+o_X(1)                     \tag{8}
$$
with $c_k>0$ independent of $\delta$. Here and below $[(z-1)^r]$ means the Taylor coefficient at one. In particular no cancellation among the primes is needed for these moments.

Expand $\binom Rr$ as prescriptions of $r$ distinct primes of $\mathcal P$ together with assignments to sites. A prime of this band cannot hit two sites since the differences of $t-i$ divide two. Each prescription specifies one class in the original progression modulo the product $d$ of the prescribed primes. There are $O_k(X^{1-1/k})$ prescriptions by unique factorization, and their summed reciprocal weight is $O_k(1)$. For the term containing $p$ there are three additional choices of a class modulo $p$. All these moduli are disjoint from the smaller inert sieve.

On each progression use the dimension-one fundamental lemma at level $X^{1/(3k)}$. For a progression having extra modulus $d$ or $dp$, with this additional class at $p$ fixed in the latter case, the main term is respectively
$$
       \frac{D}{d}V(p-)\quad\text{or}\quad\frac{D}{dp}V(p-)
$$
up to relative error $O_k(\exp(-c_k L/\log p))$. The remaining absolute error is $O_k(X^{1/(3k)+o(1)})$ for either count. Indeed one excludes three distinct classes at each smaller inert prime. Their survival ratios satisfy the dimension-one hypothesis by fixed-field Mertens, and the sum of the absolute CRT rounding costs is at most the level times a divisor power in the mean. One can use the [bandwise Bonferroni construction](pair-asymptotic.md#approximating-the-clean-test) directly with density $3/q$ and parameter $(\log X)/(3k\log p)$, decreasing the constant in the exponential. Its gap is bounded by the sum of the next factorial moments divided by the band survivals, which are uniformly bounded below.

The two main terms cancel in the bracket of (2) after summing the three choices. The summed normalized rounding cost in (8) is $O_k(X^{-2/(3k)+\delta+o(1)})$ since $V(p-)^{-1}\ll L$ and $p/(p-3)$ is bounded. To sum the relative errors, group primes by
$2^{-h-1}\delta L<\log p\le 2^{-h}\delta L$ for $h\ge0$. Each group has bounded reciprocal mass by Mertens. The sum of $\exp(-c_k2^h/\delta)$ gives (8) after decreasing $c_k$.

The same bound (8) holds with $E_p$ in place of $\Delta_p$. For each $Q_{i,y}$ repeat the proof prescribing the $r$ primes just there and using density $1/q$ and one root per sieve prime. This bounds the total absolute variation in $y$ of each Taylor coefficient below $k$ by the right side of (8). These coefficients stay bounded by $O_k(1)$ by the one-site upper sieve and $R_i\le k$. Telescope the product of the three polynomials one factor at a time. Only coefficients below $k$ enter any of the claimed degrees. This gives the assertion for $E_p$ by subtraction.

## Extracting the top coefficient from small perturbations

For any polynomial $P$ of degree at most $3k$ let $P_{<k}$ be its Taylor polynomial at one through order $k-1$. Interpolate $(P-P_{<k})/(z-1)^k$ on the prescribed points. Its leading coefficient gives the identity
$$
            [z^{3k}]P=\sum_{j=0}^{2k}\lambda_j
                               (P(z_j)-P_{<k}(z_j)).                \tag{9}
$$
For every interval $(U,W]$ through $Y$, apply this to $P=B_U-B_W$. By telescoping and (8) the contribution of the Taylor polynomials is $O_k(K 2^k e^{-c_k/\delta})+o_X(1)$ uniformly in the interval. This is less than $c\mu/16$ for sufficiently small fixed $\delta$ and large $X$, since $\mu\asymp_k\delta^{3k}$. Apply (6), (1) and $N(Y)\ge c\mu$ for $(1,Y]$, and (7) for $(U_X,W_X]$. This proves (3) and the second assertion of (4). Equation (5) follows by summing the absolute deviations and using the convergence of the tail $\sum_{p>U_X}g(p)/p$. ∎

The [check](check_band_survival.py) tests the cutoff inequalities, the polynomial identity, the two local densities and the telescoping formula. No estimate of the high-order correlations is assumed in the proof. The missing bound in (4) is a signed sum for a fixed scalar perturbation at the tested primes. Its Taylor terms of orders $k$ through $3k$ can involve products beyond the CRT range, even though every individual prime in the test lies below $X^{1/k}$.
