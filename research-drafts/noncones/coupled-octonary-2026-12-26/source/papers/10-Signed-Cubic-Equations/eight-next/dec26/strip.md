# The ternary second moment with an arbitrary third variable

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The earlier restriction](../noncones/mixed-next.md#limits) · [Application to a rank-one coupling](rank-one.md#the-decision)

The congruence in the [separated argument](../noncones/mixed-proof.md#the-ternary-second-moment-without-a-power-loss) still contains the third coordinate when it occurs inside the binary polynomial. We remove one copy of that coordinate by a positive Fourier majorant before using the congruence. This leaves the number of divisors in a short interval, at values of a polynomial in a thin real region.

## The estimate

Let $H(v,w)$ be an integral cubic with $v$ scalar, $w=(w_1,w_2)$ and $H_3(0,w)$ a squarefree binary form. Let $a$ be a nonzero integer. Use smooth nonnegative compactly supported weights, with the $(v,w)$ support in a small fixed real box as specified below. Write $e(t)=\exp(2\pi i t)$. Then
$$
 \sum_u W(u/P)\int_0^1
 \left|\sum_{v,w} W_1(v/P) W_2(w/P)
            e(\alpha(H(v,w)+auv))\right|^2d\alpha
                   \ll P^4(\log P)^{o(1)}.                     \tag{1}
$$
It suffices that $\partial_1 H_3\ne0$ at the box center and that the level curve in the $w$ variables has nonzero curvature there. Such a center exists with $v=0$ and $H_3\ne0$. Indeed the binary Hessian determinant is nonzero as a polynomial by squarefreeness, as one sees over the algebraic closure by changing variables to the sum of two cubes. In a basis consisting of the radial vector and a level tangent at a nonzero value, the Hessian is diagonal by Euler's identity, and its radial entry is nonzero. One can interchange the two coordinates.

For fixed $v$ write $D(w)=H(v,w)$ and $T_v(\alpha)=\sum_w W_2(w/P)e(\alpha D(w))$. Expand the square and put $h=v-v'$. The absolute value of the $u$ sum is
$$
                  \ll_N P(1+P\|ah\alpha\|)^{-N}
$$
by Poisson summation, with distance to the nearest integer. Use $2|T_v T_{v'}|\le |T_v|^2+|T_{v'}|^2$ and enlarge to all $|h|\le C P$. We can dominate the displayed bound for $N=4$ by a nonnegative trigonometric polynomial in $ah\alpha$ with coefficients bounded absolutely by a constant and supported on $|j|\le CP$. Indeed periodize $P f(Pt)$ with
$$
 f(s)=\left(\frac{\sin\pi s}{\pi s}\right)^2+
              \left(\frac{\sin\pi(s-1/2)}{\pi(s-1/2)}\right)^2 .
$$
This is $\gg(1+|s|)^{-2}$ before rescaling and its Fourier transform is bounded and supported in $[-1,1]$. Orthogonality therefore bounds (1) by a constant times the sum over $v$ of
$$
      \#\{w,w',h,j:\ D(w)-D(w')=a h j,\quad |h|,|j|\le CP\}      \tag{2}
$$
in the indicated $w$ boxes. The occurrence of $v$ in $D$ is harmless here. If the difference vanishes, the [uniform binary collision bound](../../../../research/cubic-norm-strips/four-count.md#two-binary-polynomials) gives $O(P^2)$ choices of $(w,w')$, hence $O(P^3)$ in (2). That bound uses [OpenAI's Vojta theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281).

Write $\Delta(n)=\sup_s\#\{d\mid n:e^s< d\le e^{s+1}\}$ for positive $n$, using the natural exponential in the inequalities. For $n=|D(w)-D(w')|>0$ the number of pairs in (2) is bounded by
$$
      O\big((1+\log(C_1P^2/n))\Delta(n)\big)
                   \quad (n\le C_1P^2)
$$
and zero otherwise, by $n/(|a|CP)\le|h|\le CP$. We prove the needed mean bound uniformly in $v$.

## Residues in a curved strip

Let $1\le J\le(\log P)^A$ for any fixed $A$. Use a smooth nonnegative majorant
$$
    \Omega(w/P,w'/P)\,
             \phi\big(J(D(w)-D(w'))/P^2\big)
$$
of the boxes with $n\le C_1P^2/J$, with fixed bump functions on slightly enlarged compact supports. Denote this weight by $\Psi$. For $\eta=1/100$, all $d\le P^\eta$ and each residue class $r\bmod d$ in four coordinates,
$$
 \sum_{(w,w')\equiv r\bmod d}\Psi
       =d^{-4}\left(\int\Psi + O_A(P^{3-1/5}/J)\right),
                       \qquad \int\Psi\asymp P^3/J.              \tag{3}
$$
Here the integrals are in the unscaled real coordinates.

Indeed in scaled coordinates replace the first coordinate by
$s=P^{-3}(D(w)-D(w'))$. The graph function for that coordinate has second derivative in the second coordinate bounded away from zero by the curvature condition. All bounds on a slightly larger chart are uniform in the parameter $v/P$ and in large $P$ by smooth convergence. The strip has $s$ width comparable to $1/(JP)$ and passes through the diagonal, giving the volume estimate.

Apply Poisson summation. For a nonzero dual index $m$ with $|m|\le P^{1/20}$, the oscillatory integral divided by the volume is $O((P|m|/d)^{-1/2})$. When $|m_1|$ is at least a sufficiently small constant times $|m|$, apply the second derivative estimate in the second graph coordinate at fixed $s$ and fixed last two coordinates. Otherwise a tangential first derivative in a coordinate of largest frequency suffices. The cutoff in $s$ is fixed during these integrations. Summing costs at most $O(P^{1/5}(P/d)^{-1/2})$. For larger indices integrate by parts in the original scaled coordinates. The relative bound is $O_N((Jd/|m|)^N)$ since the scaled derivatives of order $N$ cost $O_N((JP)^N)$ on a strip of the stated volume. This tail gives arbitrary power savings, proving (3).

Normalize the lattice sum by its total mass and write $\mathbb E$ for this average, keeping $n=0$ for congruences. Put
$$
 g(d)=d^{-4}\#\{(w,w')\bmod d:D(w)\equiv D(w')\bmod d\}.
$$
Thus $\Pr(d\mid n)=g(d)(1+O_A(P^{-1/5}))$ for $d\le P^\eta$. By CRT $g$ is multiplicative. The [binary density calculation](../noncones/mixed-proof.md#mean-of-the-binary-congruence-densities) gives
$$
       g(p)=p^{-1}+O(p^{-2}),\qquad
       g(p^i)\ll(i+1)p^{-i}\quad(i\ge1).                        \tag{4}
$$
Constants are uniform in $v$. The good primes depend only on the binary top and the estimates at every power use just its Hessian after differencing. For (4) one may enlarge constants at the fixed exceptional primes.

## Comparing the short divisor intervals

We prove
$$
                 \mathbb E[\mathbf1_{n>0}\Delta(n)]
                           \ll (\log P)^{o(1)}.                 \tag{5}
$$
Only positive arguments of arithmetic functions are used. Write $\tau$ for the divisor function. First
$$
             \mathbb E[\mathbf1_{n>0}\tau(n)^4]
                             \ll (\log P)^K                     \tag{6}
$$
for a fixed $K$. Indeed $n\le P^3$ for large $P$. Discard primes larger than $P^{\eta/2}$, of bounded total multiplicity. Group the remaining prime factors, with repetition, into products at most $P^\eta$ by closing a group as soon as it exceeds $P^{\eta/2}$. There are at most $1+6/\eta$ groups. By submultiplicativity the fourth power is bounded by a constant times
$\sum_{d\mid n,\ d\le P^\eta}\tau(d)^k$ for a fixed $k$. Apply (3), (4) and the Euler product at primes $\le P^\eta$ to obtain (6).

Let $L=\log\log P$ and $z=P^{c\log L/L}$ with a sufficiently small fixed $c>0$. For positive $n$ let $D_z$ be its part supported on primes $p\le z$. The probability that $n>0$ and $D_z>P^\eta$ is $\ll(\log P)^{-M}$ for any prescribed fixed $M$, on choosing $c$ small enough. Indeed there is then a divisor $P^{\eta/2}<d\le P^\eta$ supported on these primes. Use (3) and Rankin's bound with $\lambda=(\log L)/(2\log z)$ to obtain
$$
  \ll P^{-\lambda\eta/2}
            \prod_{p\le z}\left(1+\sum_{i\ge1}p^{i\lambda}g(p^i)\right).
$$
By (4) its product has logarithm at most $L+O(1+\sqrt L\log L)$, using $p^\lambda-1\le\lambda\sqrt L\log p$ and $\sum_{p\le z}(\log p)/p\ll\log z$. The prefactor is $\exp(-\eta L/(4c))$.

For comparison use independent random valuations $V_p$ at $p\le z$ with tails $\Pr(V_p\ge i)=g(p^i)$, the genuine Haar probabilities. Write $D_*=\prod_{p\le z}p^{V_p}$. The same overflow estimate holds, and the fourth moment of $\tau(D_*)$ is at most a fixed power of $\log P$ by (4) and the Euler product.

Take $b=\mu*\Delta$ with Dirichlet convolution. Since $|b(d)|\le\tau(d)^2$, the sum
$$
       \sum_{\substack{d\le P^\eta,\ d\mid n\\p\mid d\Rightarrow p\le z}}
                               b(d)
$$
has absolute value at most $\tau(n)^3$ for positive $n$ and equals $\Delta(D_z)$ off the overflow event. Hölder with (6) makes the overflow error $o(1)$ by taking $M$ large, also for the analogous truncation on $D_*$. The contribution from $n=0$ to the truncated sum is $o(1)$ by the $O(P^2)$ binary collision bound, the mass in (3) and $\sum_{d\le P^\eta}|b(d)|\ll P^{2\eta}$. Comparing each divisibility probability in the truncated sum by (3) now gives
$$
        \mathbb E[\mathbf1_{n>0}\Delta(D_z)]
                           \le \mathbb E_*\Delta(D_*)+o(1).
$$

The right side is $(\log P)^{o(1)}$. Omit the overflow by the same estimates. Remove the finitely many small primes at bounded cost by independence and $\Delta(ab)\le\tau(a)\Delta(b)$ for coprime factors. For the remaining primes $g(p)<1/2$. The probability of a given remaining product $d$ is bounded by
$$
        \frac{C}{\log z}\,\frac{f(d)}d,\qquad
          f(p)=1+C/p,\quad f(p^j)=C(j+1)\quad(j\ge2)
$$
with multiplicative $f$, by factoring out $\prod(1-g(p))$ and using (4) and Mertens' theorem. To bound the sum of $\Delta(d)f(d)/d$ up to $P^\eta$, take the squarefull part first. Its Euler factors with the divisor weight are $1+O(p^{-2})$. On the remaining squarefree part expand $\prod(1+C/p)$ in divisors $b$, charging $\tau(b)$ on the chosen divisor. This costs a second convergent product $\prod_p(1+2C/p^2)$. The unweighted remainder is bounded by
$$
           \sum_{m\le P^\eta}\Delta(m)/m\ll(\log P)L^{11/4}
$$
by partial summation from [Koukoulopoulos and Tao](https://arxiv.org/abs/2306.08615). Division by $\log z$ proves the claim. Finally $\tau(n/D_z)\le 2^{3\log P/\log z}=(\log P)^{o(1)}$, proving (5).

Use (5) first for $J=1$. On $n\ge P^2/(\log P)^2$ the additional logarithmic weight in (2) is $O(1+\log\log P)$. On smaller positive $n$ use (5) with $J=(\log P)^2$, the volume gain in (3) and the crude weight $O(\log P)$. Thus (2) costs $O(P^3(\log P)^{o(1)})$ per $v$, as claimed in (1).
