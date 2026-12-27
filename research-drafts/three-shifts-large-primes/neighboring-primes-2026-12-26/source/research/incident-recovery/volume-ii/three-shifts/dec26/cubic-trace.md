# Cubic trace cancellation with a fully clean neighbor and a third sieve

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December · [The nonabelian term in the inert indicator](../../A-Taxonomy-of-Approaches-to-Three-Cubic-Norms.md#L205) · [Integral Eisenstein action](../../Three-Consecutive-Cubic-Norms.tex#L213) · [Erasing one transposition](multiplicative.md)

Put $X<t\le2X$, $t\equiv3\pmod{108}$, $n_i=(t-i)/g_i$ with $g_i=3-i$. Permute $i,j,k$ arbitrarily. Use $I,S,T$ for inert, completely split and transposition primes of $\mathbb Q(\sqrt[3]2)$ outside six. Write $\rho$ for complete avoidance of inert primes. Fix
$$
       \kappa=10^{-6},\qquad L=\log X,\qquad y=X^\zeta,
       \qquad 0<\zeta\ll\kappa .
$$
Let $b=b(t)$ be the entire part of $n_j$ supported through $y$, and $z=n_j/b$. Use the family $\mathcal U$ defined by
$$
 \rho(n_i)=1,\quad \rho(b)=1,\quad b\le X^\kappa,\quad
 \chi(b)=1,\quad n_k\text{ avoids }I\text{ through }y ,
$$
where $\chi$ is the nonprincipal character modulo three. Write $R=1*\chi$.

**Theorem.** For all sufficiently small fixed $\zeta>0$, both of these alternatives occur for $\gg_\zeta X/L$ distinct parameters in $\mathcal U$:

* $z$ is squarefree, has no transposition prime and has an **odd** number of inert primes.
* $z$ is squarefree, has no transposition prime and has an **even** number of inert primes, possibly zero.

In fact, with $\lambda$ the multiplicative cubic trace defined below, there is an absolute $c>0$ such that
$$
 \sum_{t\in\mathcal U}R(z)\gg\zeta^{-2/3}X/L,\qquad
 \limsup_{X\to\infty}\frac L X
     \sum_b\left|\sum_{t\in\mathcal U:\, b(t)=b}\lambda(z)\right|
     \ll \exp(-c\zeta^{-1}\log(1/\zeta)).                            \tag{1}
$$
Here and below the $b$ sum runs over the indicated clean $y$-smooth integers prime to six, and in its inner sums $z=n_j/b$ is integral and has every prime factor above $y$. Each $t$ contributes to just one inner sum.

At a prime $p$, the pair $(R(p),\lambda(p))$ is $(2,-1),(2,2),(0,0)$ on $I,S,T$, respectively. Thus the second estimate distinguishes inert from split at the same sign modulo three. The first supplies positive mass on the actual support where this distinction is visible. The even conclusion still allows two or more inert primes and the third site may have a large inert prime.

## The two weights

In $\mathbb Z[\omega]$, $\omega=e^{2\pi i/3}$, put $N(x_1+x_2\omega)=x_1^2-x_1x_2+x_2^2$. On the nonzero residues modulo two let $\xi(\omega)=\omega$ define a multiplicative character. For $(n,6)=1$ put
$$
       \lambda(n)=\sum_{N(x)=n,\ x\equiv1\ (3)}\xi(x\bmod2).
$$
Each ideal prime to six has a unique such generator since the units map bijectively to the units modulo three. Unique factorization gives multiplicativity and the same sum with weight one equals $R(n)$. Conjugation makes the sum real. The [cubic reciprocity calculation](../../Three-Consecutive-Cubic-Norms.tex#L213) gives the displayed prime values (changing primary sign does not change reduction modulo two). In particular $|\lambda|\le R$. For squarefree $z$ with $R(z)>0$,
$$
 \lambda(z)=(-1)^{\omega_I(z)}2^{\omega_S(z)},\qquad
 |\lambda(z)|\ge2^{-2/\zeta}R(z),
$$
where $\omega_C$ counts prime factors from $C$. Squares of primes above $y$ cost $O(X/y+\sqrt X)$ parameters and $R(z)\le2^{2/\zeta}$ on the rough range. Therefore (1) proves the theorem by taking $\zeta$ sufficiently small and then $X$ sufficiently large.

## A quaternary estimate with a vanishing zero frequency

We give the details since cancellation has to survive extra congruences. Let $A,B$ be positive integers, $h$ a nonzero integer and $M$ a multiple of six, all at most $X^{10\kappa}$ in absolute value. Write
$$
        F(x,x')=A N(x)-B N(x')-h.
$$
Use a weight $U$ of modulus at most one on residue vectors modulo $M$, zero unless $x$ is nonzero modulo two. Suppose multiplying $x$ by $\omega$ at the two-primary component of $M$, acting identically elsewhere, multiplies $U$ by $\omega$. Put $Y=\sqrt X$. Let $W$ be supported on a fixed box in $\mathbb R^4$ with derivatives of order $j$ bounded by $O_j(X^{10j\kappa})$. Then
$$
     \sum_{F(w)=0} U(w) W(w/Y)\ll X^{.9}.                           \tag{2}
$$

We use the elementary delta identity. Choose smooth $\psi$ supported in $(1/2,1)$ with integral one. Set $Q=Y X^{10\kappa}$ and $K=\sum_{d\ge1}\psi(d/Q)\asymp Q$. For integers $m$,
$$
 \mathbf1_{m=0}=\frac1{KQ}\sum_q\sum_{a\ (q)}^*
      e_q(am) H(q/Q,m/Q^2),\quad
 H(s,t)=\sum_{j\ge1}\frac{\psi(sj)-\psi(|t|/(sj))}{sj}.
$$
Here $e_q(v)=\exp(2\pi i v/q)$. Indeed expand $\mathbf1_{d\mid m}$ by additive characters in the divisor sum of $\psi(d/Q)-\psi(|m|/(dQ))$ and reduce the fractions. For nonzero $m$ the two divisor sums agree. On our box $|F|/Q^2<1$ eventually, so $q\le2Q$. On $|t|\le2$,
$$
 \|H(s,\cdot)\|_1\ll1,\qquad |\partial_t^j H(s,t)|\ll_j s^{-1-j}
        \quad(0<s\le2).
$$
The derivative bounds follow from the supports. For $|t|>2s$ the two sums have the same integral main term $s^{-1}\int\psi(v)\,dv/v$ by substitution. The errors are $O(s+s/|t|^2)$ by the trapezoidal rule with integrated second derivative. Integrate this estimate and use the trivial bound near zero.

Apply Poisson modulo $qM$. The prefactor is $(Y^4/(KQ))(qM)^{-4}$ for each $q$. The complete sum at frequency $c\in\mathbb Z^4$ is
$$
 S_q(c)=\sum_{a\ (q)}^*\sum_{w\ (qM)}U(w)e_q(aF(w))e_{qM}(c\cdot w).
$$
It vanishes at $c=0$ for every $q$: multiply the first Eisenstein variable by $\omega$ on the full two-primary part of $qM$ and act identically elsewhere. This preserves the norm congruence and rotates the weight.

Write $q=q_1q_2$ with $q_2$ supported on primes dividing $6MABh$ and $q_1$ coprime to them. Then
$$
           |S_q(c)|\ll M^8 (AB)^2 q^{5/2+o(1)}q_2^{1/2}.             \tag{3}
$$
On $q_1$ complete the quadratic squares. Diagonalization is available since $2,3,A,B$ are units. The four Gaussian factors have product of magnitude $q_1^2$ independent of the unit multiplier $a$ including its phase, since the four quadratic characters of $a$ cancel. The remaining sum is a Kloosterman sum with one parameter a unit multiple of $h$. The classical Weil bound gives $\tau(q_1)q_1^{1/2}$. On $q_2M$ expand $U$ into at most $M^4$ additive characters of coefficient at most one. Each quadratic sum reduces by lifting to at most $M^4$ times a complete quadratic sum modulo $q_2$. The quadratic sum modulo $q_2$ is bounded by $q_2^2(AB)^2 O(1)$ by squaring, differencing and counting the kernel of its Hessian modulo $q_2$ using its determinant $9A^2B^2$. Sum over $a$ there trivially.

The real integral is
$$
 I(c)=\int W(v) H(q/Q,F(Yv)/Q^2)e(-Y c\cdot v/(qM))\,dv .
$$
Repeated integration by parts in a largest coordinate gives
$$
 |I(c)|\ll_j (Q/q)(X^{30\kappa}/|c|)^j .
$$
Indeed the derivative costs are bounded by $O_j((X^{10\kappa}Q/q)^j)$ besides the undifferentiated size. Thus $|c|>X^{.002}$ contributes negligibly by taking $j=3000$. For the remaining nonzero frequencies,
$$
                  |I(c)|\ll X^{.003}\, q/Y.                         \tag{4}
$$
To see this, cut $H$ off smoothly in its second argument on $[-2,2]$ without changing the integral and Fourier invert there. Its transform is bounded by the $L^1$ estimate. Put $T=Y|c|/(qM)$. The integral with quadratic phase $t F(Yv)/Q^2$ and linear frequency of length $T$ is
$\ll X^{200\kappa}(1+|t|)^{-2}$. This follows by Fourier inversion of $W$ (six derivatives bound the integral norm of its transform) and the ordinary four-dimensional Fresnel integral, since the least absolute eigenvalue of the quadratic part is $\gg X^{-20\kappa}$. For $T\gg1$ and $|t|\le c_0T$ with sufficiently small fixed $c_0$, the gradient of the linear term dominates on the support. Twice integrating by parts gives $O(X^{40\kappa}T^{-2})$ there. Integrating both bounds over their ranges gives $O(X^{200\kappa}/T)$, also valid when $T$ is bounded. This proves (4).

Finally $\sum_{q\le2Q}q^{-1/2}q_2^{1/2}\ll Q^{1/2}X^{o(1)}$ by summing over $q_1$ first. The remaining product $\prod_{p\mid6MABh}(1-p^{-1/2})^{-1}=X^{o(1)}$ by separating any fixed initial segment of primes. With at most $O(X^{.008})$ retained frequencies, (3) and (4) thus cost
$$
      \ll X^{1+.008+.003+80\kappa+o(1)} Q^{1/2}/Y \ll X^{.9}.
$$
This proves (2).

## Applying the trace estimate

Use $\mathcal B$ and $\omega_*$ from [the deletion argument](multiplicative.md#reading-all-but-one-prime-and-choosing-the-table-at-the-erased-prime). We insert
$$
        D_i(t)=\sum_{a\in\mathcal B,\ a\mid n_i}
                         \frac1{1+\omega_*(n_i/a)} .
$$
This lies between zero and one and equals one when there is at least one such prime and none repeated. On $\mathcal U$ both exceptions cost $o_\zeta(X/L)$ by the sieve there. Both weights are bounded in terms of $\zeta$ on rough $z$, so this insertion is harmless throughout.

Use a smooth height weight $J(t/X)$ of compact support in $(1,2)$ and modulus at most one. We may approximate the sharp interval with a vanishing error in the normalized limit by first fixing arbitrarily thin boundary strips. Their counts in the three-site sieve are $O_\zeta(\text{width}\cdot X/L)+o_\zeta(X/L)$ by the upper sieve.

For each $b$ sieve $z$ against **all** primes $3<p\le y$ and $n_i,n_k$ against the inert primes through $y$. Including the $n_i$ test is redundant under $\rho(n_i)$, but will matter in the absolute estimate. At level $X^\kappa$ write $W_b^\pm$ for upper and lower sieve polynomials. A term of index $d$ specifies, at each prime dividing $d$, one of these three divisibilities. On the progression, at most one can hold, since $p\mid z$ implies $p\mid n_j$. The polynomial coefficients are bounded by fixed divisor powers. The precise local densities for choosing the weights are specified below.

For any $|w_b|\le1$, with either polynomial,
$$
 \sum_t J(t/X)\rho(n_i)D_i(t)
       \sum_{b\mid n_j} w_b W_b^\pm(t)\lambda(n_j/b)
                 \ll_{J,C} X L^{-C}                                  \tag{5}
$$
for every $C$. Write $n_i=a m$, $a\in\mathcal B$ dyadic $a\sim N_0$, and apply Cauchy in $m$ to remove $\rho(m)/(1+\omega_*(m))$. The diagonal $a=a'$ costs $O(X L^{O(1)})$ in the second moment. Indeed one may drop the progression on that diagonal using integer arguments $t-i,t-j,t-k$ for the divisor bounds. The absolute inner sum including all sieve indices is bounded by fixed divisor powers there since $|\lambda(z)|\le\tau(z)$. The two nonzero shifts are handled by the [affine divisor moment](multiplicative.md#keeping-the-sieve-inside-the-square), and $t-i=g_i a m$ by ordinary divisor moments. This leaves arbitrary logarithmic savings after the Cauchy square root since $N_0\gg\exp(\sqrt L)$.

Off the diagonal fix $a,a',b,b'$ and sieve indices $d,d'$ and their assignments. Expanding the two traces in Eisenstein variables gives exactly
$$
   a'g_j b N(x)-a g_j b' N(x')=(i-j)(a'-a)\ne0 .
$$
Indeed $g_i a m+i-j=g_j b N(x)$, and likewise with primes on the letters. The equation determines the same $m$ on both sides. Require integrality by a congruence on the first norm and impose the two progressions and assigned tests. All are norm congruences of modulus dividing $108 g_i a d d'$, besides the primary classes and reduction modulo two. This modulus is $\le X^{10\kappa}$ eventually. The residue weight includes $\xi(x)\overline{\xi(x')}$, so satisfies the rotation hypothesis in (2). The smooth factors are $J((g_j b N(x)+j)/X)$ and the conjugate factor for $x'$, which satisfy the derivative bounds after scaling. Thus each term costs $O_J(X^{.9})$. There are at most $X^{4\kappa+o(1)}$ terms including the two subpower primes. Taking the Cauchy square root and summing dyads proves (5).

### Exact tests and the lattice upper bound

For the error in replacing the exact tests by $W_b^+$ use $W_b^+-W_b^-$ and $|\lambda|\le R$. Drop $\rho(n_i)D_i$ and sum the positive weight $R(z)$ as lattice points $x$ with $N(x)=z$. Here we keep only the height condition on $g_j b N(x)+j$ and the tests at primes above three, dropping the fixed progression and primary class. Use the same divisibilities with numerators $t-i,t-k$ in place of normalized sites. This enlarges a nonnegative majorant, since even away from the progression the forbidden alternatives remain disjoint.

For a prime $p>3$ the zero norm has $2p-1$ solutions if $\chi(p)=1$ and one otherwise. A nonzero norm has $p-\chi(p)$ solutions. At inert primes the two other tests each prescribe a different nonzero norm because $p\nmid b$. Thus the local forbidden proportions have bounded sieve dimension and survival product
$$
                    \asymp(\zeta L)^{-5/3}.
$$
Indeed the zero norms contribute dimension one and the two extra roots dimension $2/3$. Use these proportions to choose $W_b^\pm$. By the fundamental lemma at parameter $\kappa/\zeta$ the difference of multipliers is $O(\exp(-c\zeta^{-1}\log(1/\zeta)))$. The band calculation below gives this error directly.

At modulus $d$ elementary counting in each residue square of side $d$ has error $O(\sqrt{X/b}/d+1)$ per class by the boundary length of the norm annulus. Even all $d^2$ classes and all $b,d\le X^\kappa$ give a power saving. The area is $O(X/b)$, and
$$
       \sum_b 1/b\le\prod_{p\le y,\ p\in S\cup T}(1-1/p)^{-1}
                     \ll (\zeta L)^{2/3}.
$$
This proves the signed bound in (1) by choosing the signs $w_b$, then approximating the sharp interval. Powers of $\zeta^{-1}$ are absorbed by decreasing $c$.

### Sieve precision used here

For completeness split primes into bands $(y^{2^{-j-1}},y^{2^{-j}}]$, $j\ge0$, dropping empty bands. The sum of local densities in each band is bounded absolutely. In band $j$ use the even Bonferroni truncation of order $2\lceil s/32\rceil+2j$ and the odd one of order one higher, with $s=\kappa/\zeta$. The product of the upper polynomials majorizes simultaneous survival. Subtracting from it the sum over bands of the upper minus lower in that band times all other upper bounds gives a minorant, by telescoping. Each modulus is at most $y^{\sum_j (2\lceil s/32\rceil+2j+1)2^{-j}}\le y^s$ for large $s$. The individual gap relative to survival in a band is bounded by a constant times $C^{l}/l!$ with $l$ its odd order, since local proportions stay uniformly below one. The sum of the relative gaps has the required bound. Polynomial coefficients have fixed divisor-power bounds (a term occurring in a gap uses a nonempty subset of that band). These weights also work uniformly for the densities below.

## Positive mass for the quadratic divisor weight

We now sieve only $z$ against all primes $3<p\le y$ and $n_k$ against the inert primes through $y$. Denote the resulting polynomials by $V_b^\pm$. Use $D_i(t)\rho(n_i)$ as first-site weight. Let $M_0$ be its sum over the original progression and interval, without neighbor tests. Then $M_0\asymp X/L^{1/3}$ by the [clean mean and deletion argument](multiplicative.md#returning-to-the-exact-tests). We first show
$$
 \begin{aligned}
 \sum_t D_i(t)\rho(n_i)\sum_{b\mid n_j}V_b^+(t)
              &\asymp \zeta^{-2/3}X/L,\\
 \sum_t D_i(t)\rho(n_i)\sum_{b\mid n_j}(V_b^+(t)-V_b^-(t))
              &\ll e^{-c\zeta^{-1}\log(1/\zeta)}X/L+o_\zeta(X/L).
 \end{aligned}                                                       \tag{6}
$$

A prescription $b\mid n_j$ and index $d$ with assigned tests prescribe a single unit class for $n_i$ modulo $bd$. This includes an extra power for $p\mid b$ in the $z$ test. The [marked large sieve](../sign-transfer.md#transfer-for-a-bilinear-mark) permits replacing this count by the sum of $D_i(t)\rho(n_i)\mathbf1_{(n_i,bd)=1}/\varphi(bd)$ with total error $O_C(XL^{-C})$. To specify the uniformity, use $n_i=am$ as in (5), with prime $a$ ranging over transpositions in the subpower band. For a primitive conductor $q\le L^B$ the fixed-field prime theorem with small moduli still gives arbitrary powers of $L$ since $\log a\ge\sqrt L$. Removing the primes dividing the extra imprimitive modulus costs only $O(L)$ primes per $m$. At larger conductors $q\sim Q$ the separated bound on a dyad $a\sim N_0$, with imprimitive multiple $q\ell$, is
$$
 \ll\frac{L^{O(1)}}{\varphi(\ell)}
       (X/Q+X/\sqrt{N_0}+\sqrt{XN_0}+\sqrt X\,Q).
$$
This follows directly by Cauchy and the primitive large sieve on the two sequences restricted to units at $\ell$, using Perron for the product interval. Here $Q\le X^{2\kappa}$ and $N_0\ge\exp(\sqrt L)/2$. The trivial bound $O(X/\varphi(bd))$ per class and Cauchy absorb the fixed divisor powers counting coefficients, factorizations and assignments. Take $B$ sufficiently large.

For the resulting principal sum fix $n_i$ and $b$ with $(n_i,b)=1$. The outside factor is $1/\varphi(b)$. The local densities are
$$
 \frac{2}{p-1}\ (p\in I),\quad
 \frac1p\ (p\mid b),\quad
 0\ (p\mid n_i),\quad
 \frac1{p-1}\ \text{otherwise}.
$$
The inert case is disjoint from the next two. The band construction applies simultaneously to all these local choices. For the survival product compare with
$$
            (\zeta L)^{-4/3} J_1(n_i),\qquad
 J_1(n)=\prod_{p\mid n,\ p>3}(1+C_1/p),
$$
in the following one-sided sense: for the lower bound omit $J_1$, and for the upper bound choose $C_1$ sufficiently large. The factors at $p\mid b$ change the product by a bounded factor by convergence of $\sum_p p^{-2}$.

The clean-weighted mean of $J_1$ is bounded. Indeed expand over squarefree $e\mid n_i$ with coefficient $C_1^{\omega(e)}/e$. For $e\le\sqrt X$ the clean count is $\ll X/(e L^{1/3})$ by counting clean multiples via the cofactor. For larger $e$ the bound $O(X/e)$ suffices by convergence with a power margin. Also $\sum_b1/\varphi(b)\ll(\zeta L)^{2/3}$ by Euler products. This proves the upper bounds in (6).

For the lower bound restrict to $J_1(n_i)\le C_2$ with $C_2$ sufficiently large, retaining at least half the mass $M_0$. For each such $n_i$ take the Euler product for $\sum 1/b$ at $S,T$ primes through $y$ coprime to $n_i$. It is $\gg_{C_2}(\zeta L)^{2/3}$. Under the associated independent geometric law the sign expectation tends to zero uniformly: the sum of reciprocals of the omitted primes is bounded and the remaining transposition harmonic sum diverges. The mean of $\log b$ is $O(\zeta L)$, so imposing $b\le X^\kappa$ and positive sign retains at least a third of this mass for sufficiently small $\zeta$. This proves (6).

### Rough complementary divisors

Choose a smooth function $H_1$ on $(0,\infty)$ with $0\le H_1\le1$, equal to one through $1/2$, zero past two, and $H_1(x)+H_1(1/x)=1$. On the exact tests $\chi(z)=1$, so
$$
 R(z)=2+2\sum_{q\mid z,\ q>1,\ P^-(q)>y}
                 \chi(q)H_1(q/\sqrt z).                              \tag{7}
$$
Here $P^-$ is least prime factor. The sum is bounded by $2^{2/\zeta}$ even off the exact tests, since the divisors use only the rough part of $z$. Thus we may evaluate (7) against $V_b^+$, at the cost in the second line of (6) multiplied by $O(2^{2/\zeta})$. It suffices to prove that the terms $q>1$ with this polynomial sum to $o_\zeta(X/L)$.

We replace $\mathbf1_{q\mid z}$ by $1/q$ in these terms, with error $O_{C,\zeta}(X L^{-C})$. We give details since $q$ need not be prime and the sieve and the prescribed $b$ are inside the square. We can restrict $q\le 3\sqrt X$. The smooth factor can be separated into twists in $q$, $b$, and $n_j$ by Fourier inversion in the logarithm, with norm $O(L)$: multiply $H_1(e^s)$ by a smooth cutoff equal to one on the relevant $|s|\le2L$, and use one derivative. The twist on $n_j$ is a function of the short and long variables together. To separate it write $n_j=(g_i am+i-j)/g_j$. Frequencies larger than $L^2$ cost arbitrary log savings by integration by parts, since nonconstant derivatives have bounded integral norms with a cutoff of transition width one. At the remaining frequencies replacing $n_j$ in the twist by $g_i am/g_j$ costs $O(L^2/X)$ relatively in absolute error. For these estimates the total absolute mass is $O(X L^{O(1)})$ by ordinary divisor moments and the bounded rough-divisor count, with $\sum_{q\le3\sqrt X}1/q\ll L$ in the comparison term.

On dyads $a\sim N_0$, $m\sim P$, $q\sim Q$ use [Cauchy in $m$ with the sieve inside](multiplicative.md#keeping-the-sieve-inside-the-square). The diagonal $a=a'$ costs $X L^{O(1)}$ in the second moment as for (5). For fixed distinct $a,a'$ expand both copies of the polynomial. The two prescribed classes on $m$ are impossible unless $(a,bd)=(a',b'd')=1$, and when compatible give a single class modulo $D_0=[bd,b'd']$. The rough modulus test is $g_i a m\equiv j-i\pmod q$. We compare the sum of the two centered tests with bounded separated weights in $q,q'$.

* If $(q,q')>1$, the joint congruence is impossible since their common prime exceeds $y>|a-a'|$. The remaining terms cost $O((P/D_0) X^{-\zeta+o(1)}+Q)$ in total: their main terms are bounded by $O(P/(D_0 q q'))$ per pair and the rounding errors by $O(1/q+1/q')$. Sum the harmonic products over a common prime larger than $y$. Crucially the $1/D_0$ stays in the first term. The sum of $1/D_0$ over both prescriptions and indices with absolute weights is $X^{o(1)}$, by grouping by $D_0$ and the divisor bound.
* For coprime $q,q'$ and $Q\le X^{.499}$ use $O(1)$ per pair by CRT. For larger $Q$ use [the inverse phase and Bettin–Chandee bound](beyond-half.md#the-inverse-phase), with $D=D_0 g_i^2 aa'\le X^{5\kappa}$ eventually. The proof (5)–(6) there uses only coprimality with $D$ and between the two moduli, which holds here and is enforced between the moduli by the inverse-sum theorem. The numerator $l(j-i)g_i(a-a')$ is nonzero. Vaaler degree $\lfloor X^{.005}\rfloor$ costs $O(X^{.995})$ in the constant, and the smooth loss is $O(X^{.007})$ since $Q>X^{.499}$. The two mode costs are at most $X^{o(1)}(Q^{1.95}D^{1.1}+Q^{1.875}D)X^{.007}\ll X^{.984}$. Rounding costs $O(Q)$.

All terms without $1/D_0$ thus cost at most $X^{.998+4\kappa+o(1)}$ after the prescriptions and sieve indices, including both short variables. This proves the stated replacement after the Cauchy square root.

Finally the replaced sum has
$$
 \sum_{q>1,\ P^-(q)>y}\frac{\chi(q)}q H_1(q/\sqrt z)
                         \ll_{C,\zeta} L^{-C}
$$
uniformly in $z$ here. Isolate one largest prime of $q$, fix the complementary integer $e$, and sum the prime in its interval starting at $\max(y,P^+(e))$, with a strict lower bound at $y$. The prime theorem modulo three with partial summation gives arbitrary logarithmic savings since $y=X^\zeta$, and $\sum_{e\le3\sqrt X}1/e\ll L$. The remaining absolute weights have bounded logarithmic moments as above. This proves the claim for (7). The constant term in (7) and (6) give the first inequality in (1), completing the proof. ∎

[Integer checks](check_cubic_trace.py) cover the cubic trace, the local norm counts, the rotation and the exponent bounds.
