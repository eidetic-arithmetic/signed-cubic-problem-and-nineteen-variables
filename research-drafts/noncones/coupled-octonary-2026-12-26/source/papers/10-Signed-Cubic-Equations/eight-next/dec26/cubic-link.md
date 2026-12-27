# A cubic in both linking coordinates

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Quinary collision estimate](gauss.md#the-full-rank-one-coupling) · [Comparison with independent valuations](strip.md#comparing-the-short-divisor-intervals)

## The decision

Let
$$
               F=G(x,u)+R(u,v)+D(w),\qquad
                   \dim x=4,\quad\dim w=2
$$
with $u,v$ scalars and degrees at most three over $\mathbf Q$. Assume $G_3(x,0)$ is projectively smooth, every critical Hessian of $G_3(x,1)$ has rank at least two and $D_3$ is squarefree.

**Theorem.** For arbitrary $R$ in eight active variables, integral solubility is decidable on every full rational lattice coset. When the binary quadratic form
$$
                            Q=\partial_v R_3
$$
is nonsingular, smooth integral local points everywhere give a positive weighted asymptotic of order $P^5$ in a scalar subprogression, with a saving of a fixed power of $\log P$, Zariski density and arbitrary finite approximation to smooth local points. This includes $R_3=u^2v+v^3$.

The case $Q=0$ or $Q$ a multiple of $u^2$ has the [hyperplane decision](../noncones/six-square.md#results) on $u=0$. For the other rank-one forms a rational shear of $v$ by $u$ makes $R_3$ a sum of pure cubes by integration in $v$. The lower terms now give either the [additive five plus three decision](../noncones/split.md#theorem) or the [bilinear decision](gauss.md#the-full-rank-one-coupling). In what follows assume $Q$ nonsingular.

We use the [first moment with a power of log saving](rank-one.md#a-logarithmic-saving-for-the-first-moment), including the [geometric and cone arguments](gauss.md#a-gauss-map-at-infinity) to remove its additional test. Its variables are precisely $x,u$. The new assertion needed after Cauchy–Schwarz in $u,\alpha$ is
$$
 \sum_u W(u/P)\int_0^1
       \left|\sum_{v,w} W_1(v/P)W_2(w/P)
                e(\alpha(R(u,v)+D(w)))\right|^2\,d\alpha
                      \ll P^4(\log P)^{o(1)} .                  \tag{1}
$$
Use integral coefficients after the scalar substitution. All weights are smooth and nonnegative with small fixed compact supports and $e(s)=\exp(2\pi i s)$.

## The quotient is a binary quadratic

The integral in (1) counts weighted collisions. For $v=v'$ the [binary collision bound](../../../../research/cubic-norm-strips/four-count.md#two-binary-polynomials) costs $O(P^4)$ after summing $u,v$. Interchange the copies to assume $h=v-v'>0$. Put $E=D(w')-D(w)$. Then
$$
        h\mid E,\qquad \frac{E}{h}
          =\frac{R(u,v)-R(u,v-h)}{h}
          = Q(u,v)+\ell_h(u,v)+b_h ,
$$
where $\ell_h$ has linear coefficients of size $O(1+h)$ and $b_h=O(1+h^2)$. Completing the square gives
$$
             Q(y)= n:=A E/h+c_h ,\qquad
                     y=L(u,v)+t_h\in\mathbf Z^2                 \tag{2}
$$
with fixed positive integers $L,A=L^2$, $t_h$ integral affine in $h$ and $c_h$ an integer polynomial of degree at most two in $h$. Here $L(u,v)$ denotes scalar multiplication. Indeed polarize $Q$ to solve for the translating vector using its fixed inverse matrix, then clear denominators. This substitution is injective.

Take supports around a real pair $(u_*,v_*)$ with $Q(u_*,v_*)\ne0$. By shrinking, $h/P$ is as small as desired, so all collisions have $|n|\asymp P^2$ and $|y|\ll P$. Use a $w$ box where a coordinate derivative of $D_3$ is bounded away from zero on the enlarged box.

For a split quadratic the number of $y$ is $\ll \Delta(|n|)$, where $\Delta$ counts the largest number of divisors in a unit logarithmic interval. Indeed after fixed denominator clearing the two independent integral linear factors both have size comparable to $P$ and their product is a fixed integer times $n$. For a nonsplit form, embed the lattice by a fixed injective linear substitution into the ring of integers of its quadratic splitting field, writing the norm as a fixed nonzero integer times $Q$. Let $\chi$ be the associated quadratic Dirichlet character. By prime factorization the number of ideals of norm $m$ is $r_\chi(m)=\sum_{d\mid m}\chi(d)$. To allow for the fixed multiplier, use
$$
          r(m)=\prod_{p\nmid M}r_\chi(p^{v_p(m)})
                \prod_{p\mid M}(1+v_p(m))
$$
with $M$ divisible by the fixed multiplier. This bounds the ideal count up to a constant regardless of the inert valuations. Both archimedean absolute values of a generator are comparable to $P$, so only boundedly many generators of a given ideal can occur by discreteness of the fixed unit lattice. In all cases the required weight $f(m)$, either $\Delta(m)$ or $r(m)$, is bounded by $\tau(m)$.

### Small and exceptional differences

Let $b(h)=h^{-3}\#\{(w,w')\bmod h:E=0\bmod h\}$. The [density argument](../noncones/mixed-proof.md#mean-of-the-binary-congruence-densities) gives $b(h)\ll_\epsilon h^\epsilon$ and $\sum_{h\le T} b(h)\ll T$. At fixed $h\ll P$, (2) implies $|E|\ll hP^2$. Hence there are $O(P^3 b(h))$ possible pairs $w,w'$ by the [one-coordinate interval count](../noncones/mixed-proof.md#the-ternary-second-moment-without-a-power-loss). With the divisor bound this treats $h\le P^{1/2}$ and also $h$ whose squarefull part exceeds $P^{1/50}$, with total $O(P^{4-\delta})$ for some $\delta>0$. The squarefull part is the product of all prime powers of exact exponent at least two. The number of the latter $h$ is $O(P^{1-1/100})$ by summing multiples of squarefull numbers, of which there are $O(\sqrt T)$ through $T$ by writing them as a square times a cube.

## A second modulus on the quotient

Fix any remaining $h$. Let $\Psi$ be a smooth nonnegative weight on $w,w'$ majorizing the two boxes and the allowed range in (2) together. Take a fixed enlarged product bump in $w/P,w'/P$ times a fixed bump of $(A E/h+c_h)/P^2$ supported where the absolute value is between two positive constants. Thus $\int\Psi\ll hP^3$ by the derivative condition. On the larger boxes the same derivative lower bound holds after rescaling.

Let $g_h(d)$ be the conditional probability for Haar-uniform $w,w'$ at all primes that $d\mid n$ given $h\mid E$. This uses (2) to define $n$ in the local integers. It is multiplicative. For $d\le P^{1/100}$ we have
$$
   \sum_{h\mid E,\ d\mid n}\Psi
         =\frac{b(h)}{h}\,g_h(d)\int\Psi
                               +O(P^{3-1/10}).                 \tag{3}
$$
The main point is the additional divisibility test on a quotient even when the first modulus has size $P$.

Indeed the two conditions are either inconsistent or a single residue condition $E\equiv c\bmod q$ for $q=hd/(A,d)$, by the linear congruence for $E/h$. Apply Poisson summation on classes modulo $q$. The zero frequency gives the stated probability by CRT. At index $m\in\mathbf Z^4$ the real transform is
$$
                     O_N(hP^3(1+h|m|/q)^{-N})
$$
by differentiation since the cutoff has derivatives of order $i$ bounded by $O_i(h^{-i})$ on a region of volume $O(hP^3)$. Thus $|m|>P^{3/100}$ costs arbitrary power savings, even with the trivial normalized finite sum bound one.

For $0<|m|\le P^{3/100}$ expand the congruence by additive characters and group by conductor $s\mid q$. With the factor $1/q$ outside, only $q/s\mid m$ contributes, by summing lifts. At an exact prime factor $p\parallel s$ outside a fixed finite set, the normalized complete sum in four variables is $O(p^{-2})$ by applying Deligne to the two binary factors with linear twists, since $D_3$ is smooth. Other local factors are bounded by one. The product $S$ of good exact prime factors of $s$ is
$$
             S\gg h P^{-1/50}d^{-1}(q/s)^{-1}\gg qP^{-7/100}.
$$
In fact start with primes occurring once in $h$, losing the squarefull part and finitely many bad primes. Remove primes dividing $d$ or $q/s$. These remaining primes suffice. Consequently the normalized finite coefficient is bounded by
$$
             \ll_\epsilon q^{-1}\tau(q) q^{1+\epsilon}
                             q^{-2} P^{14/100}.
$$
Here we counted at most $q$ numerator choices per conductor and absorbed the constant per prime in $q^\epsilon$. Since $q\ge h>P^{1/2}$, even summing over $O(P^{12/100})$ indices and multiplying by $O(hP^3)$ leaves the stated error. This proves (3).

## Averaging the representation weight

We give the details of the transfer of the [short divisor comparison](strip.md#comparing-the-short-divisor-intervals) to this distribution. Uniformly in $h$ one has
$$
 g_h(p^j)\ll (j+1)p^{-j},
 \qquad g_h(p)=1/p+O(p^{-2})\quad(p\nmid Ah)
$$
with fixed constants. For $e=v_p(h)$, the conditional denominator is $b(p^e)p^{-e}$. For any residue of $E$ modulo $p^i$ the probability is at most $b(p^i)p^{-i}$ by character expansion and the triangle inequality on the squared binary sums. The numerator requires one residue at exponent $e+(j-v_p(A))_+$ if consistent. Use $b(p^{e+k})\le b(p^e)+O(k)$ and $b(p^e)\ge1$ from the [binary density formula](../noncones/mixed-proof.md#mean-of-the-binary-congruence-densities). At good primes not dividing $Ah$, Deligne gives the two-sided error $O(p^{-2})$ for every target at the first exponent.

Use the finite positive measure $(P^3 b(h))^{-1}\Psi$ restricted by $h\mid E$. It has bounded mass. Formula (3) identifies its divisibility masses for $|n|$ with those of the independent valuation model of tails $g_h(p^j)$ multiplied by $\int\Psi/(hP^3)\ll1$, with additive error $O(P^{-1/10})$ per $d\le P^{1/100}$. Here $|n|$ is always positive on the support. For clarity, the following details ensure uniformity.

* The fourth divisor moment on either measure (for the independent model on primes $\le z$ below) is at most a fixed power of $\log P$, by the same grouping of prime factors and Euler product as in the comparison. Errors from (3) sum to $o(1)$ even with any fixed divisor power, since the cutoff is $P^{1/100}$.
* Use $L_0=\log\log P$, $z=P^{c\log L_0/L_0}$ with sufficiently small fixed $c$. The event that the part supported on primes through $z$ exceeds $P^{1/100}$ costs any prescribed inverse power of $\log P$ by the same divisor-in-an-interval Rankin bound. Indeed now $\sum_{p\le z} g_h(p)\ll L_0$ suffices, with the same exponent $\lambda=(\log L_0)/(2\log z)$ and the prefactor $\exp(-L_0/(400c))$. The unweighted errors in the union bound are $o(P^{-1/20})$.
* Thus one can compare $f$ on the small-prime part by expanding $\mu*f$ up to $P^{1/100}$. Its absolute value is at most $\tau^2$, so the truncated sum costs at most $\tau^3$ and the overflow is negligible by Hölder. The remaining large primes cost at most $2^{3\log P/\log z}=(\log P)^{o(1)}$ by the divisor bound on that part and the coprime product inequality for $f$.
* In the independent model the primes dividing $Ah$ and any fixed exceptional primes cost at most $\exp(O(1+\sum_{p\mid h}1/p))=(\log P)^{o(1)}$ by (4) of the [strip argument](strip.md#residues-in-a-curved-strip) with the bounds above. Indeed split at $\log P$, using Mertens below and the number of prime divisors above. For the remaining primes, in the case $f=\Delta$ use the identical squarefull and squarefree expansion and [Koukoulopoulos–Tao mean estimate](https://arxiv.org/abs/2306.08615) of that comparison. The missing factors in $\prod(1-g_h(p))$ cost at most the same $(\log P)^{o(1)}$. For $f=r$ each ordinary local mean is $1+\chi(p)/p+O(p^{-2})$ by the tails above. Their product is $(\log P)^{o(1)}$ by the prime number theorem in fixed progressions, again allowing for the deleted primes.

It follows that the weighted pair count for this $h$ with the cost $f(|n|)$ is $\ll P^3 b(h)(\log P)^{o(1)}$. Summing gives (1).

## The real and finite choices

The $x,w$ leading gradients already give critical codimension at least six by fixing $u,v$ and taking the private gradient systems to infinity, where both private tops are smooth. Hence the full cubic is geometrically integral and projects dominantly to $(x,u)$. Choose the scalar subprogressions as in the [rank-one proof](rank-one.md#completing-the-count). The separate dependence of $R$ on $u,v$ does not enter the first collision.

At infinity start with $u=v=0$ and match opposite nonzero values in $x,w$ with the $x$ Hessian invertible and a $w$ derivative nonzero. Perturb $u,v$ slightly to achieve $Q(u,v)\ne0$, maintaining the leading equation by the implicit function theorem. These real conditions and small product supports suffice for the first moment and (1). The [major arc argument](../../../../research/cubic-norm-strips/bridged.md#major-arcs), minor arc Cauchy–Schwarz and the singular-prime decision now apply as in the rank-one proof.
