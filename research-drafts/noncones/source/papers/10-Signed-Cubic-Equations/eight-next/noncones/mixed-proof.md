# A quinary cubic coupled to a unary and a binary cubic

26 December 2026 · [Signed handoff](../HANDOFF-2026-12-26.md#what-remains-for-the-signed-integer-problem) · [Earlier calculation](mixed-next.md) · [Additive splits](split.md#theorem)

The [binary collision input](../../../../research/cubic-norm-strips/four-count.md#two-binary-polynomials) uses [OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281).

## The theorem

Let
$$
 F(x,u,v,w)=G(x,u)+a u v+R(v)+D(w),qquad
 x\in\mathbb A^4,\quad w\in\mathbb A^2,\quad a\ne0 ,
$$
have rational coefficients and degree at most three in each displayed polynomial. Suppose that $R$ has degree three, $D_3$ is squarefree, and $G_3(x,0)$ is projectively smooth. At every critical point of $G_3(x,1)$ over the algebraic closure, assume that its four by four Hessian has rank at least two.

Integral solubility is decidable on every full rational lattice coset. Smooth integral local points at all primes imply a positive weighted asymptotic of order $P^5$ in a scalar subprogression. One can retain arbitrary finite approximation to smooth local points, and the integral points are Zariski dense. The minor arc error here is $o(P^5)$.

There are two second moments. In the first a shared parameter leaves a nine-variable collision. In the second the same parameter supplies a divisibility condition on values of a binary cubic. A mean bound for its congruence densities gives a second moment with no epsilon loss.

## Geometry of the shared collision

Write $C=G_3$, $E(x)=C(x,0)$, and in nine coordinates put
$$
 J(x,x',u)=G(x,u)-G(x',u),\qquad J_3=C(x,u)-C(x',u).
$$
The critical set of $C(x,1)$ is finite by intersection of its projective closure with the four leading gradient equations at $u=0$. There are no singular points of $J_3=0$ at $u=0$, by the same smoothness. At $u=1$, the singular points correspond precisely to pairs of critical points $p,p'$ of $C(x,1)$ with $C(p,1)=C(p',1)$, by Euler's identity. They are geometrically finite. In coordinates $Z=(x-pu,x'-p'u)$ centered at one such point $z$,
$$
             J_3=uQ(Z)+E_0(Z),\qquad E_0=E(Z_1)-E(Z_2).
$$
Here $Q=Q_1-Q_2$, with $Q_i$ the quadratic parts at the two critical points, of ranks at least two. In particular $J_3$ has no radical. A radical direction would be a projective singular point with zero Hessian, whereas at every singular point the Hessian has rank at least four. The affine hypersurface $J=0$ and its leading hypersurface are geometrically integral, since reducibility would give a positive-dimensional singular locus at infinity.

The [affine gradient rank lemma](split.md#a-rank-lemma-for-affine-gradients) now applies to $J$, and also to $J_3$ itself. The rank-$r$ locus of either Hessian has dimension at most $r$. At each later matrix digit an updated corank $d$ requires at least $(d-1)_+$ independent conditions on the new digit in the dimension estimate.

### Contact levels

Use the [common contact incidence for a prime and its square](../../affine-nine/transfer.tex#L20-L97). A positive-dimensional projective contact component outside the singular locus has gradient on one fixed line. A nonzero coordinate of that gradient gives a section of degree two whose zero set lies in the finite projective singular locus. As a nonzero section of positive degree cuts any positive-dimensional projective variety, the projective contact dimension is at most one. At the zero frequency reduction take level two. The [individual cubic bound](six-square.md#primes-and-squares) applies with affine critical dimension one for the prime; at the square the stationary equations give at most two dimensions including the scalar, by taking the gradient equations to infinity. Thus at the good primes the normalized complete sums satisfy
$$
 A_{p^e}(v)\ll p^{ei/2}\qquad(e=1,2),
\qquad
 A_q(v)=q^{-5}\max_{\lambda\bmod q}^{*}|S_q(\lambda v;J)| ,
$$
where $i$ is the highest contact level of the reduction, after the following deletion at level one.

A frequency component of codimension one supported by singular contact lies in one of the finitely many hyperplanes annihilating the singular points. A hyperplane with dense rational points has a rational annihilator. Apply the [common drop in level](one-square.md#two-codimension-calculations) to this line, with its proper exceptional cone retained. Its index is zero because the polynomial is geometrically integral and has no inactive direction. After this deletion a geometrically irreducible codimension-one component with dense rational points must be the dual of the leading hypersurface. If this dual is a hypersurface then its degree is at least three by biduality. The [uniform progression count used for degree at least three](six-square.md#primes-and-squares) gives rational saving $5/3$ at level one.

At level two, suppose a frequency component has codimension at most three. Its general tangent annihilator contains the contact curve. If necessary enlarge this annihilator to a plane projectively. In that plane the contact is cut by the quadrics $\nabla J_3\wedge v$, together with $J_3=0$. If all the quadrics vanish on the plane, the gradient on it lies in the fixed line spanned by $v$. Its zero set then contains a curve since any nonzero scalar section of degree two on a plane vanishes on a curve. This is impossible even if $J_3=0$ is kept as a separate equation, since every zero of the homogeneous gradient is singular on that hypersurface by Euler. Consequently every integral projective contact curve in the plane is a line or smooth conic. On it the fixed-direction gradient has a scalar section of degree two or four respectively, whose zeros are singular points of $J_3$. These points are called marks here. Each curve determines its frequency uniquely.

A line with two marks is fixed by them. A line with one mark has a repeated zero of the gradient there, so its tangent lies in the Hessian kernel modulo the radial line. These tangent directions vary in dimension at most three since $\dim\ker Q\le4$.

If a conic has at least three marks, they fix its plane, since no three distinct points on a smooth conic are collinear. Conics in a fixed plane through three given distinct noncollinear points vary in dimension two. A conic with precisely two marks can be parametrized in vector coordinates as
$$
                 z+t v+t^2\lambda z',\qquad \lambda\ne0 ,
$$
where $z,z'$ are fixed vector representatives of the two marks. At marks of multiplicities $2,2$, $v$ lies in $\ker M(z)\cap\ker M(z')$, $M=\nabla^2J_3$. Each kernel has dimension at most five and $z\notin\ker M(z')$. Indeed in the coordinates at $z$, $M(z)z'=0$ would give $M_Q Z'=0$, while the critical equation at $z'$ would give $\nabla E_0(Z')=0$; the smoothness of $E_0$ would force $z'=z$. Symmetry exchanges the roles. Thus $v$ projectively varies in dimension at most three, and $\lambda$ adds one. At multiplicities $3,1$, use the triple mark as $z$. The tangent can be normalized as $v=a+c z$, with $a\in\ker Q$ horizontal and chosen in finitely many normalized charts. This leaves at most three parameters for $a$ and one for $c$. The condition
$$
                  \lambda M(z)z'+\nabla J_3(v)=0
$$
fixes $\lambda$.

For a conic with one mark, of multiplicity four, choose coordinates at $z$. By changing the parameter fixing the mark, take
$$
                Z=t a+t^2 b,\qquad u=1+c t^2
$$
with $a$ normalized in finitely many tangent charts. The vanishing of the first three coefficients of the gradient requires $a\in\ker Q$ and, on each of the two blocks,
$$
      M_{Q_i}b_i+\nabla E(a_i)=0,\qquad M_E(a_i)b_i=0.
$$
Here $Q_i$ and $E$ may both carry the sign of their block. Euler's identity and pairing the second equation with $a_i$ give $Q_i(b_i)=0$. If $a_i=0$, the choices for $b_i$ have dimension at most two. If $a_i\ne0$ and $Q_i$ has rank two, the first equation and $Q_i(b_i)=0$ put $\nabla E(a_i)$ on at most two fixed lines. The gradient of the smooth homogeneous $E$ is finite, giving at most one dimension for $a_i$. For any such $a_i$, $M_E(a_i)a_i=2\nabla E(a_i)\ne0$ and $a_i\in\ker Q_i$, so the remaining freedom in $b_i$ has dimension at most one. For rank at least three, $\ker Q_i$ has dimension at most one, and the same argument gives at most one dimension in total. The two blocks therefore have dimension at most four. Removing one for the tangent normalization and adding one for $c$ still gives dimension at most four.

In each case the eligible curves give at most a four-dimensional projective family of frequencies. A component of projective codimension at most three in the projective eight-space of frequencies has dimension at least five. This contradiction proves geometric and rational codimension at least four. Including the origin at level two, the two lists in nine affine frequency coordinates are consequently
$$
           (c_0,c_1,c_2)=(0,1,4),\qquad
           (\rho_0,\rho_1,\rho_2)=(0,5/3,4).
$$

## The ternary second moment without a power loss

Allow arbitrary fixed smooth product weights on a box of scale $P$ with $v/P$ in an interval away from zero and with one coordinate derivative of $D_3$ bounded away from zero on the enlarged $w/P$-box. Assume nonnegative weights. The second moment to be bounded is
$$
  \sum_u W(u/P)\int_0^1\left|
  \sum_{v,w} W_1(v/P)W_2(w/P)e\big(\alpha(R(v)+D(w)+a u v)\big)
  \right|^2d\alpha .
$$
It is at most a constant times the number of collisions in the support. When $v=v'$, the [binary collision theorem](../../../../research/cubic-norm-strips/four-count.md#two-binary-polynomials) gives $O(P^2)$ pairs $(w,w')$, including the finitely many planes. The choices of $u,v$ give total $O(P^4)$.

For $h=v-v'\ne0$, let $m=|h|$. Each collision satisfies
$$
       D(w)-D(w')\equiv0\pmod m,\qquad
                  |D(w)-D(w')|\ll m P^2 .
$$
For fixed $h,w,w'$, there are $O(1)$ choices of $v$. In fact the quotient $(R(v)-R(v-h))/h$ has derivative of magnitude $\asymp P$ on the intersection of the two $v$-intervals. The allowed $u$'s confine this quotient to an interval of length $O(P)$. Each $v$ gives at most one $u$ because $a h\ne0$.

Let $N_D(m)$ be the number of residue quadruples with $D(w)=D(w')\bmod m$. For fixed values of the other three coordinates, the real inequality restricts the remaining coordinate, chosen by the derivative condition, to an interval of length $O(m)$. In this interval each allowed residue occurs $O(1)$ times. The other three coordinates have multiplicity $O((P/m)^3)$ per residue triple, since $m\ll P$. Thus the off-diagonal contribution is at most
$$
                      P^3\sum_{m\ll P} N_D(m)m^{-3}\ll P^4 .
$$
The last estimate follows from the next density calculation.

### Mean of the binary congruence densities

Write $b_p(j)=N_D(p^j)p^{-3j}$ with $b_p(0)=1$. Orthogonality and grouping the additive characters by conductor give
$$
       b_p(j)=1+\sum_{i=1}^j c_p(i),\qquad
       c_p(i)=\sum_{\substack{s\bmod p^i\\(s,p)=1}}
         \left|p^{-2i}\sum_{w\bmod p^i}e_{p^i}(sD(w))\right|^2 .
$$
At all good primes the smooth leading form gives $c_p(1)\ll p^{-1}$ by Deligne. At every power the first differencing in $w$ leaves a quadratic phase with Hessian $M_D(h)=\nabla^2D_3(h)$ at increment $h$. The quadratic Gauss bound gives
$$
 \left|p^{-2i}\sum_w e_{p^i}(sD(w))\right|^2
 \le p^{-i}\operatorname{Avg}_{h\bmod p^i}
                            |\ker(M_D(h)\bmod p^i)|^{1/2}.
$$
The matrix pencil has injective coefficient map and its determinant is a nondegenerate binary quadratic: over the algebraic closure send the three distinct roots of $D_3$ to those of $w_1^3+w_2^3$, whose Hessian determinant is a nonzero multiple of $w_1w_2$. At a good prime the primitive increments with $v_p(\det M_D)\ge k$ have proportion $O(p^{-k})$ by the simple projective roots, and the first elementary divisor is a unit. For a fixed remaining prime the first elementary-divisor valuation is uniformly bounded on primitive increments by injectivity. The same proportion is $O_p(p^{-k})$: on the compact primitive projective charts the zeros, if any, are simple over $\mathbb Q_p$, so one may use fixed small neighborhoods where the valuation of the derivative is fixed, and the complement has bounded valuation. Therefore the mean of the truncated square root of the determinant valuation factor on primitive increments is bounded. An increment with common factor $p^j$ costs an extra $p^j$ in the kernel square root and has proportion at most $p^{-2j}$. The zero increment contributes $p^{-i}$ to this average. This proves $c_p(i)\ll 1$ uniformly at the good primes and $c_p(i)\ll_p1$ at the other primes.

By CRT the density $b(m)=N_D(m)m^{-3}$ is multiplicative. It is the divisor sum of the nonnegative multiplicative function with prime-power values $c_p(i)$. Its mean over $m\le L$ is bounded by
$$
              \prod_p\left(1+\sum_{i\ge1} c_p(i)p^{-i}\right)<\infty .
$$
The convergence uses the $O(p^{-1})$ bound on the prime increment and the bounded estimates on higher increments. This proves the second moment.

## The nonary collision mean

Write $S_q(v;J)$ for the sum over unit scalars $s$ and all $z\bmod q$ of $e_q(sJ(z)+v\cdot z)$. First keep the original integral coefficients at good primes. At each other prime choose a scalar progression in $(x,u)$ on which a first derivative in $x$ and the determinant of the $x$-Hessian of $G$ have fixed finite valuations. Use the same progression for each copy of $x$. The transformed collision then has a fixed derivative valuation and a fixed order-eight Hessian minor valuation, since the blocks in $x,x'$ are disjoint. These progressions may be taken as part of the progression used for $F$, as explained below. Write $J'$ for the collision after substitution. At good primes translation and unit scaling preserve the absolute bounds.

Take $q\asymp X$ and $B=X^{1/3}$; all frequency boxes use the maximum norm. Write $q=r\ell$ with $r$ containing exceptional primes and factors with exponent at least three. At the remaining cube-free modulus $\ell$, let $E(\ell,v)$ be the product of exact squares and of prime factors at positive reduced level. In a progression of modulus $M$ prime to the varying $\ell$, consider a box of radius $Y\ge1$ in the progression coordinates. For $\ell\asymp D$, and any fixed sufficiently small $\tau>0$, the bounds above give
$$
 \frac{1}{D Y^9}\sum_{\ell\asymp D}\sum_{\substack{z\\v=v_0+Mz\ne0}}
    E(\ell,v)^\tau A_\ell(v)
 \ll_\epsilon L^\epsilon\max\{1,(D/Y^3)^{4/3}\}.                 \tag{1}
$$
Here $L\ge2$ bounds all the data including the frequency height. To verify (1), use the [cube-free divisor grouping](six-square.md#a-tail-bound-at-all-moduli). For rational level $j\ge1$ its charge is at most $D^{j/2+\tau}$ up to $L^\epsilon$. The rational progression count gives the factor $Y^{-\rho_j}$; use $\rho_1/3=5/9>1/2$ and $\rho_2/3=4/3>1$. At rational level zero the unrestricted factor pays the exact-square weights at bounded mean cost. The exceptional reduced levels one and two, of respective dyadic sizes $d_1,d_2$, cost at most $d_1^{-1/2+\tau}d_2^\tau$. The [unknown divisor sieve](one-square.md#cube-free-moduli-in-a-progression) with the level-two codimension four saves $\min(Y,\operatorname{rad}(d_2))^3$, where $d_2$ denotes the actual product in the divisibility condition and its radical is at least a constant times the square root of the dyadic size. One of the four projected coordinates is used to reveal the divisor. The saving absorbs the level-two charge when $Y\ge D^{1/3}$; below this threshold it costs at most an additional factor $D/Y^3$. This gives (1).

For a good power $p^e$ of $r$, write $e=3j+i$ with $i=-1,0,1$. The [Taylor estimate](one-square.md#a-shorter-period-at-fifth-powers) in nine coordinates without an extra Gauss sum gives after removing $p^{e/2}$ a frequency majorant of period $p^j$:
$$
 p^{-j}\sum_{\alpha\bmod p^j}^*
 \sum_{\substack{U\bmod p^j\\\alpha\nabla J(U)\equiv-v\bmod p^j}}
                  p^{(\sum_{a<j}d_a+i d_{j-1})/2}.
$$
Here $d_a$ is the number of elementary divisors of the Hessian at $U$ divisible by $p^{a+1}$. To see the normalization, in the Taylor formula the vector powers contribute $p^{9e/2}$ before the weight, the scalar sum costs $p^e$, and $9e/2+e-5e=e/2$. The unit multiplier on the frequency permutes the scalar classes. If the majorant is of period $p^\nu$, let $K^e p^\mu$ bound its mean. For $e=5$ use two majorants:
$$
\begin{array}{c|cc}
 &\nu&\mu\\\hline
 e=5,\ d_0\le3&1&3/2\\
 e=5,\ d_0\ge4&2&-2\\
 i=-1,\ j\ge3&j&(j-3)/2\\
 i=0&j&(j-1)/2\\
 e=4&1&0\\
 i=1,\ j\ge2&j&j/2
\end{array}                                                       \tag{2}
$$
Averaging leaves the mean Hessian weight because each scalar and vector class fixes one frequency class. The rank lemma gives first saving $d_0$, and later savings $(d_a-1)_+$, just as in the [successive lower-block argument](one-square.md#a-shorter-period-at-fifth-powers). An ordinary later weight digit costs at most $1/2$ after its saving, a doubled last digit costs at most one, and an omitted last digit costs at most zero. For $i=-1,j\ge3$, the first digit absorbs the second using $d_1\le d_0$. At five, the retained full period has weight $p^{d_0/2}$, giving the $d_0\ge4$ row. In the $d_0\le3$ row, for a given scalar lift at most $p^{d_0}$ second vector digits meet the gradient congruence. Drop that congruence after charging this many lifts. The exponent after averaging over the first class is now $3d_0/2-d_0\le3/2$.

At a fixed prime in the progression use $a=\lceil e/3\rceil$, $t=e-2a$, for $e\ge3$. The [fixed derivative and minor argument](../../nonary/powers.tex#L139-L152) gives a majorant of period $p^a$. Before the quadratic sum its Taylor classes $(s,U)$ satisfying $J'(U)=0\bmod p^a$ number $O_p(p^{9a})$, by the fixed derivative valuation. The order-eight minor bounds the quadratic sum by $O_p(p^{5t})$. The factor $p^{10a+t-5e}$ includes the remaining scalar lifts and the normalization. Averaging the majorant over the $p^{9a}$ frequencies therefore gives $O_p(p^t)$, which is $O_p(p^{e/2})$. For $e=1,2$ use the bounded complete sum at the fixed prime. For $e\ge3$, $3a-e\le2$.

Multiplying (2) and the fixed-prime majorants, let $M$ be their period and $H_r$ their product mean after removing $r^{1/2}$. Applying (1) in each class with $Y=B/M$ and $D\asymp X/r$, then summing classes, gives normalized cost
$$
  \ll_\epsilon L^\epsilon r^{-1/2} H_r
             \max\{1,(M^3/r)^3\}                                \tag{3}
$$
for the $E^\tau$-weighted sums. The exponent three can be used since it is larger than $4/3$. If $Y<1$, each class has boundedly many vectors. For each vector the cube-free sum divided by $D$ is $O_\epsilon(L^\epsilon D^{1+\tau})$, since no level exceeds two. Its normalization costs an additional $(M/B)^9\asymp (M^3/r)^3 D^{-3}$, so (3) still holds.

At every good power the exponent in (3), excluding $K^e$, is
$$
                -e/2+\mu+3(3\nu-e)_+\le-1 .
$$
The two equality cases are the short period at five and the row at eight. At a fixed prime the extra power from $3a-e$ costs only a fixed constant. For $e\ge9$ the exponent in (3) is at most $-e/3+5/3$, by the rows of (2), so a single finite enlargement of the fixed-prime set before choosing progressions absorbs the $K^e$ factors there with a summable margin. At the remaining bounded exponents the constant is bounded per prime. Thus the sum of (3) over $r\asymp R$ is $O_\epsilon(L^\epsilon)$, by inserting an arbitrarily small power of $r^{-1}$ in the Euler product and allowing an arbitrarily small power of $L$. This gives the complementary bound $O_\epsilon(L^\epsilon E^{-\tau})$ on blocks with $E(\ell,v)\asymp E$.

For the other bound on those blocks, the [first Gaussian estimate](../../nonary/powers.tex#L165-L241) gives $O_\epsilon(r^{1/2+\epsilon}b_2)$ for the mean of $A_r$ in the full box of radius $B$. Its rank inputs here are at least as strong as those used in that proof: affine Hessian rank-$i$ loci have dimension at most $i$, and the rational leading rank count is $O(L^i)$ in a box of radius $L$. The quadratic second difference is still the leading Hessian, multiplied by a fixed scalar on the subprogression. The factor $b_2$ is supported on odd exponents at least five. The remaining modulus has pointwise mean $O_\epsilon(L^\epsilon E^2)$, either directly from the level-two bound or by the [single-frequency grouping](../../nonary/sieve.tex#L28-L67). As in the [rough mixed estimate](../../nonary/mixed.tex#L20-L38), summing over $r\asymp R$ therefore gives $O_\epsilon(L^\epsilon E^2R^{-1/20})$. Interpolation with (3) yields
$$
 \frac{1}{XB^9}
 \sum_{\substack{q\asymp X\\r\asymp R}}
 \sum_{\substack{v\ne0\text{ in the box}\\E(\ell,v)\asymp E}}
               A_q(v)\ll_\epsilon L^\epsilon (RE)^{-\kappa}
$$
for some $\kappa>0$.

For completeness, the ordinary primes satisfy the required mean bounds. The projective affine closure has singular dimension at most one, since any positive-dimensional affine singular component meets the singular set of $J_3$ at infinity. Its boundary has singular dimension zero. The [projective point count and Parseval calculation](../../nonary/mixed.tex#L126-L148) give $N_p=p^8+O(p^5)$ and the complete second moment $1-1/p+O(p^{-3/2})\le1$ for sufficiently large $p$. The level-zero factors are individually bounded. At the exceptional factors of $b=rE$ the complete means at exponents one and two are $O(p^{-1/2})$ and $O(1)$ because $c_i\ge i$. These estimates and the just-proved large-factor bound verify all the inputs to the [tightness and small-box proof](../../nonary/mixed.tex#L194-L249). The proof works for the actual scalar multipliers on the ordinary factors, which are fixed per modulus. Consequently, for some $\sigma>0$, the normalized mean of $q^{-5}|S_q(v;J')|$ on $b>H$ is
$$
                   \ll_\epsilon H^{-\sigma}+X^{-\sigma}(1+|v_0|/B)^\epsilon .
$$
On a box of radius $L_0\le B$ the corresponding unconditional bound is
$$
                   \ll_\epsilon (L_0/B)^9+X^{-\sigma}(1+|v_0|/B)^\epsilon .
$$
The frequency $v=0$ is omitted in these two assertions.

## Subtracting the major arcs

The [ordinary Fourier and signed limit](../../affine-nine/limit.tex#L1-L104) now apply to $J'$. Their geometric input is the absolute irreducibility of the affine hypersurface and the ordinary affine Fourier transform on the open away from the boundary contacts. This is precisely the situation of [the Fourier construction](../../affine-nine/fourier.tex#L1-L260), which uses a resolution of the affine hypersurface and its boundary. Its argument allows an affine singular locus. The arithmetic inputs are the tightness estimates just established and the ordinary Parseval bound. Thus on boxes at $q\asymp X$, $v\asymp X^{1/3}$, the normalized signed mean against a fixed continuous test function tends to zero. For comparison with the untransformed Fourier sums at ordinary primes, use the actual scalars and translation character as in the cited limit.

For the zero frequency the series converges absolutely with a power margin. The critical codimension of $J_3$ is eight, so the [all-power individual cubic estimate used for the major arcs](../../../../research/cubic-norm-strips/bridged.md#major-arcs) gives an individual normalized bound $O_\epsilon(q^{-2+\epsilon})$ at prime powers, and the good-prime bound $O(p^{-4})$ at the first power. Summing the scalar loses one power, which is admissible at all exponents. The transformed $J'$ has smooth local points everywhere, for example on the diagonal with a nonzero $x$-derivative. For the real variable use a product weight on $x,x',u$ positive about a smooth leading diagonal point with invertible $x$-Hessians. The Hessian of the collision has rank at least eight there, and the seven-row real estimates in [the nonary circle argument](../../nonary/circle.tex#L132-L216) are applicable. This gives
$$
 \sum_{J'(z)=0}\omega(z/P)
                  =P^6(\mathfrak S_J\mathfrak J_J+o(1)).
$$
The same singular series and real integral give the major arc contribution to the ordinary circle integral for $J'$. Indeed this is the [major arc expansion](../../../../research/cubic-norm-strips/bridged.md#major-arcs) with the same product weight and the zero-frequency normalization above. The real weight can be supported in the same small box, and the first derivative stays nonzero there. Subtracting, for fixed sufficiently small $\delta>0$ and $\mathfrak m$ the complement of the arcs with $q\le P^\delta$ and width $P^{-3+\delta}$, gives
$$
 \sum_u W(u/P)\int_{\mathfrak m}
       \left|\sum_x W_0(x/P)e(\alpha G'(x,u))\right|^2d\alpha=o(P^6).
$$
Here both copies of $x$ use the same progression and the same weight. The integral is nonnegative, and the product of those weights with the $u$-weight is exactly the collision weight.

## Progressions, real boxes and the decision

The critical codimension of $F_3$ is at least seven. In the ternary block the critical locus is zero, and in the quinary block it has dimension at most one by the critical-set calculation above. Thus $F$ is geometrically integral. Its projection to $(x,u)$ is dominant because the polynomial in $v,w$ has nonconstant fixed leading part. The polynomial $\det G_{xx}$ is not identically zero, since the finite gradient of the smooth $E$ is separable in characteristic zero, and neither is an appropriate $x$-derivative. Smooth $p$-adic patches on $F=0$ are Zariski dense. At the finitely many fixed primes select smooth local points in the required patches with these two quantities nonzero, and take small scalar progressions fixing their valuations. The exceptional set of primes can be chosen before the progression, since the good-prime estimates are those for the untransformed polynomial and a unit substitution preserves them. Any full lattice coset is a finite union of products of common scalar progressions after clearing denominators. Local approximation to prescribed original points is retained by choosing a subcoset using CRT.

For the real box take $u=0$, $v\ne0$, $w$ with a nonzero derivative of $D_3$, and $x$ with $E(x)\ne0$ and invertible Hessian. One can ensure $R_3(v)+D_3(w)\ne0$, then match the opposite value by scaling $x$ by a nonzero real scalar. The $x$-gradient is nonzero there by Euler, and so is the gradient of $J_3$ at the resulting diagonal point for the first moment. Shrink to real product boxes. The scalar progression multiplies the leading form by a common cube and does not change these conditions. Its translation of $auv$ adds only terms in one scalar each, absorbed into $G'$ and $R'$, along with a changed nonzero coefficient of $uv$.

The first and second moments on these boxes give $o(P^5)$ on the minor arcs by Cauchy–Schwarz in $(u,\alpha)$. On the major arcs the [major arc argument](../../../../research/cubic-norm-strips/bridged.md#major-arcs) applies to $F$, with its critical codimension and smooth local points. The real integral is positive by the chosen smooth point. Taking a smaller smooth local patch away from a proper closed set proves Zariski density. Run the [singular-prime test](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/localdecision.tex#L35-L88) alongside enumeration of integral points. This gives the decision, including inputs with no smooth integral local point at one or more primes.

## An example with two degenerate critical directions

Take
$$
  G_3(x,u)=x_1^3+x_2^3+x_3^3+x_4^3+u(x_1^2+x_2^2)+u^3,\qquad
  R(v)=v^3,\qquad D(w)=w_1^3+2w_2^3 .
$$
The four critical points of $G_3(x,1)$ have $x_1,x_2\in\{0,-2/3\}$ and $x_3=x_4=0$. Their Hessian entries in the first two coordinates are each $\pm2$, and the remaining diagonal entries vanish. Thus each critical Hessian has rank two. Taking $G(x,u)=G_3(x,u)+x_1$ and $a=1$ gives a smooth integral zero at the origin at every prime and hence the positive asymptotic above.
