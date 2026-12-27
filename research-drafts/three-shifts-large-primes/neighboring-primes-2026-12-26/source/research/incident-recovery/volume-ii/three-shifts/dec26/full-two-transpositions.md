# Prescribing two transposition primes above the square root

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The single transposition identity](full-transposition.md#detecting-a-single-transposition) · [Two allowed classes among three large primes](../cofactor-moments.md) · [Rough divisor comparison](cubic-trace.md#rough-complementary-divisors)

Keep the [notation of the single-site result](full-transposition.md), in particular $t\equiv3\pmod{108}$, $X<t\le2X$, $n_l=(t-l)/(3-l)$, $y=X^\zeta$, and $T$ the transposition primes. Choose two sites $j,k$ in advance. Let $b_l$ be the entire part of $n_l$ supported through $y$ and $z_l=n_l/b_l$.

**Theorem.** For every sufficiently small fixed $\zeta>0$, there are $\gg_\zeta X/\log X$ distinct parameters with all three $b_l$ clean and with the following on **both** $l=j,k$.
$$
 b_l\le y^{1/8},\qquad \chi(b_l)=-1,\qquad z_l=p_l h_l
 \quad\text{squarefree},\qquad
 p_l\in T,\quad p_l>X^{.512},\qquad
 h_l\text{ supported on }S\cup I .
$$
Thus the class of each of two specified large primes is prescribed, and they are the only transpositions above $y$ on those sites. The complementary factors can still contain inert primes.

The two individual short-prime charges add up to more than the whole mass. To recover their intersection, one can prescribe a transposition through $X^{.025}$ on one side and test the whole other side. The calculation needs **composite** rough divisors through $X^{.5125}$.

## Replacing one differentiated weight

Take a Lipschitz function $f:[0,\infty)\to[0,1]$ equal to one through $1/16$, zero from $1/8$ onward. Use the weight
$$
 W=\left(\prod_{l=i,j,k}\rho(b_l)\right)
   \prod_{l=j,k}\mathbf1_{\chi(b_l)=-1}f(\log b_l/\log y).
$$
Write $D_l=D(z_l)$ as in [(1)](full-transposition.md#detecting-a-single-transposition), $c_l=1-\log b_l/L$, and $a=.512$. Let $E_l$ equal $D_l$ if $z_l$ is squarefree with exactly one transposition prime and that prime is $\le X^a$, and zero otherwise. Write $B_l$ for the same expression with $a$ replaced by $\beta=.025$. In the estimates below, $o(\zeta)$ means the upper limit in $X$ first, then $\zeta\downarrow0$, divided by $\zeta$ tending to zero.

For $F_k$ any of $D_k,E_k,B_k,c_k,1$ we have
$$
         \sum_t W(D_j-c_j)F_k=o(\zeta)\frac X{\zeta L},\qquad
 \sum_t W(B_j-(\beta-\zeta))F_k=o(\zeta)\frac X{\zeta L}.               \tag{1}
$$
The same holds with $j,k$ interchanged. To prove it, expand $D_j$ by [(3)](full-transposition.md#the-complementary-sum). Its constant term differs from $c_j$ by $O(1/L)$. The three-site upper sieve bounds the mass of $W$ by $O(X/(\zeta L))$. All the additional weights are bounded at fixed $\zeta$ by $2^{O(1/\zeta)}$.

Use the subpower deletion on site $k$ as in [the rough divisor comparison](cubic-trace.md#rough-complementary-divisors). A deleted transposition $r$ in the band $\exp(\sqrt L)<r\le\exp(\sqrt L\log L)$ changes neither $z_k$ nor $\rho(b_k)$ when removed. The sign test on $b_k$ becomes a positive sign test on $b_k/r$. In the continuous cutoff and $c_k$ the removal changes the argument by $o_X(1)$ at fixed $\zeta$. The resulting error on the exact tests is negligible by the same three-site bound. The missing and repeated deletions have negligible mass by [the deletion argument](multiplicative.md#reading-all-but-one-prime-and-choosing-the-table-at-the-erased-prime). Thus all $k$ weights including the reciprocal multiplicity can be put on the single cofactor $n_k/r$ before applying Cauchy.

Use the two small sieve polynomials of level $X^{10^{-6}}$ for roughness of $z_j$ and the inert test on $i$, after prescribing $b_j\mid n_j$. To bound their gap on the exact $k$ weight, keep only the small inert test on $k$ and take absolute bounds $2^{O(1/\zeta)}$ for everything else, including the rough divisor expression extended off the exact tests. The gap is nonnegative. Multiply by a band upper polynomial for that remaining test at the same level. At each $b_j$, all sieve roots are disjoint whenever more than one occurs at a prime, as $b_j$ is clean. At primes dividing $b_j$ only the roughness exclusion remains in the divided progression. The band polynomials in [sieve precision](cubic-trace.md#sieve-precision-used-here) therefore bound the summed gap, before the exponential absolute bounds, by
$$
 \ll \exp(-c\zeta^{-1}\log(1/\zeta))
 \frac X{108}\sum_{b_j}\frac1{b_j}
 V_*(y)V_I(y)^2J +O(X^{.01}).
$$
Here $c>0$ is absolute and $J$ is the local product in [the reference count](full-transposition.md#detecting-a-single-transposition). For clarity, in the independent prime model used to evaluate these polynomials, write the band upper bound for a hit count $N$ as $\mathbf1_{N=0}+e_N$, with $0\le e_N\le\binom Nl$ at the odd gap order $l$. For the two counts in a band the expectation of the product of two such binomial bounds is at most $A^{l+l'}/(l!l'!)$ for an absolute $A$. Indeed overlapping prime sets are impossible and the two sums of densities are bounded. The probability of no hit in either count in a band is bounded below absolutely. Thus the product of the two upper polynomials in each band has expectation equal to this joint survival up to relative $O(A_1^l/l!)$ when the two orders are equal. The band in the gap costs just that relative error, and summing over its possible indices gives the displayed exponential saving. The CRT errors have the stated bound by summation over the two levels and $b_j\le X^{\zeta/8}$. Since $\sum 1/b_j\ll (\zeta L)^{2/3}$ this is adequate after multiplication by $2^{O(1/\zeta)}$.

With the polynomial inserted the signed sum saves arbitrary logarithmic powers by the same comparison as (3) there. In detail the short deleted variable is $r$, the cofactor has a bounded weight at fixed $\zeta$, and the index $b_j$ and the sieve index are both at most $X^{10^{-6}}$. These are precisely the bounds for the diagonal and the inverse-phase estimate of [the rough divisor proof](cubic-trace.md#rough-complementary-divisors). The logarithmic multiplier is separated as in the single-site proof. The replaced reciprocal sum over the rough divisor vanishes to every logarithmic order by the prime theorem for $\chi$. This proves the first comparison.

### A short prime and a complementary divisor

On squarefree $z=z_j$ of negative sign,
$$
 B_j=2\sum_{p\in T,\ y<p\le X^\beta}
       \frac{\log p}{L}
       \sum_{P^-(q)>y}\mathbf1_{pq\mid z}\chi(q) H_1(q/\sqrt{z/p}).
$$
Here $P^-(1)=\infty$ and $H_1$ is the complementary cutoff in the earlier expansion. This is [(1) of the single-site argument](full-transposition.md#detecting-a-single-transposition) with $R(z/p)$ paired since $\chi(z/p)=1$. If another transposition remains then $R(z/p)=0$. The right side stays bounded by $2^{O(1/\zeta)}$ on extension to nonsquarefree integers or off the exact roughness tests, since only rough prime factors occur in $pq$. The repeated large factors are negligible as in that proof.

Apply exactly the same deletion and sieve replacement. Group the new divisibility tests by $u=pq$, which is rough through $y$ and at most $3X^{.5125}$ on the support. Mellin separation of the cutoff as in [the rough divisor argument](cubic-trace.md#rough-complementary-divisors) costs a logarithmic factor, after which the coefficients on $u$ are bounded at fixed $\zeta$ since it has at most $O(1/\zeta)$ possible marked primes. Retain the height-independent bound $3X^{.5125}$ in this separation.

We replace $\mathbf1_{u\mid z}$ by $1/u$. We detail the larger range because using a fixed Fourier truncation at all scales would lose the gain. Work on $u\sim Q$ with Cauchy in the long variable as before. The diagonal and the overlapping pairs $(u,u')>1$ are unchanged. In the latter the joint test is impossible since every common prime exceeds the difference of the deleted primes. The remaining cost at fixed small prescriptions of combined modulus $D_0$ is $O((X/D_0)X^{-\zeta+o(1)}+Q)$, and the reciprocal $1/D_0$ sums with divisor-power costs to $X^{o(1)}$. For coprime pairs and $Q\le X^{.4999}$ use $O(1)$ per pair.

For larger $Q$ apply [the inverse phase and (6)](beyond-half.md#the-inverse-phase) with $D\le X^{5\cdot10^{-6}}$ as in the rough divisor argument. The Vaaler degree is now
$$
           \left\lfloor X^{.0001}\max(1,Q^2/X)\right\rfloor.
$$
The constant term costs $O(X^{.9999})$. The loss from restoring the smooth factor is $O(X^{.0003})$ since it is bounded by one plus the degree times $X/Q^2$. The maximum degree is $O(X^{.0251})$, so the nonzero inverse numerator, bounded by the degree times a subpower, still gives a bounded parameter factor in Bettin–Chandee. The two mode exponents are at most
$$
 1.95(.5125)+1.1(.000005)+.0003<.9997,\qquad
 1.875(.5125)+.000005+.0003<.962 .
$$
All costs without $1/D_0$ thus retain a power saving even after the $X^{4\cdot10^{-6}+o(1)}$ prescriptions and short variables. This proves the replacement. The reciprocal terms $q>1$ save every logarithmic power by summation over the largest prime of $q$ at each $p$, as above. For $q=1$ the smooth cutoff is one and the reciprocal sum gives $2\sum_{p\in T,y<p\le X^\beta}(\log p)/(pL)=\beta-\zeta+o_X(1)$. The same gap estimate returns to the exact tests. This proves the second comparison in (1).

## The reference count and the short prime

Let $b,b'$ range over allowed negative-sign parts through $y^{1/8}$ with $(b,b')=1$, and put
$$
 F(b)=f(\log b/\log y),\qquad
 U_{bb'}=\frac X{108bb'} V_*(y)^2 V_I(y) J
       \prod_{q\le y,\ q\in G,\ q\nmid bb'}\frac{1-2/q}{(1-1/q)^2}
       \prod_{q\mid bb'}(1-1/q)^{-1}.
$$
Then
$$
                M_2=\sum_{b,b'}F(b)F(b') U_{bb'}\asymp X/(\zeta L).
$$
Indeed the factors beyond $J$ are bounded below absolutely. For the lower bound take the two independent harmonic laws on $G$-supported integers through primes $y^\epsilon$ for small fixed $\epsilon$. Their sign pair tends to uniform even after conditioning on no shared primes through any fixed threshold, by the divergent transposition harmonic sum. The probability of no common prime is bounded below by $\prod_{q>3}(1-q^{-2})$. The probability of a shared prime above a large fixed threshold is uniformly small by the tail of $\sum q^{-2}$. Markov's inequality on the two logarithms costs $O(\epsilon)$ to restrict both sizes to $y^{1/16}$. Each restricted harmonic supply before conditioning has size $\asymp_\epsilon(\zeta L)^{2/3}$. The upper bound follows by Euler products, since the extra factors on $q\mid bb'$ change the harmonic products by bounded ratios.

The fundamental lemma and CRT yield
$$
                    \sum_t W=(1+o(\zeta))M_2.                       \tag{2}
$$
Indeed the two divisibilities give one progression of modulus $108bb'$. At inert primes exclude three roots. At allowed primes not dividing $bb'$ exclude two, and at primes of $bb'$ just one for the extra valuation. The product is exactly the one displayed. The simultaneous sieve level $X^{10^{-6}}$ suffices as above.

We claim
$$
                 \sum_t W E_j= (a-\zeta+o(\zeta))M_2 .            \tag{3}
$$
Fix $b,b'$ and $p\in T$ with $y<p\le X^a$. As in [the norm count](full-transposition.md#a-norm-in-a-progression), set $n_j=bp h$ and count with $R(h)$, discarding squarefreeness. The length scale for $h$ is $H=X/(bp)\ge X^{.48}$ for small $\zeta$. Impose $b'\mid n_k$ and exactness of both parts, and the inert test on $i$ through $y$. The main term before multiplying by $\log p/L$ is
$$
                        (2/p+o(\zeta)/p)U_{bb'} .
$$
To verify the local factors, the area with the prescribed class modulo $Q_j$ contributes $2L_6 X/(108bp)$ as in the cited count. At $q\mid b'$ with $q^e\Vert b'$ the norm is prescribed to a nonzero unit modulo $q^e$, with one further lift excluded. This costs
$q^{-e}(1-\chi(q)/q)(1-1/q)$ by nonsingular lifting. At $q\mid b$ just exclude zero norm. At the other primes through $y$ exclude zero and either one or two further nonzero classes according as $q\in G$ or $I$. In every case the extra factor over the integer progression density is $1-\chi(q)/q$. Their product cancels $L_6$ in the limit at fixed $\zeta$.

For the error one can impose the full extra lifts at primes of $b'$ immediately, using modulus dividing $(b')^2$. Apply the band upper and lower sieves at the remaining primes with level $X^{10^{-6}}$. For each index $d$ the lattice boundary error per residue square modulo $m=Q_j b'\operatorname{rad}(b')d$ is $O(\sqrt H/m+1)$. Even all $m^2$ classes and all indices give a power saving relative to $H/(b' L^C)$ for any fixed $C$, uniformly in the stated ranges. The band error is smaller than every power of $\zeta$. Summing with $\log p/L$ and restoring squarefreeness at negligible cost as above gives (3), since $2\sum_{p\in T,\ y<p\le X^a}\log p/(pL)=a-\zeta+o_X(1)$.

## Two large primes at once

We abbreviate errors in units $M_2$ by $o(1)$ in the same successive limits. By (1) twice and (2),
$$
 \sum_t W D_j D_k=(1+o(1))M_2.
$$
By (1) and (3), $\sum_t W E_j D_k=(a+o(1))M_2$ and likewise for the other site. For the intersection use
$$
 E_jE_k\ge B_j E_k+E_j B_k-B_jB_k .
$$
The second comparison of (1), applied to each term, and (2)–(3) give the lower bound $(2\beta a-\beta^2+o(1))M_2$ for the intersection. On squarefree rough parts the product $(D_j-E_j)(D_k-E_k)$ is nonnegative and supported on the desired event. Repeated large factors cost $o_\zeta(X/L)$ even with the bounded weights. The remaining lower bound in units $M_2$ is
$$
     1-2a+2\beta a-\beta^2+o(1)
       =(1-\beta)(1+\beta-2a)+o(1)=.000975+o(1).
$$
Bounded multiplicity at fixed $\zeta$ gives the result. ∎
