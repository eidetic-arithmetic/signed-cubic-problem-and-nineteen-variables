# A sufficient test on one neighbor at a time below the square root

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Split primes and two neighboring tails](Split-Prefix.tex#L445) · [Prime lists and the original two scores](prime-forecast.md) · [Rational checks](check_tail_marginals.py)

The strict lower bound follows from a lower estimate for the sum of two **single-site means** on a common sieve population of order $X/\log X$. There is no mixed pair of large primes in the test. All three sites are read through a fixed power strictly below the square root. In one version, cubic labels are needed only through $X^{.406}$. The key is to certify the sign of a remaining prime by the sign of a product of smaller primes, then bound the exceptional two-prime contributions on the actual integers.

## The three cutoffs

Take $X<t\le2X$, $t\equiv3\pmod{108}$, $n_i=(t-i)/(3-i)$ and $L=\log X$. Let $I,S,T$ denote the inert, totally split and transposition primes outside six of $\mathbb Q(\sqrt[3]2)$, and write $\mathcal P=I\cup S$. Thus $\chi=\chi_{-3}$ is positive on $\mathcal P$ and negative on $T$. All $n_i$ are coprime to six and of positive sign. Use $\rho$ for complete avoidance of $I$, $\rho_Y$ for avoidance through $Y$ and $C_X$ for the number of clean triples.

Choose one row of the following table, and put $Y=X^y$ and $P(n)=\prod_{p\le X^\beta}p^{v_p(n)}$. The two last columns give a lower bound on a one-integer reference mean and the allowed loss from that bound.

| Version | $y$ | $\beta$ | $w$ | Reference exceeds $r$ | Loss $d$ |
|---|---:|---:|---:|---:|---:|
| A | .406 | .4999 | .406 | .5009 | .0004 |
| B | .390 | .495 | .495 | .518 | .008 |
| C | .380 | .493 | .493 | .513 | .001 |

Use the population $\mathcal D$ defined by
$$
 \rho_Y(n_1)\rho_Y(n_2)=1,\qquad
 X^{1-2\beta}\le P(n_0)\le X^w,\qquad
 \rho(P(n_0))=1,\qquad \chi(P(n_0))=-1 .                            \tag{1}
$$
For A, put $\Psi(n)=1$ if no prime in $\mathcal P\cap(Y,X^\beta]$ divides $n$, and zero otherwise. For B and C, use $I$ in place of $\mathcal P$. Set
$$
             F(n)=\Psi(n)\left(\frac{1-\chi(P(n))}{2}
                              +(n/P(n))^{-24/L}\right),\qquad
             M_X=\frac1{2|\mathcal D|}
                      \sum_{t\in\mathcal D}(F(n_1)+F(n_2)).          \tag{2}
$$
Each score is a linear combination of three bounded multiplicative functions on integers prime to six, computable from the number and its prime powers through $X^\beta$. In A the only prime labels in $(Y,X^\beta]$ are residue classes modulo three. No primality, sign or splitting test on a larger factor enters (1) or (2).

**Theorem.** In every version $|\mathcal D|\asymp X/L$. Let $e$ equal $.0004,.0097,.0115$ in A, B, C respectively. Then
$$
                  C_X\ \ge\ (2M_X-1-2e-o(1))|\mathcal D| .         \tag{3}
$$
In the one-integer law at either neighbor, conditioned only on $\rho_Y(n_i)=1$, the limiting lower mean of $F(n_i)$ exceeds $r$. Thus the estimate
$$
                           \liminf_{X\to\infty} M_X\ge r-d             \tag{4}
$$
in **any one** of the three versions suffices for $C_X\gg X/L$, since $r-d>1/2+e$ in each. The theorem does not assume or prove independence of neighboring shifts.

## A certified prime at the first site

Put
$$
   V=\prod_{p\le X,\ p\in I}(1-1/p),\quad
   D_y=\prod_{p\le Y,\ p\in I}(1-2/(p-1)),\quad
   H=\frac{X}{108}\frac{e^{\gamma_{\rm E}/3}}{\Gamma(2/3)}V D_y
       \asymp X/L .
$$
The [clean one-site mean](../../Arithmetic-Records.tex#L649) before neighboring tests is asymptotic to $H/D_y$ in each normalized progression.

Write $n_0=ap$ with $a=P(n_0)$ under (1). Since $n_0\le2X/3$, the remaining factor is less than $X^{2\beta}$. It exceeds one and has no prime divisor through $X^\beta$, hence is prime. It must belong to $T$ by its sign. Conversely all representations $n_0=ap$ with $a$ clean in the indicated interval and $p\in T$ prime above $X^\beta$ give these conditions at site zero. They are unique since $a\le X^\beta$. In particular the whole first site is clean.

Use the [one-prime distribution estimate](Split-Prefix.tex#L216) and the [dimension $2/3$ sieve](Split-Prefix.tex#L256) on the other two sites. At level $X^{.4999}$ and cutoff $Y$ the lower and upper multipliers relative to $D_y$ can be taken to be $l,u$ below. The column $s$ is a lower bound for the initial mass relative to $H/D_y$.

| Version | $s$ | $l$ | $u$ | Mesh index |
|---|---:|---:|---:|---:|
| A | .49 | .006 | 1.7 | 1970 |
| B | .55 | .131 | 1.63 | 2050 |
| C | .54 | .203 | 1.6 | 2104 |

Indeed the mesh index is $\lfloor1600\cdot .4999/y\rfloor$. The [integer calculation](check_tail_marginals.py) uses the same six passes, upward error bounds and monotonicity as [the original enclosures](Split-Prefix.tex#L278). The strict margins allow the limiting sieve errors.

The exponents of $a,p$ are bounded away from zero by fixed constants. Split the variables into dyads and fixed unit classes, with the height imposed by a product interval. The cofactor weight is the indicator of the required clean interval. All marked integers are units at the inert sieve primes, so the two neighboring forbidden residues have combined density $2/(p'-1)$ at such a prime $p'$. This is the same local calculation when marking either neighbor below. The initial mass ratio tends to
$$
          \frac12\int_{1-w}^{2\beta}(1-v)^{-1/3}\frac{dv}{v}.
$$
Indeed the remaining clean cofactor at prime exponent $v$ contributes $(1-v)^{-1/3}$ by its fixed-class mean and the prime contributes $dv/(2v)$ by the prime theorem. Cutting the prime range a fixed arbitrarily small distance inside the endpoints avoids partial cofactor intervals, and the boundary strips cost that vanishing width by the same mean. This applies also when $1-w=\beta$. The lower bound $s$ follows on putting $x=1-v$ and using $1/(1-x)\ge1+x+x^2$. We obtain
$$
                      |\mathcal D|\ge(sl-o(1))H .                    \tag{5}
$$
The matching order upper bound follows from the upper multiplier, or the elementary three-root sieve.

## The cost of an incorrect sign prediction

For $i=1,2$, restrict first to $t\in\mathcal D$ with $\Psi(n_i)=1$, so $P(n_i)$ is clean. Write $n_i=P(n_i)z$. If $z=1$ the score is exactly one. If $z>1$, the power term is at most $e^{-24\beta}$. When the sign term is one and $z$ is prime, it belongs to $T$. Since $3\beta>1$, the only remaining possibility with the sign term one is a product of two primes above $X^\beta$, one in $T$ and one in $\mathcal P$. Denote this event together with $\Psi(n_i)=1$ by $E_i$. Thus
$$
                 F(n_i)\le \rho(n_i)+e^{-24\beta}+\mathbf1_{E_i}.
$$

For exponent thresholds define
$$
 J_v=\int_v^1(1-x)^{-1/3}\frac{dx}{x},\qquad
 J_{vv}=\int_{x,x'>v,\ x+x'<1}
               (1-x-x')^{-1/3}\frac{dx\,dx'}{xx'} .
$$
We have the following upper estimate on the **shifted integers**:
$$
                \#E_i\le \left(\frac{u}{4}J_{\beta\beta}+o(1)\right)H. \tag{6}
$$
Enlarge to all $n_i=a q p$ with $a$ clean, $q\in T$, $p\in\mathcal P$, both primes above $X^\beta$, and keep only the two neighboring inert sieves through $Y$. Here $a\le2X^{1-2\beta}$ so the cofactor $a q$ has a unique such $q$. Mark $p$, using coefficients in $\{0,1\}$ on $a q$. Both variables have power length, the moduli are coprime to the marked integer, and the upper multiplier in the table applies. The unrestricted one-site mass divided by $H/D_y$ tends to $J_{\beta\beta}/4$ by the [one-site calculation](Split-Prefix.tex#L109) with the two prime densities $1/2,1/2$ and no factorial since they have different types. In detail one first restricts to $1-x-x'>\eta$ for the uniform clean mean. At the omitted boundary, fix $a\ll X^\eta$ and $q$ and use the prime bound $O(X/(aqL))$ for $p$, as $p>X^\beta$. Sum over $q$ by Mertens above $X^\beta$ and use $\sum_{a\le 2X^\eta}\rho(a)/a\ll(1+\eta L)^{2/3}$. This costs $O(\eta^{2/3})$ in the normalized upper limit. This proves (6).

The triangular integral has the bound
$$
                    J_{\beta\beta}\le\frac{9}{10\beta^2}
                                         (1-2\beta)^{5/3},           \tag{7}
$$
by bounding both denominators below and integrating the remaining power. The [rational check](check_tail_marginals.py) gives $e^{-24\beta}+uJ_{\beta\beta}/(4sl)<e$ with the stated constants. By (5) and (6), the mean cost of the two error terms is therefore at most $e+o(1)$ for each neighbor. On $\mathcal D$, the clean triple indicator is at least $\rho(n_1)+\rho(n_2)-1$, proving (3). ∎

## Calibration using a single integer

Use the original interval and progression at either normalized site, without the other two restrictions. In units of the clean mass $H/D_y$, the mass with $\rho_Y=1$ tends to
$$
                           1+J_y/3+J_{yy}/18 .
$$
Indeed there are at most two inert factors above $Y$. Remove them and use the same calculation as for (6), now with an unordered pair. Prime squares above $Y$ cost $o(H)$ on the original integers.

In A start with clean integers and exclude every split prime above $Y$. In B and C exclude every split prime above $X^\beta$. Write $v=y$ for A and $v=\beta$ otherwise. The resulting mass tends in the same units to
$$
                        1-J_v/6+J_{vv}/72
$$
by inclusion-exclusion, since the split prime density is $1/6$. Each such integer gives $F\ge1$ unless there are two transposition primes above $X^\beta$. That exception costs at most $J_{\beta\beta}/8$ in these units, by removing the unordered transposition pair from a clean integer. Consequently the lower reference mean is at least
$$
          \frac{1-J_v/6+J_{vv}/72-J_{\beta\beta}/8}
               {1+J_y/3+J_{yy}/18} .
$$
Use the [outward convolution bounds](Split-Prefix.tex#L567) at $y,v$ and (7) for the negative two-prime cost, combining the two last numerator terms first when $v=\beta$. The [finite check](check_tail_marginals.py) gives the three strict bounds $r$.

The remaining inequality (4) concerns the actual sieve population (1). Only an average of two marginal scores is needed, and the permitted loss is largest in B. In particular failure would force a deficit exceeding $.008$ against the one-site lower reference there, even though the first site is certified using only its part through $X^{.495}$. This result targets the strict clean triples directly. It does not require the first two positive-sign primes in the earlier list to be the only two.
