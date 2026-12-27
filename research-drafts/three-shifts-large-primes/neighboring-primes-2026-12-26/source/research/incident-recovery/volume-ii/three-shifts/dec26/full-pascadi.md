# Two clean sites with a transposition above the square root and a split cofactor

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Prime of unspecified allowed class](giant.md) · [Transposition with unrestricted positive-sign cofactor](full-transposition.md) · [Pascadi, Corollary 4.10](https://arxiv.org/pdf/2611.34917#page=45)

Use $X<t\le2X$, $t\equiv3\pmod{108}$, $g_l=3-l$, $n_l=(t-l)/g_l$, $Q_l=108/g_l$, and permute $i,j,k$ arbitrarily. Use $I,S,T$ for inert, split and transposition primes above three in $\mathbb Q(\sqrt[3]2)$. Write $G=S\cup T$, $\chi$ for the quadratic character modulo three, $\rho$ for complete avoidance of $I$ and $L=\log X$.

**Theorem.** Fix $\eta>0$ sufficiently small and then $\zeta>0$ sufficiently small. Put $y=X^\zeta$. There are $\gg_{\eta,\zeta}X/L$ distinct parameters such that

* $n_i,n_j$ are completely clean and $n_k$ avoids $I$ through $y$.
* At $j$, write $n_j=bph$ with $b$ the entire part through $y$. Then $b\le y^{1/8}$, $\chi(b)=-1$, $p\in T$ and $X^{.51}<p\le X^{1-\eta}$.
* Every prime of $h$ belongs to $S$. In particular $p$ is the only transposition above $y$ at $j$ and $h\gg X^{\eta-\zeta/8}$.

The new estimate distributes a complete test on one site against arbitrary products of large primes of another up to level $X^{.53}$, with both small sieves still present. This allows an asymmetric sieve. Charge failures at $i$ against a sieve of dimension $5/6$ on $j$. The negative residual sign supplies a factor two in the desired prime mass there.

## A trilinear comparison

Use the band $\mathcal B$ of [subpower transpositions](multiplicative.md#reading-all-but-one-prime-and-choosing-the-table-at-the-erased-prime), and set $\kappa=10^{-6}$. In this section let $l,m,r$ be distinct sites. Put $b_s$ equal to the full part of $n_s$ through $y$ and put
$$
 W=\rho(b_i)\rho(b_j)\rho(b_k)
      \mathbf1_{\chi(b_j)=-1} f(\log b_j/\log y),
$$
where $f$ is Lipschitz with values in $[0,1]$, equal to one through $1/16$ and zero from $1/8$ onward. Allow either $(l,m)=(j,i)$ or $(i,j)$. Let $F(n_l)$ be any function of modulus at most one of $n_l/b_l$ alone. For coefficients $|w_q|\le\tau(q)^C$ supported on $1<q\le X^{.53}$ with least prime above $y$, one has, for each fixed $C,A$,
$$
 \limsup_{X\to\infty}\frac L X
 \left|\sum_t W F(n_l)
       \sum_q w_q(\mathbf1_{q\mid n_m}-1/q)\right|
                       \ll_{A,C}\zeta^A .                            \tag{1}
$$

Here are the details, including the exponent needed from the trilinear estimate. The number of prime factors of each $q$, with multiplicity, is at most $1/\zeta$. Thus the inner sum is bounded by $\exp(O_C(1/\zeta))$, by the divisor bound on rough parts and Mertens. Delete one $a\in\mathcal B$ at $l$, writing $n_l=a u$, with reciprocal multiplicity as in [the deletion proof](multiplicative.md#reading-all-but-one-prime-and-choosing-the-table-at-the-erased-prime). The missing or repeated deletions are negligible at fixed $\zeta$. The factors $F(n_l),\rho(b_l)$ are unchanged by deletion. If $l=j$, the sign test on $b_j$ becomes a positive sign test on $b_j/a$ and replacing the continuous cutoff's argument by $\log(b_j/a)/\log y$ costs $o_X(1)$ uniformly. Thus the $l$ weights are bounded cofactor functions.

If $m=j$, first prescribe $b_j=b$ and impose $b\mid n_j$. Replace the remaining tests at $m,r$ by the fundamental-lemma polynomials at level $X^\kappa$. For $m=j$ these are roughness of $n_j/b$ and inert avoidance through $y$ at $r$. For $m=i$ they are the two small inert tests. The absolute cost of using the upper polynomial is smaller than every fixed power of $\zeta$ times $X/L$ in the upper limit. Indeed bound the centered expression absolutely as above, retain only $\rho(b_l)$ on the deleted side and multiply the nonnegative gap by a band upper polynomial for that test. The [band calculation with disjoint roots](full-two-transpositions.md#replacing-one-differentiated-weight) applies directly when $m=j$. For $m=i$ there is no $b$ and the same proof has just three inert exclusions. In both cases the unsigned gap before the exponential loss is $O(\exp(-c\zeta^{-1}\log(1/\zeta))X/(\zeta L))+o_\zeta(X/L)$. This saving absorbs the cost of the absolute bounds for sufficiently small $\zeta$.

One may use a fixed smooth height weight supported inside $(1,2)$ for $t/X$ and pass to the sharp interval at the end. At fixed $\zeta$ the omitted boundary mass on the exact tests is bounded by a constant times the relative width times $X/L$ plus $o_\zeta(X/L)$ by the upper sieve. The unsigned gap estimate is independent of the smooth weight for weights in $[0,1]$.

### The square and Poisson summation

Keep the sieve inside Cauchy on dyads $a\sim N_0$, $u\sim P$, $q\sim Q$, with $N_0P\asymp X$ and $N_0=X^{o(1)}$. A smooth partition can be used in $u$. Split $a$ into fixed classes modulo $Q_l$ and keep the progression on $u$ in the removed cofactor weight. The diagonal costs $O_\zeta(XL^{O(1)})$ inside the second moment by [the affine divisor estimate](multiplicative.md#keeping-the-sieve-inside-the-square), since the sum over prescribed $b$ and sieve indices is bounded by divisor powers even before imposing exactness. After multiplying by $O(P)$ and taking square roots this saves arbitrary logarithmic powers.

For $a\ne a'$ expand both sieve polynomials and both prescriptions. Write $D_0$ for the lcm of their moduli, at most $X^{4\kappa}$ for small $\zeta$. They impose at most one class $u\equiv u_*\pmod{D_0}$, with total coefficient and assignment cost $X^{4\kappa+o(1)}$. Grouped by $D_0$ the cost is bounded by fixed divisor powers. Each $q$ is coprime to both small moduli and both deleted primes. If $(q,q')>1$ the joint congruence is impossible since a common prime would divide $a-a'$. As in [the rough divisor comparison](cubic-trace.md#rough-complementary-divisors) the other terms cost $O((P/D_0)X^{-\zeta+o(1)}+QX^{o(1)})$, enough because the reciprocal $1/D_0$ sums at subpower cost. For coprime pairs $Q\le X^{.4999}$, the CRT main terms cancel and the $O(1)$ rounding errors per pair give a power saving.

For $Q>X^{.4999}$, write $A=g_l a$, $A'=g_l a'$, $c=m-l$, $D=D_0AA'\le X^{5\kappa}$. The joint test on $u$ gives one class $u_0$ modulo $D_0qq'$. By [the inverse-phase identity (5)](beyond-half.md#the-inverse-phase),
$$
 \frac{u_0}{D_0qq'}\equiv
 \frac{cA'}{Dqq'}+
 c(A-A')\frac{\bar q}{Dq'}+
 (AA'u_*-cA)\frac{\overline{qq'}}D\pmod1.                            \tag{2}
$$
The smooth weight on $u$ is $G(u/P)$, supported on a fixed compact interval with uniformly bounded derivatives of each order. Apply Poisson to this class. The zero frequency cancels with the main terms of the other three centered terms, whose rounding errors cost $O(QX^{o(1)})$. The remaining expression is
$$
 \sum_{(q,q')=1}w_q\overline{w_{q'}}\frac P{D_0qq'}
 \sum_{s\ne0}\widehat G\left(\frac{sP}{D_0qq'}\right)
                      e\left(\frac{s u_0}{D_0qq'}\right).
$$
Here $e(x)=\exp(2\pi i x)$. Put $H=D_0Q^2/P$. Truncate at $|s|\le R=X^{.0001}H$, with negligible error by Fourier decay. If $R<1$ there is nothing to estimate. Split $q,q'$ separately into classes modulo $D$, so the last phase in (2) goes into the $s$ coefficient. The smooth dependence on $q/Q,q'/Q,s/R$ can be separated at bounded cost in the first two variables. Indeed after taking out $1/H$, all derivatives of fixed order in the first two variables are uniformly bounded by rapid decay of $\widehat G$ and $|s| |A'|/(DQ^2)\ll X^{-.9}$. Smooth cutoffs and Fourier expansion in those variables give summable bounds uniform in $s$, which remains in the third sequence.

### Saving from the sum of frequencies

Use [Pascadi, *Sums of Kloosterman fractions and applications*, Corollary 4.10](https://arxiv.org/pdf/2611.34917#page=45) with $\theta=7/64$. For sequence lengths $N,N,B$ the trilinear bound is the product of the three $\ell^2$ norms times
$$
  N^{1+o(1)}\sqrt B\sum_{(u,v)\in\mathcal A} N^{-u} B^{-v},
  \qquad
  \mathcal A=\{(1/12,1/3),(25/286,79/286),(3/28,79/700),(1,-1/2)\}.
$$
Use lengths $N=\lceil 2DQ\rceil$, $B=\lceil|c(A-A')|R\rceil$. The variables are $q,Dq'$ and $|c(A-A')s|$ with zero extension off their supports. The multiplier is nonzero and subpower. Separate the two signs of the numerator by conjugation. The coprimality in the theorem is exactly the required one since $(q,D)=1$. The norm product costs $O(Q\sqrt R X^{o(1)})$ at fixed $\zeta$.

Including $1/H$ and at most $D^2$ pairs of residue classes, the contribution of each $(u,v)$ is bounded by
$$
 X^{.0001+o(1)} D^3 Q^{2-u} B^{-v}.
$$
Here $B\ge Q^2/X$ eventually and $B\le X^{.0602}$. The first three exponents, before $.0001+15\kappa+o(1)$, are at most $.53(2-u)-.06v<.998$ since $2-u-2v>0$. The fourth is at most $.53+.0602/2$. All are below $.999$ after the losses for large $X$. The remaining $X^{4\kappa+o(1)}$ assignments and subpower prime choices still leave a power saving. This proves (1).

## Two different sieves

Write $w=.47$, $d=.53$ and $V_A(u)=\prod_{3<q\le u,\ q\in A}(1-1/q)$ with $*$ for all primes. Define
$$
 P_i=\mathbf1_{n_i\text{ avoids }I\text{ through }X^w},
 \qquad
 C_j=\mathbf1_{n_j/b_j=p h,\ X^{.51}<p\le X^{1-\eta},\ p\in T,
                        \ h\text{ supported on }S}.
$$
Let $U_j$ be the Selberg upper square at level $X^d$ for avoiding every prime of $T\cup I$ above $y$ on $n_j$, with divisor support through $X^{d/2}$. For $C_j=1$ the only possible forbidden prime is $p>X^{.51}>X^{d/2}$, so $U_j=1$ there. No weight in the square involves $p$ as an individual divisor of its support. Elsewhere $U_j\ge0$. Pointwise,
$$
       W\rho(n_i) C_j \ge W C_j P_i-W(P_i-\rho(n_i))U_j.           \tag{3}
$$

Use successive limits $X\to\infty$, $\zeta\downarrow0$, $\eta\downarrow0$. Set
$$
 \begin{split}
 J&=\prod_{q\in I,\ q\le y}(1-3/q)(1-1/q)^{-3},\qquad
 B_0=\sum_{b}\frac{f(\log b/\log y)}{b},\\
 M&=\frac X{108}B_0 V_*(y)V_I(y)^2 J\asymp\frac X{\zeta L},
 \end{split}
$$
where $b$ ranges over $G$-supported $y$-smooth integers of negative sign. The harmonic estimate follows as in [the two-part count](full-two-transpositions.md#the-reference-count-and-the-short-prime). Write $C(u)=e^{-\gamma u}/\Gamma(1+u)$. We use the two masses
$$
 \begin{aligned}
 \sum_t W C_j &=(c_G+o(1))\zeta^{5/6}M,
 & c_G&= C(-5/6)\int_{.51}^1 (1-v)^{-5/6}\frac{dv}v,\\
 \sum_t W(P_i-\rho(n_i)) &=(B_f+o(1))(\zeta/w)^{1/3} M,
 & B_f&=C(-1/3)w^{1/3}
 \sum_{s=1}^2\frac1{3^s s!}
 \int_{u_r>w,\ \sum u_r<1}
 (1-\textstyle\sum u_r)^{-1/3}\prod_r\frac{du_r}{u_r}.             \tag{4}
 \end{aligned}
$$

### Verification of the two masses

For the first line fix $b=b_j$ and remove the large prime first. Its presence is unique. The complementary $h$ has height comparable to $X/(bp)$ of exponent $r=1-\log(bp)/L\ge\eta/2$ eventually in the successive limits. It is rough through $y$, supported on split primes and in one fixed positive-sign class modulo $Q_j$. The [rough cofactor calculation (4)–(5)](../sign-profile.md#one-site-masses-after-removing-the-small-primes) applies with the prime set $S$. The two characters with nonzero prime mean are the principal and $\chi$, each of mean $1/6$. Indeed the abelian subextension of the fixed splitting field is quadratic. The two terms add in every positive-sign class. Thus on an interval of length $H$ here the count is
$$
       (2+o(1))\frac H{Q_j} V_*(y) C(-5/6)(\zeta/r)^{5/6}.
$$
In detail the rough convolution sum is $2H\omega_{1/6}(r/\zeta)/(\varphi(Q_j)\zeta L)$ to leading order, $Q_j/\varphi(Q_j)=3$ and $V_*(y)\sim 3e^{-\gamma}/(\zeta L)$. The congruence on $h$ is of positive sign because $b,p$ are both of negative sign. Sum over $p\in T$ with reciprocal density $dv/(2v)$, which cancels the factor two. The truncated integral converges at one. For the two other small sieves use the [marked estimate](../sign-transfer.md#transfer-for-a-bilinear-mark) on $ph$, with $b$ fixed. Both factors are at least a fixed power of $X$ at fixed $\eta$, and units at the inert modulus primes. The small conductor saving is on $p$ with fixed class and interval. The distribution errors through level $X^\kappa$ save arbitrary logarithmic powers relative to $X/b$ and sum at harmonic cost. The density at each small inert prime is $2/(q-1)$ so survival is $V_I(y)^2J$. This proves the first line.

For the second line, the one-site mass at $i$ before neighboring tests is $(B_f+o(1))(X/108)V_I(X^w)$ by [the fixed-spacing calculation (2)](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L94). The source states (2) at integer spacing. Its proof applies here at $s=1/w$ since $2w<1<3w$ gives at most two remaining inert factors and the same last-prime boundary estimate applies for each fixed positive $w$. The [principal product for the other two tests](full-transposition.md#normalizing-the-constant-term) applies verbatim with this one-site indicator. To specify the needed properties, its support avoids all inert primes through $y$, and the erased prime argument uses only its invariance under deletion of a subpower transposition. The count on multiples of any fixed product of $G$ primes is asymptotically the one-site mass divided by that product, again by (2) with the induced interval and unit class. The moment and tail bounds used there also hold. For a $G$ divisor $e\le\sqrt X$, sieve the cofactor through $X^{.01}$ at level $X^{.1}$ to get $O(X/(eL^{1/3}))$. For larger $e$ use the trivial bound. The factor from the other tests is therefore $(1+o(1))B_0V_*(y)V_I(y)J$. Mertens gives the second line.

## The positive difference

In the first term of (3) use the lower sieve at level $X^d$ on inert primes in $(y,X^w]$. Apply (1) with $l=j$, $m=i$, and $F=C_j$. In the second term retain the upper square and apply (1) with $l=i$, $m=j$ and the failure test on the rough part, which equals $P_i-\rho(n_i)$ on the support of $W$. The coefficients are bounded by fixed divisor powers and all nontrivial indices are rough through $y$. Thus the two scalar sieve multipliers are calculated with density $1/q$ and the errors are negligible compared with the powers in (4).

For the first multiplier the [six-pass alternating lower sieve](giant.md#verifying-the-sieve-constants) gives at least
$$
         (L_{1/3}(53/47)-o(1))(\zeta/w)^{1/3}.
$$
For the second the [Selberg denominator](../../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L72) gives
$$
          (1+o(1))\frac{\zeta^{5/6}}{C(5/6)(d/2)^{5/6}}.
$$
Indeed the independent log sizes for $I\cup T$ above $y$ have limiting intensity $(5/6)du/u$ through one as $\zeta$ decreases. The distribution function at $d/2<1$ is $C(5/6)(d/2)^{5/6}$. The denominator can include all these primes to $X$ since the square itself only uses primes up to $X^{d/2}$.

Divide the summed lower bound (3) by
$M(\zeta/w)^{1/3}\zeta^{5/6}/(C(5/6)(d/2)^{5/6})$.
The [outward bounds](full-check-pascadi.py) give
$$
 \begin{aligned}
 L_{1/3}(53/47)&>.833,\qquad B_f<.305,\\
 c_G C(5/6)(d/2)^{5/6}
   &=\frac3{5\pi}(.265)^{5/6}
          \int_{.51}^1(1-v)^{-5/6}\frac{dv}v>.369 .
 \end{aligned}
$$
The identity uses the gamma reflection formula. The limiting difference exceeds $.833\cdot .369-.305>.0023$. This proves the theorem, since the left weight is at most one. ∎

For the check of $B_f$ the second integral including $1/18$ is bounded by $(1-2w)^{5/3}/(20w^2)$ by replacing the two prime denominators by $w$. The first integral uses the geometric series after $v\mapsto1-v$. The script also checks the exponents in (1). The unsieved large primes of $n_k$ remain unrestricted.
