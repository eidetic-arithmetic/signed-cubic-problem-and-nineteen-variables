# A signed comparison across the square root with the third shift retained

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The fixed-spacing signed comparison](../../Arithmetic-Records.tex#L1930) · [Bettin–Chandee and the three-residue calculation](../../Simultaneous-Cubic-Fibres/sd/signed-dispersion.tex#L240) · [Prime replacement](refresh.md)

Write $L=\log X$. As usual take $X<t\le2X$, $t\equiv3\pmod{108}$ and $n_i=(t-i)/g_i$, $g_i=3-i$. Permute $i,j,k$ arbitrarily. We compare a split and an inert prime at $i$ **after naming a prime larger than the square root at $j$**, with inert avoidance to a fixed power at both $j,k$. The prime at $j$ can have any Frobenius type, or be selected using the data. Its range extends to $X^{.503}$.

Take
$$
 \mathcal A=\{X^{.001}<a\le X^{.002}:a\equiv1\pmod{Q_i},\ a\text{ has no inert prime factor}\},\qquad Q_i=108/g_i,
$$
and let $\mathcal Q$ be the primes $\sqrt{2X}<q\le X^{.503}$. Write $N_\tau(a,q;y)$ for the number of these $t$ with

* $n_i=a p$, $p$ prime of type $\tau=S$ (completely split) or $I$ (inert) in $\mathbb Q(\sqrt[3]2)$,
* $q\mid n_j$,
* neither $n_j$ nor $n_k$ divisible by an inert prime through $y$.

**Theorem.** For every sufficiently small fixed $\zeta>0$, put $y=X^\zeta$. For either type one has
$$
              \sum_{a\in\mathcal A,\ q\in\mathcal Q} N_\tau(a,q;y)
                  \asymp \zeta^{-2/3}\frac X L.                       \tag{1}
$$
The constants can be taken independent of $\zeta$. There is no multiplicity in either count. Moreover for each $A>0$,
$$
 \limsup_{X\to\infty}\frac L X
 \sup_{|w(a,q)|\le1}
 \left|\sum_{a\in\mathcal A,\ q\in\mathcal Q}
   w(a,q)(2N_S(a,q;y)-N_I(a,q;y))\right|
                  \ll_A \zeta^A.                                      \tag{2}
$$
For example take **all inert** $q$ in this range. The same order of magnitude in (1) holds on that subset. The supremum in (2) is the sum of absolute differences over **all pairs** $(a,q)$. One can choose a separate table of the second prime at every entire cofactor. Thus as $\zeta$ decreases after the upper limit in $X$, one can pair all but a vanishing fraction of the inert marks with split marks at the *same* cofactor and the *same* giant prime on the other site, using each split mark at most twice. If $q$ is inert this pairing keeps an obstruction. If it is split or a transposition it keeps an allowed giant. In either case $p$ changes by a multiple of $q$.

Here $p$ has size close to $X$, leaving a short cofactor of positive logarithmic width. The test at the second site has crossed the half level even before sieving either neighbor. The argument first proves a power-saving comparison for **arbitrary** coefficients on the long variable in place of the prime mark.

## A dispersion estimate for the large modulus

Let $a\sim N$, $m\sim P$, $q\sim Q$ denote dyadic ranges (subintervals are permitted), with
$$
 X^{.001}/2\le N\le 4X^{.002},\qquad NP\asymp X,\qquad
 \sqrt X/2\le Q\le X^{.503}.
$$
Take $q$ prime, $d\le X^{.0001}$, a unit $b\bmod d$, and a fixed nonzero integer $c$ with $|c|\le2$. For each $a$ take an arbitrary interval $J_a\subset [P,2P]$. For coefficients bounded in modulus by one,
$$
 \left|\sum_{a,m,q}\alpha_m w(a,q)
 \mathbf1_{m\in J_a}\mathbf1_{a m\equiv b\ (d)}
       (\mathbf1_{a m\equiv c\ (q)}-1/q)\right|
               \ll X^{1-.0004}.                                      \tag{3}
$$
There is no prime or roughness restriction on $m$. The fixed factor $g_i$ in applications will be absorbed into $a$. All bounds are uniform in the coefficients, intervals and residue.

### Removing the long variable

Cauchy in $m$ bounds the square by $O(P)$ times the expanded second moment of the remaining sum. For $a=a'$ this second moment is $\ll NP X^{o(1)}$, because for each $a,m$ the integer $am-c$ has boundedly many such prime divisors and $\sum_{q\sim Q}1/q\ll1$. This bound includes all $q,q'$ on that diagonal.

Fix $a\ne a'$. The common $d$ test gives zero unless $a,a'$ are units congruent modulo $d$, in which case it specifies one class $m\equiv b_0\pmod d$. Use the interval $J=J_a\cap J_{a'}$. For $q=q'$ both $q$ tests cannot hold since $q>|a-a'|$ and $c$ is a unit. After expanding the subtractions this part is $\ll P/Q+1$ per $a,a'$. For $q\ne q'$ the joint test is a single CRT class $m_0$ modulo $dqq'$. The two mixed and one constant terms subtract $|J|/(dqq')$ up to $O(1/q+1/q')$ per pair, with $|J|$ denoting real length. The total rounding cost is $O(Q)$ per $a,a'$.

It therefore suffices to bound the following weighted discrepancy by $O(X^{.997})$ for fixed $a\ne a'$:
$$
 \sum_{q\ne q'}w(a,q)\overline{w(a',q')}
   \left(\#\{m\in J:m\equiv m_0\pmod{dqq'}\}
                         -\frac{|J|}{dqq'}\right).                    \tag{4}
$$
The table is arbitrary because for fixed $a,a'$ the weights in (4) separate in $q,q'$. One can move integer endpoints to the nearest half-integers to specify the interval convention, changing the main term by $O(1)$ after summation.

### The inverse phase

Put $D=d a a'$. The number $U=a a'm_0$ has residues $c a'$ modulo $q$, $c a$ modulo $q'$ and $a a'b_0$ modulo $D$. The last assertion is valid even when $a$ and $a'$ share prime factors. By multiplying out at the three pairwise coprime moduli,
$$
 \frac{m_0}{dqq'}\equiv
 \frac{c a'}{Dqq'}+
 c(a-a')\frac{\bar q}{Dq'}+
 (a a'b_0-ca)\frac{\overline{q q'}}D \pmod1.                          \tag{5}
$$
The bars denote inverses in the displayed denominator. In particular the second term has **nonzero numerator** for the entire remaining sum.

Use Vaaler's sawtooth approximation of degree $H_0=\lfloor X^{.0105}\rfloor$ on the two endpoint floor functions in (4). As in the [three-residue estimate](../../Simultaneous-Cubic-Fibres/sd/signed-dispersion.tex#L252), bound its pointwise error by the nonnegative trigonometric majorant, summing this majorant against $|w(a,q)||w(a',q')|$. The constant term costs $O(Q^2/H_0)$. The nonzero modes $1\le |l|\le H_0$ have coefficients $O(1/|l|+1/H_0)$.

At a mode $l$, first omit the smooth factor $e(l(xaa'-c a')/(Dqq'))$ for an endpoint $x$ of $J$, where $e(t)=\exp(2\pi i t)$. Split $q$ into classes modulo $D$. The last phase of (5) then depends only on $q'$. Apply [Bettin–Chandee, Theorem 1](https://arxiv.org/abs/1502.00769), singleton numerator with nonzero parameter $\pm l c(a-a')$, to $q,Dq'$ with the second sequence supported on multiples of $D$. Its coprimality requirement enforces $q\ne q'$. The parameter is $O(H_0N)$, so the factor involving its ratio to the product of the two lengths is bounded. Summing the norm products over the classes by Cauchy costs at most $O(Q\sqrt D)$. Thus the mode costs at most
$$
 X^{o(1)}Q\sqrt D\left((DQ^2)^{7/20}(DQ)^{1/4}
                           +(DQ^2)^{3/8}(DQ)^{1/8}\right)
       =X^{o(1)}\left(Q^{1.95}D^{1.1}+Q^{1.875}D\right).             \tag{6}
$$
The omitted factor is a smooth function of $\log(qq'/Q^2)$ on a fixed compact interval. Insert a smooth cutoff equal to one there. Its Fourier transform has $L^1$ norm $\ll 1+|l|P/(dQ^2)$ by Cauchy–Schwarz with weight $(1+t^2)^{-1}$ and Plancherel with one derivative. Fourier inversion therefore restores the factor with loss $O(1+H_0)$, since the twists separate.

We have $D\le X^{.0042}$ for large $X$. The exponents in (6) after the loss are at most
$$
 1.95(.503)+1.1(.0042)+.0105=.99597,\qquad
 1.875(.503)+.0042+.0105<.958 .
$$
Also $Q^2/H_0\ll X^{.9955}$. Summing the mode coefficients now gives (4). The second moment after Cauchy is
$$
                 \ll NP X^{o(1)}+N^2 X^{.997}.
$$
Since $P\gg X^{.998}$ this proves (3). ∎

## Returning to the signed prime

Put $a'=g_i a$ in the application of (3), using the letter $a'$ only here for the scaled integer. The $q$ test has right side $j-i$. At a squarefree product $d\le X^{.0001}$ of inert sieve primes, an assignment of one of the two neighbors to each prime prescribes a unit residue $b\bmod d$ on $g_i a p$. The height restriction is an interval $J_{g_i a}$. The restriction to $3\bmod108$ is exactly $p\equiv1\pmod{Q_i}$ by the choice of $a$.

For every fixed $A_1$ and sieve coefficients of absolute value at most $\tau(d)^{A_1}$ we may replace the $q$ test by $1/q$ in the total weighted sum with error $O(X^{1-.0002})$. Indeed apply (3) to each assigned residue and each dyadic block and sum the $X^{.0001+o(1)}$ costs. In (3) the table on the scaled cofactor $g_i a$ has value $w(a,q)$ and is zero off that support. This works for either prime type separately or their signed difference.

After this replacement take $\beta_a=\sum_{q\in\mathcal Q}w(a,q)/q$, which is uniformly bounded. The remaining comparison on $d$ is
$$
 \sum_{a\in\mathcal A}\beta_a
 \sum_{\substack{p\in J_{g_i a},\ p\equiv1\ (Q_i)\\ p\text{ of type }\tau}}
   \mathbf1_{g_i a p\equiv b\ (d)}
   =\frac{1}{\varphi(d)}\sum_{a\in\mathcal A}\beta_a P_\tau(a)
     + E_{d,b,\tau},
$$
where $P_\tau(a)$ is the prime count without the $d$ test. For every fixed $A_1,A_2$,
$$
       \sum_d\tau(d)^{A_1}\max_b |E_{d,b,\tau}|\ll X L^{-A_2}.       \tag{7}
$$
This is the [bilinear marked estimate](../sign-transfer.md#transfer-for-a-bilinear-mark). Both variables exceed fixed powers and all are units at the modulus primes. The unrestricted cofactor weights are bounded and common to all $d$. The fixed prime interval endpoints depending on $a$ come just from the product interval, separated by Perron in that estimate. By the [fixed-field prime theorem](../../Arithmetic-Records.tex#L623), uniformly in the stated $a$,
$$
        P_I(a)=2P_S(a)+O_{A_2}(X/(a L^{A_2})),\qquad
        P_S(a)\asymp X/(aL).
$$
Indeed the fixed class is positive modulo three and the cyclotomic intersection is quadratic. Hence the principal terms cancel to arbitrary logarithmic accuracy after taking $2S-I$.

## Keeping both small-prime tests

Use upper and lower fundamental-lemma sieve weights at level $X^{.0001}$ for the two forbidden unit classes at each inert prime through $y$. The local density is $2/(l-1)$, and the product
$$
                   V(y)=\prod_{l\in I,\ l\le y}(1-2/(l-1))
                            \asymp (\zeta L)^{-2/3}.
$$
After (3) and (7), each sieve sum with unit weights has main term
$$
            (1+O_C(\zeta^C)) V(y)
              \sum_{a\in\mathcal A}P_\tau(a)
              \sum_{q\in\mathcal Q}\frac1q                          \tag{8}
$$
and error $O_{A_2}(XL^{-A_2})$ for arbitrary fixed $C,A_2$ when $\zeta$ is sufficiently small. The local dimension is bounded and the sieve parameter is $.0001/\zeta$. The last reciprocal sum tends to $\log(.503/.5)>0$, multiplied by $1/3$ if only inert primes are kept. The [clean mean in the fixed progression](../../Arithmetic-Records.tex#L652) and partial summation give $\sum_{a\in\mathcal A}1/a\asymp L^{2/3}$. This proves (1). Both large primes are unique at their respective sites.

In fact for each type separately,
$$
 \limsup_{X\to\infty}\frac L X
   \sum_{a,q}\left|N_\tau(a,q;y)-V(y)P_\tau(a)/q\right|
                    \ll_A\zeta^A.                                    \tag{9}
$$
To see this, insert any fixed table $|w(a,q)|\le1$ in the upper sieve polynomial. Its sum, by (3) and (7), is the main sieve factor $(1+O_C(\zeta^C)) V(y)$ times $\sum_{a,q}w(a,q)P_\tau(a)/q$, up to arbitrary logarithmic savings. The absolute error in returning to the exact tests is bounded by the **unsigned** upper minus lower sieve sums with unit weights. By (8) this costs $O_C(\zeta^{C-2/3}X/L)+o(X/L)$. Take $C>A+1$ and select the signs of the differences to get (9). The fixed-class comparison of the prime counts then gives (2). ∎

[Exact checks](check_beyond.py) cover the inverse phase and the exponent margins. They do not test the analytic estimates.

The remaining issue is the long cofactor at the named prime $q$. The third site and this cofactor can both contain inert factors above $X^\zeta$. A weight reading that cofactor would depend on the long variable inside the Cauchy square in (3), where only the interval and the two residue tests have been retained. In particular (2) does not settle the unrestricted triple count.
