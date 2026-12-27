# Two simultaneous prime divisors beyond the half level

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December · [One large neighboring prime](beyond-half.md) · [Periodic shifts in the three-modulus problem](../../Simultaneous-Cubic-Fibres/balanced/balanced-ranges.tex#L87)

Let $X<t\le2X$, $t\equiv3\pmod{108}$, $n_i=(t-i)/g_i$ with $g_i=3-i$, and permute $i,j,k$. Use $I,S,T$ for the inert, split and transposition classes in $\mathbb Q(\sqrt[3]2)$. Call a positive integer clean if it has no inert prime factor. Put $L=\log X$.

Fix **any** $0<v<1/4$ and put
$$
 u=1/2-v,\qquad b=\min(v,u-v)/1000,\qquad Q_i=108/g_i .
$$
Take the three sets
$$
\begin{aligned}
 \mathcal A&=\{X^b<a\le X^{2b}:a\equiv1\pmod{Q_i},\ a\text{ clean}\},\\
 \mathcal Q&=\{X^u<q\le X^{u+b}:q\text{ prime}\},\\
 \mathcal R&=\{X^v<r\le X^{v+b}:r\text{ prime}\}.
\end{aligned}
$$
In particular $qr>\sqrt X$. The exponents of the two primes can be arbitrarily close to $1/4$ on opposite sides. A single congruence with fixed right side at $qr$ would put both primes on the same shift. Here they lie on **different** shifts.

Let $N_\tau(a,q,r)$ count the indicated $t$ with

* $n_i=a p$, where $p$ is a prime of type $\tau\in\{I,S\}$,
* $q\mid n_j$ and $r\mid n_k$,
* neither $n_j$ nor $n_k$ divisible by any inert prime through $y=X^\zeta$.

Write $P_\tau(a)$ for the prime count subject only to the first condition and the original interval and progression, and put $V(y)=\prod_{\ell\in I,\ell\le y}(1-2/(\ell-1))$.

**Theorem.** For every $A>0$, for all sufficiently small fixed $\zeta>0$,
$$
 \limsup_{X\to\infty}\frac L X
 \sum_{a,q,r}\left|N_\tau(a,q,r)-\frac{V(y)P_\tau(a)}{qr}\right|
       \ll_{A,v}\zeta^A .                                             \tag{1}
$$
The sum runs over the three displayed sets. Hence the same estimate holds with $|2N_S-N_I|$ inside the sum. The comparison allows an arbitrary joint table on the entire cofactor and both named primes.

Prescribe any one of $I,S,T$ independently at each of $q,r$. Each count summed over this restriction has order $\asymp_v \zeta^{-2/3}X/L$. A parameter occurs at most $O_v(1)$ times, so this is also the order for distinct parameters. On the marked tuples, one can match all but a fraction tending to zero of the inert $p$ to split replacements, using each split tuple at most twice. The replacement keeps **both** neighboring prime divisibilities, and $p$ changes by a multiple of $qr$. In particular one may require a simultaneous inert divisor on each neighbor. One can instead preserve two allowed factors. The remaining factors of both sites can still be dirty above $y$.

## Dispersion with different right sides

Take dyadic ranges $a\sim N$, $m\sim P$, $q\sim Q$, $r\sim R$ with $NP\asymp X$ and
$$
 X^b/2\le N\le4X^{2b},\qquad X^u/2\le Q\le X^{u+b},\qquad
 X^v/2\le R\le X^{v+b}.
$$
Use half-open dyads and allow subintervals. Take $q,r$ prime, $a,m$ arbitrary positive integers. Fix distinct nonzero $c_1,c_2\in\{-2,-1,1,2\}$, and a unit $c_0\bmod d$, $d\le X^{b/10}$. For intervals $J_a\subset[P,2P]$ and arbitrary coefficients of absolute value at most one,
$$
 \left|\sum_{a,m,q,r}\alpha_m w(a,q,r)
 \mathbf1_{m\in J_a}\mathbf1_{am\equiv c_0\ (d)}
 \left(\mathbf1_{am\equiv c_1\ (q),\ am\equiv c_2\ (r)}
                  -\frac1{qr}\right)\right|
       \ll_v X^{1-.4b}.                                             \tag{2}
$$

Cauchy in $m$ bounds the square by $O(P)$ times the expanded second moment. The diagonal $a=a'$ costs $O_v(NP)$ in that moment, since each $am-c_i$ has boundedly many prime divisors in the required range and the reciprocal sums are bounded. Fix distinct $a,a'$ in the same dyad. The two $d$ tests require units $a\equiv a'\pmod d$, giving a common class $m\equiv m_*\pmod d$. Write $J=J_a\cap J_{a'}$.

In the expansion let $s,t'$ denote the primes for $a'$, of sizes $Q,R$. We use $t'$ only as a prime index. Overlaps $q=s$ or $r=t'$ make the two joint tests incompatible because these primes exceed $|a-a'|$. Including the subtractions, all overlaps cost
$O(P(1/Q+1/R)+Q+R)$ by counting one congruence pair at a time. For disjoint primes the mixed terms and constant term subtract $|J|/(d q r s t')$ up to $O(1/(qr)+1/(s t'))$ per tuple, at total rounding cost $O(QR)$. Thus it suffices to bound the weighted sum of the joint CRT discrepancies by
$$
                         O_v(X^{1-3b})                              \tag{3}
$$
per $a,a'$. The weights are $w(a,q,r)\overline{w(a',s,t')}$.

### Removing one prime weight while retaining a nonconstant phase

Put $D=daa'$, $V_{t'}=D r s t'$. Let $m_0$ be the common CRT root. The integer $aa'm_0$ has residues $c_1a',c_2a',c_1a,c_2a$ at $q,r,s,t'$ and $aa'm_*$ at $D$. Consequently
$$
 \frac{m_0}{d q r s t'}\equiv
    \frac{c_1a'}{q V_{t'}}+\frac{A_{t'}\overline q}{V_{t'}}\pmod1,     \tag{4}
$$
where $A_{t'}$ has residues
$$
 aa'm_*-c_1a',\quad(c_2-c_1)a',\quad c_1(a-a'),\quad c_2a-c_1a'
                  \qquad\text{at }D,r,s,t' .
$$
All inverses are in the displayed denominators. In particular the residues at $s,t'$ are nonzero: for the last one a positive ratio of two distinct $c_i$ would be $2$ or $1/2$, excluded for $a,a'$ in a common half-open dyad.

Use [Vaaler's interval approximation as in the three-modulus proof](../../Simultaneous-Cubic-Fibres/balanced/balanced-ranges.tex#L141), of degree
$$
 H_0=\lfloor Q^2 R^2 X^{-1+4b}\rfloor .
$$
The nonnegative error majorant is summed with the absolute weights, which still separate. Its constant costs $O(Q^2R^2/H_0)=O(X^{1-4b})$. At any nonzero mode $|l|\le H_0\le X^{8b}$, omit first the factor $e(l(xaa'-c_1a')/(qV_{t'}))$ for an endpoint $x$ of $J$, where $e(z)=\exp(2\pi i z)$. As in [the single-prime argument](beyond-half.md#the-inverse-phase), Fourier inversion in $\log(q r s t'/(Q^2 R^2))$ with a fixed smooth cutoff restores it by separated twists with cost
$$
 \ll 1+H_0P/(dQ^2R^2)\ll X^{3b}.
$$
Indeed the $L^1$ norm of the Fourier transform is bounded by a constant times the sum of the $L^2$ norms of the function and its first derivative. Endpoints can be moved to half-integers, with total main term change $O(1)$.

**Freeze $r,s$**, one prime at each of the two different sizes from opposite sides of the first Cauchy expansion. The remaining weights separate in $q,t'$. Cauchy in $q$ removes its weight and extends the nonnegative square to all integers in the dyad. For $t'=t''$ the inner $q$ sum costs $O(Q)$. For distinct $t',t''$ different from $r$, write $e_M(z)=e(z/M)$. The inner sum takes the form
$$
 Z=\sum_{q\sim Q} f_1(q) f_2(q) f_3(q),\qquad
 f_3(q)= e_{s t''}(B\overline q)\mathbf1_{(q,s t'')=1}.              \tag{5}
$$
Here $f_1,f_2$ are reciprocal phases on units and zero elsewhere, of periods $P_1=D r$, $P_2=t'$ respectively. The coefficient $B$ is a unit at both $s,t''$. In local additive-character coordinates at $s$, the coefficient is
$$
 \pm l c_1(a-a')\overline{D r}
                    (\overline{t'}-\overline{t''})\pmod s.
$$
It is nonzero since $s>2R$ and $|l|,|a-a'|<s$. At $t''$ the coefficient is $\pm l(c_2a-c_1a')\overline{D r s}$, also nonzero. These formulas follow by subtracting the two phases in (4) before separating the coprime periods. The extension in $q$ retains the coprimality tests in each summand.

### Two periodic shifts

We prove $|Z|\ll Q X^{-25b+o(1)}$. Put $H=\lfloor X^{100b}\rfloor$. We have $HP_i=o(Q)$ for $i=1,2$, since $D\le X^{4.2b}$ eventually and $u-v\ge1000b$. Average over shifts $hP_1$ for $1\le h\le H$ and apply Cauchy on the enlarged interval. As in [the one-period calculation](../../Simultaneous-Cubic-Fibres/balanced/balanced-ranges.tex#L105),
$$
 |Z/Q|^2\ll H^{-1}+H^{-1}\sum_{h=1}^H |Z_h|/Q ,
$$
where $Z_h$ is the correlation at displacement $A=hP_1$ on the overlap. The $f_1$ factor is now just $\mathbf1_{(q,P_1)=1}$. Repeat this argument on $Z_h$ with shifts $kP_2$, obtaining
$$
 |Z_h/Q|^2\ll H^{-1}+H^{-1}\sum_{k=1}^H |Z_{h,k}|/Q .
$$
In $Z_{h,k}$, put $C=kP_2$. Besides the interval, the factors from the first two periods require
$$
              (q(q+C),P_1)=(q(q+A),P_2)=1 .
$$
The phase at $s t''$ is, up to sign,
$$
 B\big((q+A+C)^{-1}-(q+A)^{-1}-(q+C)^{-1}+q^{-1}\big)
$$
with all poles omitted. For fixed $h$, the four translates are distinct modulo $s$ since $A+C<s$ and $A=C$ would imply $t'\mid h$. They are distinct modulo $t''$ except for at most two values of $k$: $A,C$ are nonzero there, $H<t''$, and coincidences require $C\equiv\pm A\pmod{t''}$.

Use the trivial $O(Q)$ bound on the exceptions. Otherwise expand the two coprimality restrictions by inclusion-exclusion, obtaining $X^{o(1)}$ progressions of step coprime to $s t''$. At each of $s,t''$ the rational function has four distinct simple poles with nonzero coefficients, even after the affine change of variable for a progression and addition of a completion frequency. The [rational-function Weil bound and interval completion](../../Simultaneous-Cubic-Fibres/balanced/balanced-ranges.tex#L126) give
$$
 |Z_{h,k}|/Q\ll X^{o(1)}\left((s t'')^{-1/2}+\frac{\sqrt{s t''}}{Q}\right)
                \ll X^{-490b+o(1)}.
$$
Indeed $s\asymp Q$, $t''\asymp R$, and $u-v\ge1000b$. Thus $|Z_h|/Q\ll X^{-50b+o(1)}$ and the claimed bound for $Z$ follows.

For fixed $r,s$, Cauchy in $q$ therefore costs at most
$$
 \big(Q(QR+QR^2 X^{-25b+o(1)})\big)^{1/2}
           \ll QR X^{-12.5b+o(1)} .
$$
Restoring all factors and summing the mode coefficients of total size $O(\log X)$ yields the bound
$$
 \ll X^{1-4b}+Q^2R^2 X^{3b-12.5b+o(1)}
       \ll X^{1-3b}.
$$
This proves (3). The first Cauchy square is at most $O(P(NP+N^2X^{1-3b}))$, proving (2).

## Counting the marked triples

Apply (2) with $a$ replaced by $g_i a$ and $c_1=j-i$, $c_2=k-i$. For each assigned sieve residue on the two neighbors, at squarefree level $d\le X^{b/10}$, the extra congruence on $g_i a p$ is a unit class. Dyadic blocks and divisor-bounded sieve coefficients cost $X^{o(1)}$ per $d$ including the assignments. Thus the replacement of the two prime tests by $1/(qr)$ costs $O(X^{1-.2b})$ after summing all sieve indices. The prime coefficient enforces $p\equiv1\pmod{Q_i}$ and its Frobenius type. Only the height interval varies with $a$.

For any joint table $|w|\le1$, what remains has bounded cofactor coefficient $\beta_a=\sum_{q,r} w(a,q,r)/(qr)$. The [bilinear marked estimate](../sign-transfer.md#transfer-for-a-bilinear-mark) applies with this common coefficient at all $d$: both variables have fixed positive power length, the cofactor and prime are units at each sieve prime, and the height cut is the product interval. The total discrepancy has arbitrary logarithmic saving. Upper and lower fundamental-lemma sieve weights through $y$ at level $X^{b/10}$ have main factors $(1+O_{C,v}(\zeta^C))V(y)$ for any $C$, for sufficiently small $\zeta$. The principal sum multiplying each such factor is
$$
                \sum_{a,q,r}w(a,q,r)P_\tau(a)/(qr).
$$
As in [the one-prime case](beyond-half.md#keeping-both-small-prime-tests), use the upper polynomial with the table, bounding the exact-test error by the upper minus lower polynomials with unit table. By the [fixed-field prime and clean mean estimates](../../Arithmetic-Records.tex#L623), $P_I(a)=2P_S(a)+O_M(X/(a L^M))$, $P_S(a)\asymp X/(aL)$, and $\sum_{a\in\mathcal A}1/a\asymp_v L^{2/3}$. Each prime reciprocal sum tends to a positive constant even when restricted to any one of the three indicated classes. Consequently the unsigned main scale is $\asymp_v\zeta^{-2/3}X/L$. Taking $C>A+1$ and selecting signs of the discrepancies proves (1) and the signed comparison. ∎

[Exact checks](check_two_neighbors.py) verify the CRT calculation, both periodic shifts and the exponent inequalities.
