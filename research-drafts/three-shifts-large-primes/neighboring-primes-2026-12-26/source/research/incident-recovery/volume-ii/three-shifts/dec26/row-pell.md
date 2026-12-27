# A Pell equation for near equalities of opposite inert ratios

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The logarithmic rows](inert-ratios.md#the-test-and-its-scale) · [A fixed twist at ordinary frequencies](row-projection.md#projection-onto-the-clean-entries) · [Finite checks](check_row_pell.py)

An interval of frequencies of length $X^{1/2+\epsilon}$, anywhere on the real line, suffices to remove every nonclean contribution from the row mean in mean square for the **pure** twist $D(n)^{i\tau}$. Here $D$ is the entire inert part in $\mathbb Q(\sqrt[3]2)$, omitting two and three. The key is a bound for near equalities of the ratios at distinct multipliers. Comparing two integral matrices of determinant $-2$ produces a second determinant and a binary quadratic equation with nonzero right side.

## Spacing before the sieve

Suppose $b,b',m$ are positive integers, $b\ne b'$, $b,b'\le X$ and
$$
                X<2bm+1,\ 2b'm+1\le 2X
$$
where both odd values are in $(X,2X]$. Choose positive factorizations
$$
                 da=2bm-1,\qquad ec=2bm+1,
 \qquad          d'a'=2b'm-1,\qquad e'c'=2b'm+1 .
$$
Set
$$
 M=\begin{pmatrix}d&e\\c&a\end{pmatrix},\qquad
 M'=\begin{pmatrix}d'&e'\\c'&a'\end{pmatrix},\qquad
 H=2M(M')^{-1}=
 \begin{pmatrix}ec'-da'&de'-ed'\\ac'-ca'&ce'-ad'\end{pmatrix}
 =\begin{pmatrix}h&k\\j&l\end{pmatrix}.
$$

**Spacing theorem.** Fix $b,b'$. Among tuples for which $h,k,j,l$ are all nonzero, the number satisfying
$$
             \left|\log\frac{d/e}{d'/e'}\right|\le w
$$
is $\ll_\epsilon X^{\epsilon}(1+Xw)^2$ for every $0\le w\le1$ and $\epsilon>0$. There are no primality assumptions.

**Proof.** We have $\det M=\det M'=-2$ and $hl-kj=4$. The logarithmic test gives $|k|\ll wde'$. Since
$$
        \log(a/c)=\log((2bm-1)/(2bm+1))-\log(d/e),
$$
it also gives $|j|\ll(w+X^{-1})ac'$. Consequently
$$
                   0<|kj|\ll w(w+X^{-1})da e'c'\ll (1+Xw)^2 .
$$
Given the integer $kj$, both $kj$ and $hl=4+kj$ are nonzero and have $X^{o(1)}$ signed factorizations. Thus there are $\ll(1+Xw)^2 X^{o(1)}$ matrices $H$.

For a fixed $H$, put
$$
                    N=2b'm,\qquad Y=d'e',\qquad Z_0=a'c'.
$$
Then $Y Z_0=N^2-1$. In $2M=HM'$ multiply the upper left and lower right entries to get
$$
 4(2bm-1)=hjY+klZ_0+hl(N-1)+kj(N+1).
$$
The constant cancels by the determinant identity. Hence
$$
 AY+BN+CZ_0=0,\qquad
 A=b'hj,\quad B=b'(hl+kj)-4b,\quad C=b'kl.
$$
Eliminating $Z_0$ gives
$$
             (2AY+BN)^2-(B^2-4AC)N^2=4AC.                         \tag{1}
$$
All numbers involved have size at most a fixed power of $X$, and $AC\ne0$.

For clarity, (1) has at most $X^{o(1)}$ possible pairs $(2AY+BN,N)$ uniformly in these coefficients. The discriminant
$$
       D_0=B^2-4AC=16\big((b-b')^2-bb'kj\big)
$$
cannot vanish. Indeed, after dividing $b,b'$ by their gcd, their product would divide the square of their difference, forcing both reduced integers to be one. For positive square $D_0$ use signed factorization. Otherwise the algebraic integer $2AY+BN+N\sqrt{D_0}$ in the quadratic field $\mathbb Q(\sqrt{D_0})$ has norm $4AC$. The number of integral ideals of norm $|4AC|$ is at most $\tau(|4AC|)$ by prime ideal factorization. Generators of one principal ideal differ by units. In an imaginary quadratic field there are at most six units. In the real case the logarithms of their absolute values in the first embedding are $O(\log X)$ in magnitude, using also the polynomial bound on the conjugate. Apart from a sign they are separated by at least $\log((1+\sqrt5)/2)$, since a real quadratic unit of absolute value greater than one has that lower bound on its logarithm by its integral trace and norm $\pm1$. This proves the uniform estimate.

Each pair determines $m$ and $Y$ since $A\ne0$. Factoring $Y$ costs $X^{o(1)}$ choices for $d',e'$, the two complementary factors then follow, and $2M=HM'$ determines the rest. This proves the theorem. ∎

## The zero entries on the actual rows

Return to the [rows $\mathcal C_m$](inert-ratios.md#the-test-and-its-scale), with $L=\log X$, $l_0=\log L$, $L^3\le B_0\le L^6$ the multiplier dyad, $W=L^{12}$ and $Z=X^\delta$ for sufficiently small fixed $\delta>0$. Thus $m$ has no prime factor through $W$ and avoids inert primes through $Z$. Each $b\in\mathcal C_m$ lies in $[B_0,2B_0)$, avoids all inert primes and satisfies $bm\equiv1\pmod{54}$. The forms $u=2bm-1$ and $v=2bm+1$ avoid inert primes through $Z$ and $X<v\le2X$. Put
$$
 d=D(u),\quad e=D(v),\quad a=u/d,\quad c=v/e,
 \qquad r_b=d/e,\qquad K_{bm}=\mathbf1_{d=e=1}.
$$
Use primes on the letters for a distinct $b'\in\mathcal C_m$. Write
$$
 R=XB_0 L^{-5/3}l_0^{-4/3},\qquad N_0=\sum_m|\mathcal C_m|.
$$

Assume $K_{bm}=K_{b'm}=0$. The four inert parts have disjoint prime supports since their primes exceed $Z>4B_0$. Thus $k\ne0$. Also $h=0$ would give $ec'=da'$, impossible since $a',c'$ are clean, $d,e$ coprime and $de>1$. Likewise $l\ne0$.

If $j=0$, then $a/c=a'/c'$, and both fractions are reduced since $u,v$ and $u',v'$ are coprime in their respective pairs. Hence $a=a'$ and $c=c'$. Each divides $2m(b-b')$ and is coprime to $m$, so
$$
                         ac\mid 2(b-b'),\qquad a\le2B_0 .
$$
This last event alone costs $o_\delta(R)$ ordered triples $(m,b,b')$. For fixed $b,b',a$ impose $a\mid u$, costing a single class modulo $a$ when possible. The quotient $u/a$ is rough through $Z$ as it is an inert part. Sieve this quotient for roughness, the three remaining forms for avoidance at inert primes through $Z$, and $m$ for its given tests. With $\Delta=6bb'|b-b'|(b+b')$ and $h_*(n)=\prod_{p\mid n,\ p>5}(1+50/p)$ the result is
$$
               \ll_\delta \frac{X h_*(a)h_*(\Delta)}
                                       {B_0 a L^{7/3} l_0^{2/3}} .
$$
Indeed outside $a\Delta$ the five roots are distinct. The rough quotient costs $L^{-1}$, the other three forms together cost $L^{-1}$, and $m$ costs $L^{-1/3}l_0^{-2/3}$ by the two cutoffs. Level $X^{.1}$ suffices on the progression of length $\gg X/(B_0 a)$. The [reciprocal and determinant sums](row-projection.md#separation-of-individual-prime-sizes-in-a-row) over clean $a\le2B_0$ and clean $b,b'$ cost $O_\delta(l_0^{2/3})$ and $O(B_0^2l_0^{-2/3})$, respectively. Thus the exceptional count is $O_\delta(R(l_0/L)^{2/3})$.

In particular for every fixed $\eta>0$, the number of such nonclean ordered triples with
$$
                    |\log r_b-\log r_{b'}|\le X^{-1/2-\eta}
$$
is $o_\delta(R)$ uniformly over these dyads. Indeed the nonzero entries cost $\ll_\eta B_0^2 X^{\min(\eta,1/2)}(1+X^{1/2-\eta})^2$ by the spacing theorem.

## Pure twists on moving intervals

**Corollary.** Fix $\epsilon>0$. Uniformly over the dyads and all real intervals $J$ of length $|J|\ge X^{1/2+\epsilon}$, for any coefficients $|z_{bm}|\le1$ independent of $\tau$,
$$
 \frac1{|J|}\int_J\sum_m\left|\sum_{b\in\mathcal C_m}
              z_{bm}(r_b^{i\tau}-K_{bm})\right|^2 d\tau=o(R).        \tag{2}
$$
Consequently the [centered variance $T_{B_0}(\tau)$](inert-ratios.md#the-test-and-its-scale) satisfies
$$
 \frac1{|J|}\int_J|T_{B_0}(\tau)-T_{B_0}^K|\,d\tau=o(R),\qquad
 T_{B_0}^K=\sum_m\left|\sum_{b\in\mathcal C_m}
             (K_{bm}-\overline K)\right|^2,\quad
 \overline K=N_0^{-1}\sum_m\sum_{b\in\mathcal C_m}K_{bm},                \tag{3}
$$
where the last sum runs over all entries of all rows.

**Proof.** Expand the square. Only nonclean entries contribute, and the diagonal costs $O(N_0)=o(R)$ by [the row counts](inert-ratios.md#sizes-of-the-populations). Take $\eta=\epsilon/2$ in the exceptional count. Every other ordered pair contributes at most $2X^{-\epsilon/2}$ in absolute value by integrating the exponential. The total number of ordered pairs is $O_\delta(R)$. This proves (2). The [centering argument](row-projection.md#the-remaining-variance) applies unchanged with the normalized interval measure to give (3). ∎

Thus for these moving frequencies the pure twist has the same centered row variance, up to $o(R)$ on average, as the actual clean-pair counts. The argument does not yet give a saving on that remaining variance. A fixed interval for the pure twist would also require ruling out a positive proportion of near equalities at much larger widths.
