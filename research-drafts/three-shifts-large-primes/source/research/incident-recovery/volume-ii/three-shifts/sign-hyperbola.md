# A quadratic divisor test at the half level

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Three-shift handoff](HANDOFF-2026-12-26.md) · [Prime log weights](cofactor-moments.md) · [The fixed-list model](Weighted-labels.md)

Let $\chi$ be the nonprincipal quadratic character modulo three and $r=1*\chi$. The function $r$ is nonnegative. Its value at a prime outside $6$ is two for a split or inert prime in $\mathbb Q(\sqrt[3]2)$ and zero for a transposition. The character thus distinguishes a class the inert-prime sieve does not reject.

## Restoring a central divisor strip

Put $L=\log X$, fix $A>0$ and take $R=\sqrt X/L^A$. The following estimate uses all integers, so one may impose an arbitrary extra weight of absolute value at most one.
$$
 \frac1X\sum_{X<n\le2X}
 \left|\sum_{R<d\le\sqrt n,\ d\mid n}\chi(d)\right|
 \ll_A L^{-1/40}.
 \tag{1}
$$
In particular, on $n\equiv1\pmod3$, pairing complementary divisors gives
$$
 r(n)=2\sum_{d\le R,\ d\mid n}\chi(d)+E(n),
 \qquad \sum_{X<n\le2X,\ n\equiv1\ (3)}|E(n)|\ll_A X L^{-1/40}.
 \tag{2}
$$
The square-root divisor of a square costs $O(\sqrt X)$ in total. In contrast, counting divisors in the strip with absolute values inside the inner sum has order $X\log L$.

**Proof.** Set $S=\sqrt{2X}$. First the proportion of integers having any divisor in $(R,S]$ is $O_A(L^{-.06})$. Write $\Omega$ for the number of prime factors with multiplicity. Use the standard Selberg–Delange bound $\sum_{m\le T} z^{\Omega(m)}\ll_z T(\log T)^{z-1}$ for $z=3/2,3/4$, from the Euler product $\zeta(s)^z\prod_p(1-p^{-s})^z/(1-zp^{-s})$ whose remaining product converges absolutely in a half plane containing $\Re s=1$. The proportion with $\Omega(n)>(3/2)\log L$ is
$$
 \ll L^{1/2-(3/2)\log(3/2)}.
$$
For the rest write $n=dh$ and count every possible pair with $R<d\le S$. Take $z=3/4$. The count divided by $X$ is
$$
 \ll L^{-(3/2)\log z}\frac1X\sum_{R<d\le S} z^{\Omega(d)}
             \sum_{h\le2X/d} z^{\Omega(h)}
 \ll_A (1+\log L)L^{-1/2-(3/2)\log(3/4)}.
$$
The last step uses dyadic blocks in $d$ of which there are $O_A(1+\log L)$. Both exponents are below $-.06$.

Next the mean square of the signed sum is $O_A((1+\log L)^3)$. Expand using divisors $d,e$ and put $d=ga,e=gb$ with $(a,b)=1$. The count of common multiples in the required interval is
$$
 \frac{2X-\max(X,d^2,e^2)}{gab}+O(1).
$$
There are $O(X)$ pairs, so the total normalized rounding error is bounded. For $g>R$ take absolute values in the main term, giving at most
$$
 2\sum_{R<g\le S}\frac1g\left(\sum_{a\le S/g}1/a\right)^2
 \ll_A (1+\log L)^3.
$$
For $g\le R$ the normalized numerator $(2X-\max(X,g^2a^2,g^2b^2))/X$ lies in $[0,1]$ and decreases in $b$. The character sum $\sum_{b\le B,(a,b)=1}\chi(b)$ is $O(\tau(a))$ by Möbius inversion and periodicity. Partial summation on $R/g<b\le S/g$ thus bounds the inner sum with its weight $1/b$ by $O(\tau(a)g/R)$. The remaining bound is
$$
 \ll \frac1R\sum_{g\le R}\sum_{R/g<a\le S/g}\frac{\tau(a)}a
 \ll \frac1R\sum_{g\le R}(1+\log(S/g))^2
 \ll_A (1+\log L)^2.
$$
The last estimate follows by grouping $g$ between $2^{-j-1}R$ and $2^{-j}R$. Cauchy–Schwarz with the support bound proves (1). ∎

## A bounded single-site failure rule cannot hide the allowed large prime

Take one fixed unit progression $n\equiv1\pmod Q$ with $6\mid Q$, on $X<n\le2X$. Write $\mathbb E$ for the uniform expectation there. A large prime means $P\mid n$, $P>\sqrt{2X}$. It is unique when present. A successful site in this section means that this prime exists and is allowed, with **no condition on the cofactor**.

**Theorem.** There is no sequence of real functions $U_X(n)$, even along a sequence $X\to\infty$, with the following three properties.
* $-2\le U_X\le1$.
* $U_X=1$ at every successful site.
* The low divisor readings satisfy, for some fixed $A>0$,
$$
 \sum_{d\le R}\left|\mathbb E\big[U_X(n)\mathbf1_{d\mid n}\big]\right|
       =o(1/L),\qquad R=\sqrt X/L^A .
 \tag{3}
$$

This addresses the single-site construction in which the densities $1-U$ and $1+U/2$ would average to one on every low divisor reading, and the first would exclude success. It uses actual divisors and the fixed progression. The hypotheses differ from the [abstract list lemma](Weighted-labels.md#hiding-a-bad-label-on-one-list), both in the endpoint precision and in the arithmetic compatibility of the signs.

**Proof.** Write $U=U_X$. Put $B(n)=\log P/L$ on integers with a large prime, and zero elsewhere. By the exact log sum,
$$
 B(n)=1-\sum_{p^a\le R,\ p^a\mid n}\frac{\log p}{L}+E_B(n),
 \qquad \mathbb E |E_B|\ll_{Q,A}\frac{1+\log L}L.
$$
Indeed the primes between $R$ and $\sqrt{2X}$ cost this much by Mertens' estimate, and all extra prime powers together cost $O_Q(1/L)$ in mean. Hence $\mathbb E UB\ll_{Q,A}(1+\log L)/L$ in absolute value by (3).

Give an allowed large prime weight $Z(P)=1$ and an inert one weight $Z(P)=-2$. Take $Z=0$ in the absence of a large prime. Then
$$
 \mathbb E ZB=O_Q(1/L).
$$
To see this, sum first over the cofactor $h\le\sqrt{2X}$ with $(h,Q)=1$. Its prime lies in one unit class modulo $Q$. On classes with $\chi=-1$ the weight is one. On classes with $\chi=1$ its Chebotarev mean is $-1$, since split and inert occur there in proportions $1/3$ and $2/3$. Equivalently the mean is $-\chi(h)$ in the prescribed class. This follows because the intersection of the $S_3$ splitting field with a cyclotomic field containing $\mathbb Q(\sqrt{-3})$ is exactly that quadratic field. The fixed-field prime theorem with arbitrary logarithmic saving applies uniformly at these fixed classes. After summing $\log P$, the main term is a constant times
$$
 -\frac1L\sum_{h\le\sqrt{2X},\ (h,Q)=1}
 \frac{\chi(h)}h\left(2-\max(1,h\sqrt{2X}/X)\right).
$$
It is $O_Q(1/L)$ by periodicity and partial summation.

Where $B>0$ we have $U\ge Z$, with equality on allowed primes. Since $B\ge1/2$ there,
$$
 \mathbb E\big[\mathbf1_{B>0}|U-Z|\big]\ll_{Q,A}(1+\log L)/L.
 \tag{4}
$$

We can still use (4) after weighting by $r$. For any fixed $s>1$, Selberg–Delange gives $\mathbb E r(n)^s\ll_{Q,s} L^{2^{s-1}-1}$. The prime values are $2^s$ and zero on the two unit classes modulo three, and the higher prime powers are bounded by $(a+1)^s$ at exponent $a$. For example, the Dirichlet series factors as $(\zeta L(\cdot,\chi))^{2^{s-1}}$ times a product absolutely convergent to the right of $1/2$. For $s>1$ close enough to one, $2^{s-1}-1<.9(s-1)$. Thus $\mathbb E[r\mathbf1_{r>L^{.9}}]=o(1)$. Below that cutoff use (4), obtaining
$$
 \mathbb E\big[r\mathbf1_{B>0}|U-Z|\big]=o(1).
 \tag{5}
$$

Finally, letting $c_Q=\sum_{(d,Q)=1}\chi(d)/d>0$, one has
$$
 \mathbb E r=2c_Q+o(1),\qquad
 \mathbb E[r\mathbf1_{B>0}]=2c_Q\log2+o(1),\qquad
 \mathbb E[rZ\mathbf1_{B>0}]=-2c_Q\log2+o(1).
 \tag{6}
$$
The first formula follows from (2) and elementary progression counts. The constant is $L(1,\chi)\prod_{p\mid Q}(1-\chi(p)/p)>0$. For the other two formulas write $n=hP$. A transposition contributes zero, and a positive-sign prime contributes $2r(h)$. All classes of $h$ coprime to $Q$ with $\chi(h)=-1$ already have $r(h)=0$. Chebotarev on the prime variable again gives relative coefficients $1$ and $-1$ respectively. More explicitly the unsigned mean is
$$
 \frac{2Q}{\varphi(Q)}
 \sum_{h\le\sqrt{X/2},\ (h,Q)=1}\frac{r(h)}{h\log(X/h)}
 +o(1).
$$
The transition $\sqrt{X/2}<h\le\sqrt{2X}$ contributes $O_Q(1/L)$ by $\sum_{h\le H}r(h)\ll H$. Partial summation uses
$\sum_{h\le H,(h,Q)=1}r(h)\sim (\varphi(Q)/Q)c_Q H$ from $r=1*\chi$ by the Dirichlet hyperbola method, or by summing the first formula over the positive-sign classes. This gives the integral $\int_0^{1/2}du/(1-u)=\log 2$.

Equations (5) and (6) now imply
$$
 \mathbb E rU\le 2c_Q(1-2\log2)+o(1)<0.
$$
But (2) and (3) give $\mathbb E rU=o(1)$. This proves the theorem. ∎

The statement does not imply a simultaneous lower bound. A missing triple need not arise by choosing one site uniformly to carry a forced failure with these single-site densities. Also, a test requiring only complete avoidance of inert primes does not force $U=1$ on every allowed large prime when its cofactor can be dirty.
