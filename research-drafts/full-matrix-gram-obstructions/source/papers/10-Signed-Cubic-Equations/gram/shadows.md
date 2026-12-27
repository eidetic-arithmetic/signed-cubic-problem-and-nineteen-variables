# Every arithmetic line can pass while one point remains undecidable

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The fixed pair on a reflection orbit](orbit.md#two-fixed-cubics-and-only-one-moving-value) · [The Gram identity](active.md#the-question) · [Checks](check_shadows.py)

## A fixed image in the integer plane

There exist two fixed integral cubics $G,H$ with zero constant terms such that $E=(G,H)(\mathbb Z^N)$ has all the following properties.

1. For a computably enumerable complete set $K\subseteq\mathbb N$,
   $$
                 (0,2^n)\in E\quad\Longleftrightarrow\quad n\in K .
   $$
   Every displayed fibre is finite.
2. Every two-sided arithmetic progression of distinct points in $\mathbb Z^2$ contains a whole one-sided arithmetic progression in $E$. Even the entire half-plane $\{(g,h):g\ge1\}$ belongs to $E$.
3. On every progression $(g+at,h+bt)$ with $b\ne0$, the attained parameters have natural density one on **each** of $t\to+\infty$ and $t\to-\infty$.
4. Every rational function of $G,H$ which becomes a polynomial of degree at most three in the original variables is affine in $G,H$.

Consequently all tests using one such scalar equality, arbitrary additional output congruences and finitely many polynomial nonvanishing conditions on the outputs have exactly the same answers on $E$ as on $\mathbb Z^2$. The congruences and nonvanishing conditions may be imposed on the **same witness** as the equality. In particular a computable adaptive procedure using these solubility queries cannot decide the displayed membership problem. [The precise oracle](#the-oracle-with-one-equality) is important since two scalar equalities on a common witness can specify the point.

## The two cubics

Use [OpenAI's single-fold representation](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/main.tex#L41-L66) for $\{2^n:n\in K\}$. As [in the fixed pair construction](orbit.md#two-fixed-cubics-and-only-one-moving-value), replace each nonnegative witness by a sum of four squares, multiply the polynomial by its input $u'$ and expand into product equations followed by one linear equation. This gives quadratics with zero constant terms and finite signed fibres over positive $u'$, nonempty exactly at the required powers. The product variables are determined and the four-square decompositions are finite. Existence of one fixed representation suffices.

Add variables $u,e$ and the equations
$$
                        e=0,\qquad u'=u(1-e).
$$
Call the enlarged quadratic list $q_i(v)$, where $v$ includes $u,e$. It has a useful second specialization. At $e=1$ and every other variable except $u$ zero, the sum of squared residuals is exactly one, for **every** integer $u$.

Write $s=v^tv$, let $Y$ be an independent symmetric integral matrix and replace each quadratic monomial in $q_i$ by its matrix entry to obtain $q_i^*(v,Y)$. Add $z$ and four further variables $r\in\mathbb Z^4$ **outside** $v$. Put
$$
\begin{aligned}
 G&=\|Y\|_F^2-2v^tYv+z^2+\sum_i q_i^*(v,Y)^2+r^tr,\\
 H&=u\big(1-4(s-z)\big).
\end{aligned}                                                        \tag{1}
$$
If $H=2^n$ then the parenthesis is an odd divisor of $2^n$ congruent to one modulo four. It must be one. Thus $u=2^n$ and $z=s$. Now
$$
                 G=\|Y-vv^t\|_F^2+\sum_i q_i^*(v,Y)^2+r^tr .
$$
Its vanishing forces $r=0$, $Y=vv^t$, $e=0$, $u'=u$ and a solution of the original list. Conversely each such solution gives exactly one lift. This proves assertion 1.

## Every progression

Use the second specialization, $Y=vv^t$, and $z=s-\delta$, with $\delta$ an arbitrary integer. Then $s=u^2+1$, and (1) becomes
$$
  H=u(1-4\delta),\qquad
  G=1+\delta^2-2\delta(u^2+1)+r^tr.                                 \tag{2}
$$
All values of $G$ at least the displayed lower endpoint are attained by the four-square theorem. Taking $\delta=0$ gives the stated half-plane. This also treats every two-sided progression with $b=0$ and $a\ne0$.

For $b\ne0$ take $\delta=|b|$ and prescribe $t$ so that $1-4\delta$ divides $h+bt$. This gives one full residue class because $\gcd(b,1-4\delta)=1$. On this class put $u=(h+bt)/(1-4\delta)$. The lower endpoint in (2) tends to minus infinity quadratically in $t$, whereas $g+at$ is affine. Both tails in the selected class are therefore attained.

For assertion 3 take any finite set of primes $p\equiv3\bmod4$ not dividing $b$. Each gives the same conclusion on the class $h+bt=0\bmod p$ by choosing $\delta=(p+1)/4$. The upper density of failures in either tail is at most $\prod_p(1-1/p)$ by the Chinese remainder theorem. Dirichlet's divergence of the reciprocal prime sum in this progression makes the infimum zero. The order of limits uses only finitely many primes before taking $|t|$ large. On the horizontal line $H=2^n$ all negative first coordinates are missing, so a claim about both tails there would fail.

## Even after polynomial cancellation

The map (1) has a polynomial section over $\mathbb Q(i)$ with $i^2=-1$. In (2) take $\delta=0$, $u=h$ and
$$
             r_1=g/2,\qquad r_2=(g-2)/(2i),\qquad r_3=r_4=0 .
$$
Then $r^tr=g-1$. The rest of the specialization is polynomial in $g,h$. If $P(G,H)/Q(G,H)$ equals a polynomial in the original coordinates, clear the denominator and pull back by this section. Thus $P(g,h)/Q(g,h)$ already belongs to $\mathbb Q(i)[g,h]$, and to $\mathbb Q[g,h]$ for a rational input by conjugation.

The top forms are
$$
               G_3=-2v^tYv,\qquad H_3=-4u\,v^tv .
$$
They are algebraically independent. Keep only $u$ nonzero in $v$ and allow $Y_{uu}$ to vary. The two forms specialize to $-2u^2Y_{uu}$ and $-4u^3$. Hence every nonconstant polynomial of degree $d$ in the two outputs has degree exactly $3d$ after substitution. This proves assertion 4.

## The oracle with one equality

Consider the following query on output pairs $(g,h)$.

* Use one rational scalar equality whose pullback is a polynomial of degree at most three. Require the displayed denominator nonzero if the expression is given as a fraction.
* Additionally allow finitely many polynomial disequalities and polynomial congruences with constant moduli, or any Boolean condition on the residues modulo a fixed positive integer.

If there is a solution in the plane, the equality after cancellation is affine. Through the solution choose a nonzero integral direction along its level line, arbitrary if the equality is constant. Multiply the direction by a common modulus to preserve every residue. Each excluded polynomial, including any denominator, is nonzero at the starting point and consequently excludes at most finitely many parameters on this progression. Assertion 2 now gives infinitely many solutions in $E$.

The plane query is decidable. Cancel factors and enumerate the finitely many residue classes. In each class use linear integer elimination on the equality. The remaining lattice has rank at least one when nonempty. Test whether the product of excluded polynomials vanishes identically in its free parameters. A nonzero polynomial cannot vanish on the entire integer lattice. Even without a syntactic degree promise one can decide the required cancellation and affine condition by polynomial division. This simulates every query, so computably choosing later queries from earlier answers does not help.

These conclusions concern information obtained **through this pair**. An arbitrary verdict compiler can replace the variables, the readings and the source family. The argument gives no decision for the general single cubic.
