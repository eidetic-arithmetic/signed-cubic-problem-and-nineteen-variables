# A finite-fold definition along infinite totally real towers

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Every fixed totally real field](real-witnesses.md#one-polynomial-for-a-fixed-totally-real-field) · [The scale family](scale.md#the-two-levels) · [Checks](check_stable_witnesses.py)

## Uniformity from a rank-one curve

[Digit decomposition](effective-witnesses.md#shortening-the-test) lowers the fourth-power estimate to any prescribed positive power by allowing the degree-four predicate to use more variables. The resulting coefficients and number of variables still depend only on $e$ and the chosen power.

Use the rational elliptic curve and point
$$
                     E\colon Y^2=X^3-16X+16,\qquad T=(0,4).
$$
Here $E(\mathbf Q)=\mathbf Z T$ by the [Mordell–Weil data for 37.a1](https://www.lmfdb.org/EllipticCurve/Q/37/a/1). The transformation from $y^2+y=x^3-x$ is $(X,Y)=(4x,8y+4)$, taking the generator $(0,0)$ to $T$. Its $j$-invariant $48^3/37$ is nonintegral, so it has no complex multiplication.

**Theorem.** Fix a positive integer $e$. One integer polynomial $D_e(x,\mathbf w)$ of degree at most four defines $\mathbf Z$ over every unital subring of $\mathcal O_M$ for every totally real algebraic extension $M/\mathbf Q$ satisfying
$$
                           [e]E(M)\subseteq E(\mathbf Q).          \tag{1}
$$
Integer inputs have ordinary integer witnesses. On input $n\in\mathbf Z$ every witness coordinate has absolute logarithmic height $O_e((1+|n|)^4)$, independently of $M$ and its degree. Thus the definition is finite-fold in every such $M$ with the Northcott property, meaning that its sets of elements of bounded absolute height are finite. This includes every number field satisfying (1).

* One polynomial works **over the full rings of integers in continuum many pairwise nonisomorphic infinite towers**, as well as in all their unital subrings. For each input the union of the fibres across all these towers is finite.
* At any fixed degree bound one polynomial works for all totally real number fields in that range in which $E$ still has rank one. For each integer input there are only finitely many complete tuples even across that whole collection in $\overline{\mathbf Q}$.

We prove these consequences [below](#the-fields). The theorem concerns rings of algebraic integers. Integrality is used both in the denominator argument and in bounding the heights of all auxiliary variables.

The mechanism combines [Poonen's elliptic denominator method](https://arxiv.org/abs/math/0204001) with [OpenAI's first difference of the quadratic height](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/elliptic.tex#L288-L330). Two points of indices $j,r$ will have $r\asymp j^2$, and a divisibility will force $j\mid r$. The input will equal $r/j$. Consequently the input itself bounds *both* indices. For completeness we may choose between two nearby indices $j$. This lets us insist on a large denominator without a Diophantine approximation theorem.

## Coordinates and inequalities valid in every layer

Use $S\le_* U$ to mean that $U-S$ is a sum of four squares. This implies the inequality at every embedding, and suffices whenever the intended difference is a nonnegative rational integer. There is no need for a universal quadratic form over $M$. All variables of any given solution lie in the ring of integers of a finite totally real subfield $K$, of degree $d$. The argument at each layer will have constants independent of $d$.

For an affine point use $X=A/B^2$, $Y=C/B^3$ with
$$
 \begin{gathered}
 C^2=A^3-16AB^4+16B^6,\qquad AU+BV=1,\qquad H=A^2+B^4,\\
                         1\le_* B,\qquad U^2+V^2\le_* 4H.        \tag{2}
 \end{gathered}
$$
Every rational affine point has such a code in $\mathbf Z$. Write its reduced coordinates as $(a/b^2,c/b^3)$ with $b>0$, $\gcd(a,b)=\gcd(c,b)=1$. These denominator powers follow by taking valuations in the integral equation. Use $A=a,B=b,C=c$. For $b>1$ take $U$ an inverse of $a$ modulo $b$ with $|U|\le b/2$, and $V=(1-aU)/b$. For $b=1$ use $U=0,V=1$.

Conversely for a rational point every code in $\mathcal O_K$ satisfies
$$
                  (A,B,C)=(u^2 a,u b,u^3 c)
                     \qquad (u\in\mathcal O_K^\times).           \tag{3}
$$
Indeed $u=B/b$ is a priori in $K^\times$. A negative valuation would contradict integrality of $A$ or $B$, and a positive valuation contradicts $AU+BV=1$. Therefore $N_{K/\mathbf Q}(H)=(a^2+b^4)^d$ and $N_{K/\mathbf Q}(B)=b^d$. Units disappear when we take norms.

For $i\ne0$ denote the corresponding reduced data at $[i]T$ by $a_i,b_i,c_i$ and $h_i=a_i^2+b_i^4$. By the canonical height estimate on this fixed curve,
$$
                  \log h_i=\gamma i^2+O(1),\qquad
                  \gamma=4\widehat h(T)>0,                       \tag{4}
$$
where $h(X(P))=2\widehat h(P)+O(1)$ for the absolute logarithmic height $h$. Indeed $h_i$ lies between the square of the maximum of $|a_i|,b_i^2$ and twice that square.

## The equations

Use (2) for $P,Q,Q+T$, requiring $P=[e]P'$ and $Q=[e]Q'$ for affine points $P',Q'$ also coded by (2). These conditions need only polynomial equations over $\mathbf Z$. The graphs of the fixed morphisms on $E$ are closed, so take equations over $\mathbf Q$ for their restrictions to the affine charts and clear denominators using $B\ne0$. For $e=1$ omit the preimages. Write subscripts $P,Q,+$ on the coordinates and heights of the first three points. Require
$$
 \begin{aligned}
     C_0&\le_* H_P,\qquad H_P\le_* C_1 B_P^4,\\
     H_Q H_P&\le_* H_+,\qquad H_+\le_* H_Q H_P^3,\\
     (1+x^2)^2&\le_* B_P,\\
     B_Q&=B_P R,\qquad A_Q R C_P-x A_P C_Q=B_P Z .              \tag{5}
 \end{aligned}
$$
The positive integers $C_1,C_0$ will be chosen in this order. All variables are integral, including $R,Z$.

## The index quotient

Condition (1) gives $P=[j]T,Q=[r]T$ for nonzero rational integer indices. Taking real products in the first two rows of (5), then $d$-th roots, gives
$$
               C_0\le h_j\le C_1 b_j^4,\qquad
               h_j\le h_{r+1}/h_r\le h_j^3 .
$$
By increasing $C_0$ we make $|j|$ arbitrarily large in every solution. Equation (4) implies
$$
             \log b_j=\tfrac14\gamma j^2+O_{C_1}(1),\qquad
             j^2-O(1)\le 2r\le 3j^2+O(1).                       \tag{6}
$$
In particular $r>0$. From (3) the divisibility in (5) gives $b_j\mid b_r$ in $\mathbf Z$, since their rational quotient is integral.

Here are the two formal group facts needed at this point. For an integral Weierstrass equation at any prime $p$, points reducing to infinity are parametrized by $z=-X/Y\in p\mathbf Z_p$, with zero corresponding to the identity. The integral formal group law has linear part $z_1+z_2$. Thus the subset with $v_p(z)\ge l$ is a subgroup for every $l\ge1$, and
$$
                       z([m]P)\equiv m z(P)\pmod {p^{2l}}         \tag{7}
$$
on this subgroup for every $m\in\mathbf Z$. These statements concern the formal neighborhood of the smooth identity and apply also to the given model at bad primes. See Silverman, *The Arithmetic of Elliptic Curves*, Chapters IV, §§1–3 and VII, §2. At $[i]T$ the condition for this subgroup is $p^l\mid b_i$, and then $v_p(z)=v_p(b_i)$, by the reduced coordinates.

For $g=\gcd(j,r)$ the subgroup property gives $b_j\mid b_g$ by taking an integer combination of $j,r$ prime by prime. If $g<|j|$ then $g\le |j|/2$ and
$$
               \log b_g\le\tfrac14\log h_g
                   \le \tfrac1{16}\gamma j^2+O(1),
$$
contradicting (6). Therefore $r=mj$ for an integer $m$ with $|m|\asymp |j|$.

Substitute $z([i]T)=-a_i b_i/c_i$ into (7), for every $p\mid b_j$ with $l=v_p(b_j)$. Divide by $b_j$ and clear the unit denominators at $p$. This gives
$$
                 a_r(b_r/b_j)c_j-m a_j c_r\equiv0\pmod {b_j}.
$$
Replacing the reduced triples by (3) multiplies both terms by the same unit $u_Q^3 u_P^2$. The last equation of (5) thus gives $B_P\mid(x-m)A_P C_Q$. Both factors $A_P,C_Q$ are invertible modulo $B_P$ by (2) and $B_P\mid B_Q$. Hence $b_j\mid x-m$ in $\mathcal O_K$.

But the third row of (5) gives $N_{K/\mathbf Q}(1+x^2)^{1/d}\le b_j^{1/2}$. Consequently
$$
           |N_{K/\mathbf Q}(x-m)|^{1/d}
                \le b_j^{1/4}(1+m^2)^{1/2}< b_j
$$
by Cauchy–Schwarz at every embedding and (6) for large $C_0$. This forces $x=m$, independently of $d$.

## Existence and sizes

Since $[e]T\ne O$, there is a neighborhood $V$ of the identity on $E(\mathbf R)$ disjoint from $V+[e]T$. Off $V$ the coordinate $X$ is bounded by compactness. Fix $C_1$ larger than the maximum there of $1+X^2$. For $x=n$ take $j$ equal to one of $e\lfloor n/e\rfloor$ and $e\lfloor n/e\rfloor+e$, choosing a point $[j]T$ outside $V$. Set $r=nj$. Then $j=n+O_e(1)$ and $2r=2j^2+O_e(|j|)$. The upper bound on $H_P$ holds for the reduced rational code by our choice of $C_1$. Now fix $C_0$ sufficiently large in the soundness proof. For large $|n|$ the remaining height comparisons hold for these codes by (4) and exponential growth of $b_j$. Both preimages can be taken rational since $e\mid j,r$. The formal group subgroup property and (7) give the required divisibility and the last equation in (5) with ordinary integer witnesses. All slacks are nonnegative integers. Include the remaining small inputs by a finite disjunction of equalities, with idempotent selectors and all inactive variables zero.

For any solution at $n$, (6) now gives $|j|\ll_e 1+|n|$ and $|r|\ll_e (1+|n|)^2$. The logarithmic heights of the abscissas of all five points are $O_e((1+|n|)^4)$ by (4) and the quadratic scaling of canonical height under $[e]$. This bounds even the possibly nonrational preimages.

For **any** point coded by (2), $H\ge1$ at every embedding and $(A,B^2)$ is primitive. Thus
$$
              h(H)=d^{-1}\log N_{K/\mathbf Q}(H)
                         \le 2h(X)+\log 2.
$$
Equation (2) now bounds the heights of $A,B,U,V$, and hence of $C$. The two quotients in (5) are determined and have the same order of height bound by the elementary height inequalities. For every four-square slack the squared absolute value of each coordinate is bounded by the slack at every embedding, giving the required height bound on all witnesses. Reduce to quadratic equations using determined product gates and sum their squares. The gates preserve the height estimate and a real embedding gives equivalence. This proves the theorem.

## The fields

**Bounded degree with rank one.** Fix $D$. If $[K:\mathbf Q]\le D$ and $E(K)$ has rank one, the subgroup $\mathbf Z T$ has finite index. Each coset has a representative of canonical height at most $\widehat h(T)$ by subtracting an integer multiple of $T$ in the real Mordell–Weil line. Across all these fields the representatives belong to a finite set by Northcott's theorem and the bounded height difference. Take $e$ divisible by all the resulting finite indices. This supplies (1) with one $e$, and the uniform height bound and Northcott give the asserted joint finiteness.

**Infinite degree.** Use [Mazur–Rubin, *Diophantine stability*, Definition 1.1 and Theorem 1.2](https://arxiv.org/pdf/1503.04642#page=2). The curve is simple and all its geometric endomorphisms are defined over any base here. Over each totally real number field $K$ in the construction, infinitely many odd primes $\ell$ admit infinitely many cyclic extensions $K'/K$ of degree $\ell$ with all real places split and $E(K')=E(K)$. Start at $\mathbf Q$. For an edge at depth $i$ choose such a prime, then discard every candidate containing an element outside $K$ of absolute logarithmic height at most $i$. Only finitely many candidates disappear. Each such element has degree at most $\ell[K:\mathbf Q]$ and determines the entire extension over $K$ by primality. Apply ordinary Northcott at this step.

Build a binary tree this way, using distinct primes for all edges by choosing them in order of depth. The union $M$ along every path is totally real and satisfies $E(M)=E(\mathbf Q)$. All elements of bounded height occur by a bounded depth, and the tree has finitely many nodes up to that depth. Thus bounded-height sets are finite even in the union of the fields across the entire tree. The primes dividing degrees of finite subfields of $M$ are exactly the edge primes along the path. Different paths therefore give nonisomorphic fields. The same polynomial with $e=1$ handles all the paths and has jointly finite fibres.

The [multiquadratic tower theorem](../../../research/power-separation/fields.tex#L99-L127) gives existential definitions even over the fields themselves. The towers here are chosen for (1) and simultaneous finiteness of integral witnesses.

## Consequence for the cubic family

With $e$ fixed, combine $D_e$ with [OpenAI's single-fold representation](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/main.tex#L41-L60) as in [the construction over a fixed number field](real-witnesses.md#computably-enumerable-sets-and-the-fixed-cubic). For any c.e. set $A$ the same integer family $F=1,\ Q_n=0$ has finite fibres over every unital subring of $\mathcal O_M$ for all the Northcott fields in (1), nonempty precisely when $n\in A$. Every individual solution lies at a finite layer where the [scale argument](scale.md#homogeneous-reports-and-the-scale) applies. Four-square representations of fixed integers have bounded absolute height, hence are finite even in the full tower by Northcott. All circuit and table entries are then determined. This gives one family with jointly finite fibres for the entire binary tree.

The same holds for the [one-exception construction](one-exception.md#the-image). Fix $e=1$ and use this circuit for its set $B$ before choosing the weights and the recoding of the input. The single missing point has an empty or finite nonempty preimage on the integral rings according to the chosen bit, with joint finiteness across the tree. In any unital subring of a path field containing a nonintegral element $\alpha$, the preimage is Zariski dense by the [conductor argument](approximation.md#one-family-across-every-subring-of-a-number-field) in the finite field extension $\mathbf Q(\alpha)/\mathbf Q$ applied to $\mathbf Z[\alpha]$. Thus the trichotomy is simultaneous across **all** unital subrings of all the path fields.
