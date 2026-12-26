# The cubic slot is impossible in every degree

## The two exclusions

On $U_3$, given by $yz(y+z)=F(x)=6x^3+x^2+1$, the following hold unconditionally.

* Over $\mathbb F_7$ there is **no** polynomial solution with $3=\deg y<\deg x<\deg z$, however large the last two degrees.
* Over $\mathbb Q$ every nonconstant polynomial solution has **all three slot degrees at least six**. No integral sample is needed.

The first result treats one projection by its entire group of sections. In particular [any first nonconstant reduction at seven from a rational integral sample](../../flex7.md#a-reduction-lemma-for-arbitrary-degree) now has smallest slot degree at least six. For the second result a new obstruction to constant-slot reduction at a node will suffice to handle the missing sample.

With [OpenAI's effective truncated Vojta theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281) this bounds the number of **all ordered integral solutions** with $\min(|y|,|z|,|y+z|)\le B$ by $O(B^{1/6})$ effectively. There is no bound on the other coordinates in the definition of this count.

## The congruence on the section height

Work first over $\mathbb F_7$. Every factor of $F(x(T))$ has degree divisible by three because $F$ is irreducible and every root of the factor generates a field containing a root of $F$. Take $\deg y=3$ and write $k=\deg x=3+2g$, $d=\deg z=3+3g$ with $g>0$.

We need $3\nmid k$. The [trace at infinity](../contact.md#trace-at-infinity) gives this here too. Indeed over $\mathbb F_7$ the projective surface diagonalizes as
$$
          (y-4z)^3-(y-2z)^3=(x+3w)^3+5(x-w)^3.
$$
Pair the four terms in any of the three ways and cancel within each pair. This gives the 27 geometric lines. The cube roots for the pair away from the coefficient 5 are rational, whereas the three choices in the other pair are conjugate. Thus each orbit sums to a hyperplane section. Lines generate the geometric Picard group, so its rational invariant subspace is the span of the hyperplane class. Intersection with one line makes the multiple integral. In particular the image is a hypersurface cut over the algebraic closure as needed in the trace proof. The generic slot fiber is separable, its elliptic model still has good reduction at infinity, and the three equal leading terms in that proof cannot add to zero in characteristic seven. Hence $3\nmid g$, equivalently $3\nmid k$.

After an affine parameter change and multiplying all three slots by a common cube root of unity, the irreducible cubic $y$ belongs to the eight rows below. Translation depresses it, then cubes and cube roots of unity together exhaust $\mathbb F_7^\times$ for the leading coefficient. The [orbit check](check_sections.py) covers every resulting cubic.

Use coordinates $X=18x+1$, $L=2z+y$, and $q=1+5y^3$. Over $\mathbb F_7(T)$ we get a point on
$$
      5y L^2=X^3-3X+q,\qquad
      V^2=U^3-3(5y)^2U+(5y)^3 q,\quad U=5yX,\quad V=(5y)^2 L.       \tag{1}
$$
Write $E_y$ for this elliptic curve with identity $O$.

The second model has type $I_0^*$ at $y=0$ and type $I_1$ at each zero of $q^2-4$, by Tate's algorithm. Indeed the former is a simple quadratic twist of a good model, and the latter divisor, given by $(y^3-3)(y^3-5)=0$, is squarefree. The latter check also follows because each critical point of the cubic $y$ has degree at most two, whereas 3 and 5 are noncubes even over $\mathbb F_{49}$. The model at infinity, dividing $U,V$ by $y^2,y^3$, has good reduction $v^2=u^3+2$. Thus the minimal discriminant has degree $3\cdot6+18=36$ and the elliptic surface has $\chi=3$. Its conductor has degree $3\cdot2+18=24$.

Use the [height formula of Schütt and Shioda, §11.8 and Table 4](https://arxiv.org/pdf/0907.0298#page=51), with squared norm denoted by $h$. Each geometric $I_0^*$ contributes either zero or one. For a nonidentity section $R$,
$$
                  h(R)=6+2(R\cdot O)-\sum_v\operatorname{contr}_v(R)\ge3 .
$$
In particular the rational group is torsion-free. A polynomial solution meets the singular point of the Weierstrass model at all three geometric zeros of $y$, so meets nonidentity components there. It misses $O$ at every finite place. At infinity $U/y^2=5X/y$ has pole order $2g$, giving intersection $g$ with $O$. Thus its section $R$ must satisfy
$$
                  h(R)=3+2g=k,\qquad (k,6)=1,\qquad R(\infty)=O.    \tag{2}
$$

## All eight groups at once

Use $u=7^{-s}$ as $L$-function variable. The curve with $y$ itself as parameter has conductor degree eight by the same fiber calculation. Its $L$-polynomial is
$$
     L_0(u)=1+14u+147u^2+686u^3+2401u^4,\qquad L_0(1/7)=9.
$$
For each cubic base change put $A_y(u)=L(E_y,u)/L_0(u)$. This is a polynomial of degree 16. Indeed [Ulmer, Lecture 1, Theorem 9.3](https://arxiv.org/pdf/1101.1939#page=22) gives degrees 20 and 4 since the $j$-invariants are nonconstant. To see divisibility, use [Artin formalism and the polynomiality theorem, Lecture 4, §1.3](https://arxiv.org/pdf/1101.1939#page=54). The induced representation is the original elliptic representation tensored with the permutation representation of the three sheets. Split off its constant vector. The complement has no geometric invariants or coinvariants, since the elliptic curve remains nonisotrivial over the Galois closure, where the permutation representation is trivial. This gives the polynomial quotient.

Here are the coefficient at the middle index, the order $r$ at $u=1/7$, and $49$ times the value of $A_y(u)/(1-7u)^r$ there.

| $y$ | $[u^8] A_y$ | $r$ | $49 A_y^*$ |
|---|---:|---:|---:|
| $T^3+2$ | 705894 | 0 | 576 |
| $T^3+3$ | 12706092 | 0 | 324 |
| $T^3+4$ | −9882516 | 0 | 36 |
| $T^3+5$ | −12706092 | 2 | 1728 |
| $T^3+T+1$ | −3058874 | 0 | 36 |
| $T^3+T+6$ | 1176490 | 2 | 720 |
| $T^3+3T+2$ | −9411920 | 0 | 144 |
| $T^3+3T+5$ | 1176490 | 0 | 36 |

For the [exact computation](#replay), over $K=\mathbb F_{7^n}$ use the quadratic character $\eta$ with $\eta(0)=0$. The trace on the fiber $y=t$ is
$$
               a(t)=-\eta(5t)\sum_{X\in K}\eta(X^3-3X+1+5t^3).
$$
This gives zero at the additive place and the split or nonsplit trace at a node. The traces at infinity agree for the two base lines. Therefore
$$
 n[u^n]\log A_y=\sum_{b\in K}a(y(b))-\sum_{t\in K}a(t).
$$
For $L_0$ add the infinity trace to the second sum, starting with trace $-1$ over $\mathbb F_7$. Compute through $n=8$ and use the functional equation. Every middle coefficient is nonzero, so the sign for the quotient is positive. Its coefficient in degree $8+i$ equals $7^{2i}$ times the coefficient in degree $8-i$.

By the [Tate–Milne theorem, Ulmer, Lecture 1, Theorem 12.1](https://arxiv.org/pdf/1101.1939#page=23), the rank is at most $r$. This excludes six rows by (2). The two remaining tests use different parts of (2).

## The rotation

For $y=T^3+5$ the substitution $T\mapsto 2T$ induces an isometry $\sigma$ of the lattice of rational sections. Its fixed subgroup is zero, since $\mathbb F_7(T^3)=\mathbb F_7(y)$ and $L_0(1/7)\ne0$. If a section as in (2) exists, the rank is therefore two, attaining the analytic rank.

Write $a$ for the minimum nonzero squared norm. A shortest vector and its rotation generate the lattice. In fact they have angle $120$ degrees by $1+\sigma+\sigma^2=0$, and the parallelogram divides into two equilateral triangles. Every point of it is within squared distance $a/3$ of a vertex. Thus no larger lattice with this minimum contains the two vectors. The norm form is $a(i^2-ij+j^2)$ and the regulator is $3a^2/4$.

Rank equality implies the refined BSD formula by the same Tate–Milne theorem. With [the normalization of Griffon and Ulmer, §§8.1–8.2](https://arxiv.org/pdf/1903.03901#page=23), writing $\mathcal S$ for the Tate–Shafarevich group, it gives
$$
          9\frac{1728}{49}=\frac{(3a^2/4)\,|\mathcal S|\,4}{7^2}.
$$
Here there is one closed $I_0^*$ place. All components are rational over its cubic residue field since the untwisted cubic $X^3-3X+1$ splits there, giving local factor four. Every $I_1$ contributes one. The differential height is three and torsion is trivial. Consequently $a^2|\mathcal S|=72^2$. As $a$ is an integer at least three, every lattice norm is divisible by two or three. This contradicts (2).

## The two independent values at infinity

For $y=T^3+T+6$ the following points have coordinates $X=A/D^2$, $L=B/D^3$ on (1).

$$
\begin{array}{c|l}
 & \text{first section}\\ \hline
 A&2T^3+5\\
 B&5T^3+2T+2\\
 D&1
\end{array}
\qquad
\begin{array}{c|l}
 & \text{second section}\\ \hline
 A&T^7+4T^6+2T^4+4T^3+6T^2+5T+4\\
 B&2T^9+3T^8+3T^7+6T^5+T^2+2\\
 D&T^2+3T+5
\end{array}
$$

Both have $\gcd(D,yA)=1$ and specialize at infinity to finite points with distinct abscissae on $v^2=u^3+2$. Both values have order three by the division polynomial $3u(u^3+8)$. Thus they are independent over $\mathbb F_3$. The [polynomial checks](check_sections.py) include these evaluations.

Their heights are $3+2\deg D$, namely 3 and 7. Indeed the intersection with $O$ comes from the denominator and all three geometric $I_0^*$ corrections are one. They generate the whole rank-two lattice. To see this, their Gram determinant is at most $3\cdot7=21$, and a rank-two lattice of minimum squared norm at least three has Gram determinant at least $27/4$ by reducing the second basis vector against a shortest one. Index two or more would require determinant at most $21/4$ for the full lattice. Specialization at infinity now forces every section specializing to $O$ to be divisible by three. Its norm is divisible by nine, contradicting (2). This finishes the finite-field exclusion.

## From a node to two different roots

We give the local step that removes the sample hypothesis. Work over a complete algebraically closed extension of $\mathbb Q_7$, with the [Gauss norm and disc degree conventions](../../discs.md#components-at-seven). Suppose the coordinates are integral on a closed disc and the reduced $x$ is nonconstant, while $y$ reduces to a constant $c\ne0$. The reduced elliptic fiber must be singular since a smooth genus-one curve admits no nonconstant rational map from a line. Thus $c^3=3$ or $5$.

Let $\alpha$ be the corresponding critical point $0$ or $-1/9$ of $F$ and let $c_*$ be the lift of $c$ with $c_*^3=-4F(\alpha)$. Write $F(x)-F(\alpha)=(x-\alpha)^2 H(x)$ with $H$ linear, $H(\alpha)$ a unit. Then
$$
             yL^2-4(x-\alpha)^2 H(x)=y^3-c_*^3,\qquad L=2z+y.
$$
In the residue field $U=\overline L/(\overline x-\overline\alpha)$ is a polynomial and $c U^2=4\overline H(\overline x)$. It is nonconstant and takes both distinct values $\pm\sqrt{4\overline H(\overline\alpha)/c}$. This gives two different residue classes where $\overline x=\overline\alpha$.

In **each** such class $y-c_*$ has a zero. Indeed take analytic square roots of $y$ and $H(x)$ on that open residue disc, by the binomial series about their unit values at a chosen center. Their series have integral coefficients in the coordinate centered there. Of the two factors
$$
             \sqrt y\,L\ \pm\ 2(x-\alpha)\sqrt{H(x)}
$$
at least one has nonzero formal reduction, since their difference does and $\overline x$ is nonconstant. Its reduced constant term vanishes. The series therefore has a zero in the open disc. For example on a closed disc of radius just below one, its first unit coefficient of positive index outweighs the constant term, so the Gauss degree is positive by Weierstrass preparation. At this zero $y^3=c_*^3$ and the prescribed reduction gives $y=c_*$. In particular a constant-slot component is impossible wherever $y$ is injective on its residue disc. The argument allows inseparable reduced maps.

## No local sample required

Suppose now that a rational polynomial solution has least slot degree three. Use the [rational trace and degree bound](../contact.md#bounds-in-every-degree) to get $3\nmid k$ and $k\le45$. The cubic $y$ generates the root field of $F$ at each root. Over $\mathbb Q_7$ these are three conjugates in the unramified cubic extension, since $F$ stays irreducible and separable modulo seven.

By [preservation of the flex](../../discs.md#components-at-seven), wherever the maximum norm exceeds one, $z$ strictly dominates both $x$ and $y$. Hence the roots of $x$ belong to $\{|y|\le1\}$ and the roots of $z$ belong to $\{|x|\le1\}\subseteq\{|y|\le1\}$. The maximal discs of $|y|\le1$ form a single Galois orbit, since each contains a root of $y$. Three discs would partition the $k$ roots of $x$ into three equal sets with multiplicities. Thus there is just one disc $D$.

Normalize $D$ by the rational average of the three roots as center and a radius scale in a totally ramified extension. The normalized $y$ reduces over $\mathbb F_7$ either to an irreducible cubic or to a nonzero multiple of $T^3$. Indeed the three roots have equal pairwise distances. If they separate on $D$, the radius is in the rational value group and their residues form a cubic orbit. Otherwise they reduce to the center.

Take the maximal discs of $|x|\le1$. If one equals $D$, then $z$ has norm one on it by the equation, and reduction retains all three degrees since all roots lie on $D$. This contradicts the finite-field exclusion. Otherwise on every integral component $y$ must reduce to a nonzero constant. In fact a proper subdisc has constant reduction of $y$ and a zero constant is incompatible with $F(\overline x)$ nonconstant. At its residue on $D$ the reduced $y$ has nonzero derivative, since every critical point has degree at most two and neither 3 nor 5 is a cube over $\mathbb F_{49}$. The original $y$ is then injective on that residue disc by the unit linear coefficient. The two roots forced at a node exclude all integral components.

On every remaining component $\|z\|>1$. Scaling $y,z$ inversely in the product $yz^2$ gives the reduced identity $F(X)=YZ^2$, where $X$ is nonconstant. The polynomial $Y$ must have degree at least three and be squarefree if of degree three. Otherwise the normalization of $w^2=Y$ has a rational component mapping nonconstantly by $(X,wZ)$ to the smooth elliptic curve $v^2=F(u)$. Thus all three roots of $y$ lie on a single component and there is no other component. The map of smooth elliptic curves then has degree $k$, as seen from the double covers of the line. It has just one point over infinity. Its separable part is unramified by Riemann–Hurwitz after factoring out Frobenius, so $k$ is a power of seven. By $3<k\le45$ only $k=7$ is possible, already [excluded over the rationals](../../degree7.md). This proves the second assertion.

## Counting by the smallest absolute slot

By [the all-points estimate](../contact.md#every-integral-point), the height is $O(B^{25})$ if the smallest absolute slot is at most $B$. Use [the counting expansion](../../../allcounts.tex#L16-L39) with $\epsilon=1/150$. Away from its finite list of polynomial images, the count is $O(B^{1/6})$. On each listed normalization all three slot degrees are at least six. Integral values of any nonconstant rational polynomial at rational parameters force a fixed denominator bound by the rational root test after clearing coefficients. Restricting any one slot to absolute value at most $B$ now gives $O(B^{1/6})$ parameters per image. Singular points contribute a bounded number. This counts all points, including isolated points and those on two-pole curves, without deciding whether a first point exists.

## Replay

The [trace program](traces.cpp) counts all eight cases with a single convolution per field. Its first array counts the values $-X^3+3X$ and the second is the quadratic character. The transform is on the additive group $(\mathbb Z/7)^n$, using seventh roots of unity modulo 998244353. The absolute coefficients of the convolution are bounded by $7^8$, so symmetric reduction gives the integer sums exactly. Field elements use polynomial bases, with irreducibility checked by enumerating a multiplicative orbit of size $7^n-1$. The [saved rows](traces.txt) give $n$, the finite base sum and then the eight differences of sums in table order. The [reconstruction](trace_analyse.py) uses rational arithmetic and the [section checks](check_sections.py) use SymPy.

```sh
g++ -O3 -std=c++17 -Wall -Wextra traces.cpp -o /tmp/u3contacttraces
leancap-run /tmp/u3contacttraces > /tmp/u3-contact-check-replay
diff -u traces.txt /tmp/u3-contact-check-replay
python3 -B trace_analyse.py
python3 -B check_sections.py
```
