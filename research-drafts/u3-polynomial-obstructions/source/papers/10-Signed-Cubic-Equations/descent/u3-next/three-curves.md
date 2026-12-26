# Three independent elliptic curves and integral division

## What an integral point would supply

Consider the product surface
$$
             yz(y+z)=F(x),\qquad F(x)=6x^3+x^2+1.
$$
Take $(t,b,c)$ to be any permutation of $(y,z,-y-z)$. For each choice of $t$, write $t=m^2r$ with $m>0$ and $r$ a signed squarefree integer. Set $f=t^3+4$ and $g=243t^3+976$. Use the integral model
$$
 E_t:\quad V^2=U^3+rU^2+9r^3f,\qquad
 P_t=(6rx,3mr^2(b-c)).                                  \tag{1}
$$
Changing the order of $b,c$ negates the point. The identity is $t(b-c)^2=t^3+4F(x)$.

**Theorem.** Every integral solution gives three pairwise geometrically nonisogenous elliptic curves. All three points have infinite order and none belongs to twice its rational group. For any nonzero integer $t$, the curve in (1) is geometrically isogenous to no other member with a different nonzero integer parameter.

There is an exact [integral division criterion](#when-division-returns-to-the-surface) for $P_t=[n]Q$. A division by an integer prime to a specified product of local indices always returns to the integral surface. When the odd part of $t$ is squarefree this holds for every division. Large divisions that return give a genuine [descent in the original level](#descent-and-its-limit).

With [effective abc](../contact-primes.md#proof-by-a-primitive-triple), at each of the two largest absolute entries of every sufficiently large solution, $P_t$ is **primitive modulo rational torsion**. This means its class in the free quotient has no divisor of magnitude at least two. For every entry [division by three](#no-large-point-admits-division-by-three) is impossible at large levels. With effective truncated Vojta, [primitivity holds for **all three entries**](#primitivity-on-all-three-curves-without-exceptions) for every sufficiently large solution, including points on the exceptional curves. The primitive case remains open.

The comparison with [the two elliptic curves on the conic surface](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Paired-Rank.md#1-forced-without-any-size-assumption) suggests keeping the local component of the specified point. The prime three suffices here for every ordering. The varying factors $f,g$ will instead control heights.

## A common component at three

The [elementary residue conditions](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/factorprogressions.tex) give $x$ odd, $x\equiv5,7\pmod9$, and $t,b,c\equiv1\pmod3$. Exactly one entry is even and its order at two is 2 or 3. Also $7\nmid t$ since $F$ has no zero modulo 7. No two entries coincide, since $F(x)=2a^3$ would require its order at two to be $1\bmod3$.

For the model (1),
$$
     c_4=16r^2,\qquad \Delta=-144 r^6 f g,\qquad
     j_t=-256/(9fg).                                      \tag{2}
$$
At three the reduction is split multiplicative of type $I_2$. The point reduces to the node $(0,0)$, giving the nontrivial component. Thus $P_t$ is outside $2E_t(\mathbb Q)$. The group of nonsingular points has order two and the formal group has no torsion over $3\mathbb Z_3$ by the formal logarithm. Rational torsion has order dividing four. At seven there is good reduction and the group has order five for $t\equiv1,2,4$ and six for $t\equiv3,5,6$, by counting squares on (1) after undoing the scaling by $m$. Consequently rational torsion has order at most two. Since $b\ne c$, the point has infinite order.

## Geometric nonisogeny for all distinct parameters

We use the following short observation about rational $j$-invariants. Two elliptic curves over $\mathbb Q$ with
$$
                        -1/50< j <0
$$
can be geometrically isogenous only if their $j$-invariants coincide.

Indeed these rational $j$-invariants are nonintegral, hence non-CM. Normalize the two complex lattices to
$\Lambda_i=\mathbb Z+\mathbb Z(1/2+i\lambda_i)$ with $\lambda_i>\sqrt3/2$, using the real negative ray of the classical modular fundamental domain. In fact $\lambda_i<9/10$. To see this, if $\lambda\ge9/10$ then $q=-e^{-2\pi\lambda}$ has $|q|<1/280$. In the series
$E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n$ bound $\sigma_3(n)\le n^4$. The tail from $n=2$ is at most $240\cdot16/280^2$ times $1/(1-6/280)$, so $|E_4|>0.09$. The product formula gives $|\Delta_{\rm mod}|\le |q|\exp(24|q|/(1-|q|))<0.004$. This contradicts the given interval for $j=E_4^3/\Delta_{\rm mod}$.

If there is an isogeny, take a generator of the rank-one geometric Hom group. Its kernel is cyclic, since a noncyclic kernel contains all the $p$-torsion for some prime $p$, which would make the map divisible by $p$. Galois acts by signs, hence the kernel is rational, even if the chosen map is not. By [Mazur–Kenku degree classification, Theorem 4.4](https://arxiv.org/pdf/1509.00528#page=8) its degree is at most 163. Complex conjugation preserves both normalized lattices, so the generator scalar $\alpha$ is real or purely imaginary.

* In the real case change the sign so $\alpha=a>0$. The inclusion $a\Lambda_1\subset\Lambda_2$ implies $a\in\mathbb Z$ and $a\lambda_1=b\lambda_2$ for a positive integer $b$, with $ab\le163$. If $a\ne b$ the larger divided by the smaller is at least $13/12$, impossible. Thus $\lambda_1=\lambda_2$.
* In the imaginary case choose $\alpha=2ia\lambda_2$ with $a$ a positive integer. Applying it to $1/2+i\lambda_1$ gives $4a\lambda_1\lambda_2=b$ with $b\equiv a\pmod2$ an integer, and degree $ab$. Now $3<b/a<3.24$, hence $a\le7$ and $b\ge3a+2$, a contradiction.

In (2), $f$ is at least 3 or at most $-4$, and $g=243f+4$. Hence $fg\ge2199$, inside the required interval. The quadratic $f\mapsto f(243f+4)$ takes distinct values at distinct integers since the sum of two distinct arguments of equal value would be $-4/243$. This proves the theorem on geometric isogenies.

## When division returns to the surface

The following criterion uses no height theorem. Write $E_{p,h}$ for the formal subgroup of (1) at depth $h\ge1$, consisting of the identity and the points with $v_p(U)\le-2h$. It is a finite-index open subgroup of $E_t(\mathbb Q_p)$. The model in the definition matters.

Suppose $P_t=[n]Q$ with $Q\in E_t(\mathbb Q)$ and $n\ge1$, necessarily odd. Then $Q$ returns to an integral point with the same $t$ **if and only if**
$$
       [2]Q\in E_{p,v_p(m)}\quad\text{for every odd }p\mid m.    \tag{3}
$$
In particular return holds if
$$
       \gcd\!\left(n,\prod_{p\mid m,\ p\ne2}
                   [E_t(\mathbb Q_p):E_{p,v_p(m)}]\right)=1 .     \tag{4}
$$
The indices are computable by local reduction and the formal filtration. For example at $p\mid m$, $p\nmid 2\cdot61r$, one has good reduction and the index is $p^{v_p(m)-1}$ times the order over $\mathbb F_p$ of $V^2=U^3+rU^2+36r^3$. For all odd primes here the displayed model is minimal by (2), since at $61\mid t$ one has $v_{61}(g)=1$.

**Proof.** The coordinates $U_Q,V_Q$ are integral. A denominator at any prime would put $Q$ in the formal subgroup at infinity, which cannot contain the integral point $P_t$. The subgroup of points with nonsingular reduction likewise shows that at every prime where $P_t$ reduces to the singular point, $Q$ does as well. This applies at three and all odd primes dividing $r$, where the singular point is $(0,0)$. In particular $3\mid U_Q,V_Q$. At an odd prime dividing $r$ the equation implies $p^2\mid V_Q$.

We need
$$
                  x'=U_Q/(6r),\qquad L=V_Q/(3mr^2)             \tag{5}
$$
to be integers. We first check two. If $t$ is odd, the reduction of $P_t$ is the singular point $(0,1)$ because $b-c$ is odd. Hence $U_Q$ is even. For $v_2(t)=2$ the reduction is singular at $(0,0)$ and $U_Q,V_Q$ are both even, which suffices. For $v_2(t)=3$ again both are even and $v_2(r)=v_2(m)=1$. The slope at $P_t$ is
$$
                    \frac{2x(9x+1)}{m(b-c)}.                 \tag{6}
$$
It is integral at two since $x$ is odd and $v_2(b-c)=1$. Thus $[2]P_t$ has integral coordinates there. If $v_2(U_Q)=1$, then $v_2(V_Q)\ge2$ by (1) and $v_2(3U_Q^2+2rU_Q)=2$. The duplication slope at $Q$ would have negative valuation, putting $[2]Q$ and hence $[2]P_t$ in the formal subgroup, impossible. Thus $4\mid U_Q$, and (1) gives $8\mid V_Q$ as needed.

This proves integrality of $x'$ and leaves just odd $p\mid m$ for $L$. For any integral solution with this $t$ one has $p^2\mid F(x)$, hence $p\nmid x(9x+1)$. Indeed $F(0)=1$ and $244-243F(x)=(1+9x)^2(1-18x)$, with no odd square dividing $244$. By (6) the double of its point belongs to $E_{p,v_p(m)}$, since its duplication slope has order at most $-v_p(m)$. This proves necessity and gives (4) by invertibility of multiplication by $n$ on the finite quotients.

Conversely (3) implies that the slope $(3U_Q^2+2rU_Q)/(2V_Q)$ has order at most $-v_p(m)$, by the duplication formula and integrality of $U_Q,r$. Its numerator has order at least $2v_p(r)$, proving integrality of $L$. Equation (1) implies $t(L^2-t^2)=4F(x')$. When $t$ is odd this forces $L$ odd. When $t$ is even, parity still needs checking. If $v_2(t)=2$, then $L$ odd would force $x'$ even, since $F(x')$ would be odd. If $v_2(t)=3$, then $L$ odd would force $v_2(F(x'))=1$, impossible. We handle the order-two case below.

When $v_2(t)=2$, the cubic in (1) has an odd simple root modulo two, lifting to $a\in\mathbb Z_2^\times$. The function $U-a$ gives the usual square-class homomorphism for the point $(a,0)$. Indeed on intersecting with a nonvertical line the product of the three values is the square of the line's ordinate at $a$, and vertical pairs contribute squares. This proves multiplicativity away from $(a,0)$ and the origin, sufficient also by taking successive multiples of a point of infinite order. As $n$ is odd, $U_Q-a$ and $U(P_t)-a$ have the same square class. They are odd units and thus agree modulo four. But $U(P_t)\equiv2\pmod4$ whereas $x'$ even would give $U_Q\equiv0\pmod4$. This proves $L\equiv t\pmod2$ in every case. Now $b',c'=(-t\pm L)/2$ are integers and solve the equation, proving (3).

## Height of every point on the varying curves

Normalize $\widehat h$ as half the limit of $4^{-k}h(U([2^k]Q))$, with $h(U(O))=0$ and $\log^+0=0$. For any rational $0<\epsilon<1/4$ and **every** nonzero $t\in\mathbb Z$, every affine $Q\in E_t(\mathbb Q)$ satisfies
$$
 \widehat h(Q)\ge (1/4-\epsilon)\log |t|
   +\tfrac12\log^+\!\left|\frac{U_Q}{m^2r^2}\right|-C_\epsilon.   \tag{7}
$$
All constants here and below are effective. The point of the surface also satisfies
$$
                  \widehat h(P_t)\le
                  \tfrac12\log\max(|t|,|x|)+C.               \tag{8}
$$

**Archimedean calculation.** Write the denominator of $U_Q$ in lowest terms as $B^2$. With $L_0=m|r|$, the height decomposition gives
$$
 \widehat h(Q)=\log L_0+\tfrac12\log^+|U_Q/L_0^2|+
             \log B-\tfrac12\sum_p\mu_p(Q)\log p+O(1).        \tag{9}
$$
For the normalization and the finite errors $\mu_p$ see [Müller and Stoll, §§3–4 and Table 1](https://arxiv.org/pdf/1509.08748#page=6), dividing their height by two. To check the uniform archimedean term, scale $U=L_0^2 X,V=L_0^3 Y$. The real equation is $Y^2=X^3+X^2/t+9(1+4/t^3)$. Its coefficients range in a compact set of smooth models after adjoining the limit at infinity. The homogeneous duplication polynomials for integral coordinates $(U,1)$ and scaled coordinates $(X,1)$ satisfy
$$
 \delta_{E_t}(L_0^2 X,Z)=L_0^6\,\operatorname{diag}(L_0^2,1)\,\delta_{\rm scaled}(X,Z).
$$
Iterate, take log maximum norm and divide by $2\cdot4^k$. The scalar factor contributes $\log L_0$ in the limit. On the scaled models the change in log maximum norm from four times the preceding log norm is bounded uniformly by compactness on the unit sphere and absence of common zeros. Bounds are computable by real polynomial inequalities, using a small interval around $1/t=0$ and the remaining finite list. This gives (9).

**Finite errors.** The errors are nonnegative. At $p=2,3$ the discriminant orders are bounded, so the errors are bounded even on nonminimal models by [Müller and Stoll, Lemma 4.3](https://arxiv.org/pdf/1509.08748#page=6). The same applies at 61 when $61\mid t$. Otherwise at odd $p\mid r$ away from three, the type is $I_0^*$ by Tate's algorithm since the auxiliary cubic has nonzero discriminant. Here $\mu_p\le1$, with equality at $P_t$ by singular reduction. At all remaining $p\ge5$ with $k=v_p(fg)>0$, the reduction is multiplicative of type $I_k$, because $p\nmid r$. Then
$$
          \mu_p\le\lfloor k^2/4\rfloor/k\le(k-1)/2 .
$$
The other primes give zero. Since $\log L_0-\tfrac12\log |r|=\tfrac12\log |t|$, the contributions from $r$ give (8) at once and leave the lower bound
$$
 \tfrac12\log|t|+\tfrac12\log^+|U_Q/L_0^2|
    -\tfrac14\log\frac{|fg|}{\operatorname{rad}(fg)}-O(1)
$$
for every affine point.

**The two moving bad factors.** Use [OpenAI effective abc](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/ABC/Effective/Main.lean) with the following coprime sum after removing a bounded common divisor and reordering signs. As in the [contact calculation](../contact-primes.md#proof-by-a-primitive-triple), $Z^{243}(244-243Z)-1$ is divisible by $(Z-1)^2$. Put $Z=-t^3/4$ to obtain
$$
           (-t^3)^{243}g-4^{244}= f^2 R(t),\qquad
           R\in\mathbb Z[t],\quad \deg R=726 .
$$
For large $|t|$ the height is $\gg |t|^{732}$ and the radical is $\ll |t|^{726}\operatorname{rad}(tfg)$. Thus $\operatorname{rad}(tfg)\gg_\epsilon |t|^{6-4\epsilon}$, taking for example the abc increment $\epsilon/183$. Since $|fg|\ll |t|^6$ and $\operatorname{rad}(t)\le|t|$, this proves (7).

## Descent and its limit

Let $X=|x|\ge1$. If $P_t=[n]Q+T$ with $T$ rational torsion and $n\ge2$, (7) and (8) imply
$$
 (2-8\epsilon)\log |t|\le \log\max(X,|t|)+O_\epsilon(1).
$$
Hence $|t|\ll_\eta X^{1/2+\eta}$ for every fixed rational $\eta>0$. In particular the two larger entries are primitive modulo torsion for large $X$ since each has magnitude at least $X$ by $|F(x)|\ge4X^3$ and the sum relation. Also (7) excludes nontrivial rational torsion when $|t|$ is sufficiently large.

For actual division $P_t=[n]Q$ take $n\ge3$ by the component at three. Even when $Q$ fails (3), $x'$ in (5) is integral. For $\epsilon=1/100$,
$$
 9\left(0.24\log |t|+\tfrac12\log^+|x'/t|\right)
                 \le\tfrac12\log\max(X,|t|)+O(1).
$$
Here $U_Q/(m^2r^2)=6x'/t$. Consequently $|t|\ll X^{25/108}$ and
$|x'|\ll X^{25/108}$, a strict decrease in the original level if (3) holds and $X$ is large. A sufficiently large least-level point therefore admits no actual division satisfying (3). If an odd prime divisor $n$ of the point does occur there, it must divide at least one index in (4) at a repeated odd prime of $t$.

## No large point admits division by three

Still assume just effective abc. Take $P_t=[3]Q$. Write
$$
 s=1/t,\qquad (\xi,\eta)=(U_Q/L_0^2,V_Q/L_0^3),\qquad C=1+4s^3.
$$
Here $L_0=m|r|$, so $\xi=6x'/t$ with $x'\in\mathbb Z$ even without (3), and $\eta^2=\xi^3+s\xi^2+9C$. Since $t=-1$ is excluded modulo three we have $1/2\le C\le 5$. We claim the tripling denominator satisfies
$$
 |\psi_3(\xi)|=|\xi^3(3\xi+4s)+36C(3\xi+s)|
          \ge |s|(1+|\xi|)^4/100 .                           \tag{10}
$$
At $\xi=0$ this holds. Otherwise $|\xi|\ge6|s|$. If $\xi>0$ both terms are positive and together exceed $2\xi^4+18|s|$. For $\xi<0$, reality gives $|\xi|^3\le(6/5)9C\le54$, so $|\xi|<4$. The first term is at most $(6/5)(1/4)(22/17)<1/2$ times the absolute value of the second. Thus the absolute sum is at least $9|s|$, proving (10).

The numerator of the tripled abscissa is a polynomial of degree nine with effectively bounded coefficients on this compact coefficient range. For example use $\xi\psi_3^2-\psi_4\psi_2$ with the usual division polynomials. The denominator is $\psi_3^2$, so (10) implies
$$
 |6x/t|\ll |t|^2(1+|\xi|),\qquad
 X\ll |t|^2\max(|t|,|x'|)\ll X^{75/108}.
$$
This bounds $X$ effectively. Only the integral first coordinate $x'$ of the division was needed. In particular the obstruction from repeated prime factors in (3) does not affect this bound.

## Primitivity on all three curves without exceptions

Assume also [OpenAI effective truncated Vojta, Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281). We show that **every sufficiently large integral solution has all three points primitive modulo torsion**. The bound is effective.

Apply [the private valuation theorem](../specialized.tex#L10-L25). The divisor $t=0$ is a rational prime divisor, since $F$ is irreducible, and its closure is a hyperplane section. Thus off an effective proper closed set one has $|t|\gg X^{3/4}$ for every slot. This excludes nontrivial division modulo torsion there by (7) and (8).

**Bounding the prime on the exceptional curves.** For bounded $t$, the fixed smooth genus-one curves in (1) have effectively bounded integral points by V. Discard these finite cases so that $E_t$ is torsion-free by (7). On each remaining exceptional curve with nonconstant $t$ one has $X\ll |t|^A$ for some effective $A\ge1$ at large $|t|$. Indeed $x$ is algebraic over $\mathbb Q(t)$, so apply the polynomial root bound to a defining relation, avoiding the finitely many zeros of its leading coefficient. Equations (7) and (8) bound the prime $n$ in any division $P_t=[n]Q$. Explicitly for large $|t|$ the lower bound is at least $(1/5)\log|t|$ and the upper bound at most $A\log|t|$. It suffices to consider primes $5\le n\le\sqrt{5A}$ by the obstructions at two and three.

**An integral curve above each remaining curve.** Work with
$$
              u=U_Q/r=6x',\qquad w=mV_Q/r.
$$
Then $u$ is integral by (5), and $w$ is integral since its square $t(u^3+u^2+9f)$ is integral. In the scaled model $Y^2=Z^3+sZ^2+9C$ the coordinates are
$$
      (Z_Q,Y_Q)=(u/t,w/t^2),\qquad
      (Z_P,Y_P)=(6x/t,3(b-c)/t).
$$
Here we use the signed ordinate scale $V/(m^3r^3)$ on both sides.

Impose $[n]Q=P_t$ in these coordinates on $tfg\ne0$. This is an algebraic condition with finite fibers since multiplication by $n$ on a smooth elliptic curve is finite. Taking the affine closure of this locus in $(x,t,b,c,u,w)$ therefore gives dimension at most one. We need only integral points on these finitely many curves, retaining all original open conditions. Apply the [curve procedure](../decidable.tex) to the full affine coordinates. Singular points, isolated cases and curves with positive log canonical degree have effective finite tests. Any unbounded family left by the procedure approaches a pole on the smooth complete normalization defined over $\mathbb Q$ or a real quadratic field. Indeed these families are polynomial progressions or Laurent polynomials in powers of a real quadratic unit. The two possible ends can be treated separately.

**The boundary kills the higher primes.** On an end with $X$ unbounded, also $|t|\to\infty$ by the polynomial root bound. We may restrict to nonconstant $t$. The bound $\max(|t|,|x'|)\ll X^{25/108}$ gives
$$
             |Z_P|\longrightarrow\infty,\qquad
             Z_Q/Z_P=x'/x\longrightarrow 0 .
$$
At the pole the scaled model has good reduction to $Y^2=Z^3+9$ in characteristic zero. The point $P_t$ specializes to the identity, so $Q$ specializes to $n$-torsion over the residue field. But the torsion subgroup over any number field of degree at most two has order dividing three. Indeed the orders over $\mathbb F_{p^2}$ at $p=5,7,13$ are $36,63,147$, respectively, and a residue degree of one also gives a subgroup of the displayed group. Apply prime-to-$p$ torsion injection at the other primes for each primary part. Thus $Q$ must also specialize to the identity. In the parameter $-Z/Y$ at the identity, multiplication by $n$ has linear term $n$ and $Z$ has leading term the inverse square. Consequently $Z_Q/Z_P\to n^2$, a contradiction.

These exclusions give an effective bound. In the two infinite types the pole orders and limits of the rational functions can be computed on each end. A violation of either power bound is effective by comparison of univariate polynomials with the known constants. Bounded $X$ on an end costs only a finite search, since each nonzero entry divides $F(x)$.

The three rank constraints describe different curves even over the algebraic closure. They still require the **same** $x$ after the three inversions of (1). Independent positive-rank tests do not impose that condition. A route to existence would have to produce the common integral lift, or a negative route would have to exclude it when all three points are primitive.

[Exact arithmetic checks](check_curves.py) cover the initial residues, reduction counts, period estimates, degree bounds, model identities, tripling and boundary reduction counts. Run `leancap-run python3 -B check_curves.py` from this directory.
