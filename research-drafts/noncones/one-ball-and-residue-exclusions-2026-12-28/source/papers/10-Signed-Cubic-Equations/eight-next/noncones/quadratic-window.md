# Which quadratic variations destroy a single modulus in eight variables?

**Jason Gray and Nick Etz · Eidetic Arithmetic**

28 December 2026. Research manuscript with OpenAI Codex assistance. This uses the [three grades of an anisotropic cubic](transfer.md#the-radical-in-the-cubic-quotient), the [octonary Hasse theorem](../cones.md#theorem-2) and the [coefficient test at nine](../../gram/nonary-modulus.md#a-terminating-test-on-the-space-of-coefficients).

[The full image theorem](one-ball.md#at-most-one-missing-ball-per-prime) computes the entire missing set of rational values and the one excluded coset of linear and constant coefficients per anisotropic prime. [Lean and finite checks](one-ball.md#exact-checks) cover the residue calculation and order inequalities.

## The classification

Fix an integral homogeneous cubic $C$ in eight variables with zero translation radical and geometric projective singular locus of dimension at most two. In particular $C$ may be any projectively smooth top. Consider
$$
                 F(x)=C(x)+Q(x)+L(x)+c                              \tag{1}
$$
with $Q$ in an integral affine lattice of quadratic forms $\mathcal A=Q_0+\sum_i\mathbb Z Q_i$, and arbitrary integral linear $L$ and constant $c$. A **single modulus** means a computable $M>0$, independent of the parameters in (1), such that existence modulo $M$ is equivalent to existence in $\mathbb Z_p^8$ for every prime $p$ simultaneously. This is a question about integral local points. We give some global consequences below.

**Theorem 1.** The existence of a single modulus is decidable by finite linear algebra at the finitely many primes where $C$ is anisotropic. At each such prime the failure criterion is the conjunction of two tests.

1. The $p$-adic closure of $\mathcal A$ contains $D_z C$ for some $z\in\mathbb Z_p^8$.
2. The directions of variation, enlarged by all first polars of $C$, see the missing coefficient in one binary grade, in the precise sense of (4) below.

Failure at any one prime defeats even an arbitrary fixed modulus used only to distinguish **integral yes instances** from **instances without a rational point over that completion**. The two instances may have identical cubic, quadratic and linear parts and differ only in their constants.

**Consequences.**

* Fix $C$ and **any one quadratic part**. One modulus works for all affine terms. The same holds under arbitrary variation by polars. In particular, when the quadratic part is zero, all the affine perturbations of a locally anisotropic $C$ already have a rational point over that completion.
* With **every** quadratic allowed, a single modulus exists exactly when $C$ has a nonzero rational zero. Thus for every rationally anisotropic top in the theorem, the [one example at eight](../../gram/nonary-modulus.md#sharp-failure-of-a-fixed-modulus-at-eight) occurs in its own coefficient family.
* Even for a rationally anisotropic top one can compute a rational hyperplane of quadratic parts, of dimension **27 out of 28**, for which one modulus works. On the other hand there is a single product of two integral linear forms whose integer multiples already destroy uniformity. At an odd obstructing prime one square can be chosen.


## The missing coefficient

Let $K$ be a finite extension of $\mathbb Q_p$ with uniformizer $\pi$, normalized valuation $v$ and residue field $k$. Suppose $C$ is anisotropic over $K$. No smoothness assumption is needed in this section. Use $h(x)=v(C(x))/3$ with $h(0)=\infty$. By the [valuation and coefficient lemma](transfer.md#the-radical-in-the-cubic-quotient) there is a basis of weights $\sigma_i\in\{0,1/3,2/3\}$ such that
$$
       h(x)=\min_i\{v(x_i)+\sigma_i\},\qquad
       v([x^\alpha] C)\ge\sum_i\alpha_i\sigma_i .                     \tag{2}
$$
We recall the two points that matter in small characteristic. Ultrametricity follows on two independent vectors from the common root valuation of their irreducible binary cubic. The coefficient bound follows after quadratic towers of arbitrarily large ramification and residue degrees. Anisotropy persists by the conjugate chord. Scale the basis to weights just above zero, interpolate in the enlarged residue field, and let the gaps tend to zero. Thus (2) controls actual coefficients even at two and three.

In each block of common weight $\gamma$, the pure part divided by $\pi^{3\gamma}$ reduces to an anisotropic cubic $f_\gamma$. The dimensions are $3,3,2$ in some order. Write $\beta$ for the weight with just two slots and $f=f_\beta$. Each ternary block is a cubic field norm up to scalar, and $f$ is a restriction of such a norm to a plane. Indeed anisotropic ternary cubics over finite fields split into three independent conjugate lines, and an irreducible binary cubic factors using one root of degree three. Each pair of factors of the binary cubic is independent.

For the ternary norm $N$ extending $f$, the map
$$
         k^3\longrightarrow \operatorname{Sym}^2((k^2)^*),
              \qquad z\longmapsto (D_z N)|_{k^2}                     \tag{3}
$$
is an isomorphism. Over the splitting field the three products of two distinct linear factors on the plane are independent. Evaluate any dependence at a zero of each of the three factors. In particular $\{D_z f:z\in k^2\}$ is a plane in the three-dimensional space on the right. Write $J$ for the one-dimensional quotient. This argument concerns polynomials and uses no division by a factorial.

Let $\mathcal B$ be the lattice of quadratic forms $B$ in the basis (2) satisfying
$$
                  v([x_i x_j] B)\ge\beta+\sigma_i+\sigma_j .
$$
Let $\rho:\mathcal B\to J$ restrict to the binary block, divide by $\pi^{3\beta}$, reduce and take the class. Write $\mathcal P=\{D_zC:z\in K^8\}$. In Theorem 1 take $K=\mathbb Q_p$, $W=\sum_i K Q_i$. The second test is
$$
                        \rho((W+\mathcal P)\cap\mathcal B)\ne0 .       \tag{4}
$$
All these tests are effective. Over $\mathbb Q_p$ we can search for a rational basis satisfying the coefficient inequalities and the block anisotropy tests. These are open conditions at a working basis, and they certify (2), since the lowest coordinates at a vector are all in one grade. For lattices and subspaces use elimination over the valuation ring with rational coefficients.

**Lemma.** $\rho(\mathcal P\cap\mathcal B)=0$.

Indeed if $D_z C\in\mathcal B$ and $h(z)=m+\gamma<\beta$ with $m\in\mathbb Z$, restrict to the block of weight $\gamma$. At order $m+3\gamma$ the polar reduces to a nonzero derivative of $f_\gamma$. Other grades contribute strictly higher order by (2). The derivative is nonzero by (3) in the binary case and by the same independence on the ternary norm in the other cases. This contradicts the defining bound for $\mathcal B$. Thus $h(z)\ge\beta$. In weight $\beta$ the reduction is now either zero or a derivative of $f$, proving the lemma.


## Exactly which quadratics admit an anisotropic extension?

**Theorem 2.** Over $K$, for a specified quadratic $Q$ there exist $L,c$ for which
$$
                 G(x,t)=C(x)+t Q(x)+t^2 L(x)+c t^3                  \tag{5}
$$
is anisotropic if and only if
$$
           B=a Q+D_z C\in\mathcal B,\qquad \rho(B)\ne0               \tag{6}
$$
for some $a\in K^\times$, $z\in K^8$. Thus the set of possible $Q$ is determined by its direction modulo the space of polars. The theorem holds for singular $C$ too, provided it is anisotropic.

For necessity, the height from $G$ induces exactly the height from $C$ on $t=0$. The graded pieces there inject into the graded pieces of the full space, by the definition using the same height filtration. All three full pieces have dimension three. Complete the chosen basis with one lift $(z,a)$ of the missing direction in weight $\beta$. This is a basis satisfying (2) in nine variables, since the leading residues are independent within each grade. The coefficient of $s$ in $G(x+sz,as)$ is $B$. The bound follows from (2), and (3) applied to the ternary reduction gives its nonzero class.

Conversely prescribe the pure cubic and the linear-in-$s$ terms of
$$
                       G'(x,s)=G(x+sz,as)
$$
as $C$ and $B$. In weight $\beta$, extend $f$ to the ternary norm just used. Its derivative along the new direction can be made equal to the entire required binary quadratic residue of $B$ by (3), since a nonzero class precisely means the chosen direction is outside the binary plane. Choose the $s^2,s^3$ terms on this block to lift the remaining terms of the norm times $\pi^{3\beta}$. Use zero for the other new coefficients. All monomial bounds hold and the three reduced cubics are anisotropic. At any nonzero vector the terms of least possible order come from its one lowest block and do not cancel. Hence $G'$ is anisotropic. Undo the change of basis. The first two coefficients are $C,Q$ as required.

In fact each anisotropic extension has a complete description of its value orders. In the coordinates above,
$$
             v(G(x,1))=\min\{v(C(x-z/a)),\,3\beta-3v(a)\}.            \tag{7}
$$
This follows by writing $(x,1)=(x-z/a,0)+a^{-1}(z,a)$ in the adapted basis. Even when the two orders coincide the missing grade prevents cancellation. In particular the maximum valuation is attained on an entire translate of a valuation lattice.

The proof permits a direct test for one direction. Project $\mathcal B$ to the quotient by $\mathcal P$. The residue map descends there by the lemma. If the image of $Q$ is nonzero, rescale it to a primitive element of this quotient lattice. Only its reduction can decide (6), since further multiplication by a uniformizer kills the residue. If the image is zero, no anisotropic extension is possible.


## The extra precision is determined before the affine terms arrive

For fixed $C$ as in Theorem 1, over $\mathbb Q_p$ there is a computable $A_p\ge0$, zero at all sufficiently large primes, such that **for every integral lower part** we have
$$
 \begin{aligned}
 \exists x\in\mathbb Z_p^8\ F(x)=0\quad\Longleftrightarrow\quad&
      \exists x\bmod p^{A_p}\ F(x)\equiv0\bmod p^{A_p}\\
      &\text{and }G\text{ has a nonzero }\mathbb Q_p\text{-zero}.
 \end{aligned}                                                       \tag{8}
$$
The homogeneous condition is automatic at all primes where $C$ has a nonzero zero.

Here is the terminating proof. Absolute irreducibility of $C$ follows from the singular dimension bound, since two factors would meet in at least dimension five. The [uniform good-prime argument](../../gram/nonary-modulus.md#a-terminating-test-on-the-space-of-coefficients) therefore applies. At each remaining prime consider an integral zero with no smooth integral zero anywhere in that lattice. After translation we have $F=B_2+C$ for a quadratic form $B_2$. If it is nonzero, then $v(B_2(w))<v(C(w))$ whenever $w$ is integral and both values are nonzero. Otherwise the other root on this line would be integral and simple. Thus every zero of $B_2$ over $\mathbb Q_p$ is a zero of $C$, by continuity and rescaling. Isotropy of the nondegenerate quotient would force a factor of $C$ by density, including a linear factor in the split binary case. An anisotropic quotient has dimension at most four. Its radical in the original space consequently has dimension at least four. Every integral point of the radical is a singular zero of $F$ by hypothesis, so $\nabla C$ vanishes along the radical. This would give singular dimension at least three projectively.

Hence $B_2=0$ at each zero. By injectivity of the polar map there is just one zero and $F=C(x-z)$ with $z$ integral. Also $C$ is locally anisotropic, since any nonzero zero could be scaled to give another integral zero. At precision $a\ge1$ use [the same finite tree](../../gram/nonary-modulus.md#a-terminating-test-on-the-space-of-coefficients). Each coefficient class is settled by no root modulo $p^a$, a root lifting by a derivative of order less than $a/2$, or a translate modulo $p^a$ with no primitive zero of $C$ modulo $p^{a+1}$. The preceding dichotomy and compactness give a common terminating depth. For the last type assume the homogeneous condition in (8), and take a primitive zero $(v,t)$ of $G$. If $p\mid t$, $v-tz$ is primitive and $C(v-tz)\equiv0\bmod p^{a+1}$, because every lower perturbation in the homogenization has a factor $p^a t$. Hence $t$ is a unit and $v/t$ gives the required integral point. This proves (8).

At an anisotropic prime with $Q$ admitting (6), let $m_p$ be the valuation of its nonzero class in the quotient lattice above, so $\pi^{-m_p}\bar Q$ is primitive. In (6) the class of $B$ must be primitive, hence $v(a)=-m_p$. Equation (7) shows that **every** anisotropic extension for this $Q$ has the same maximum value order
$$
                              3m_p+3\beta .
$$
Thus the first condition in (8) by itself is sufficient and necessary if we increase its exponent to
$$
                        \max(A_p,3m_p+3\beta+1).                      \tag{9}
$$
There is no increase when (6) fails. This gives a modulus using $C,Q$ alone, uniform over $L,c$.


## Proof of the classification and sharpness

If test 1 fails, the third class of the finite tree in (8) is absent at sufficiently fine depth among permitted quadratics, by compactness. Compute this depth by the corresponding linear congruences. If test 1 holds and (4) fails, every permitted quadratic belongs to $W+\mathcal P$ over $\mathbb Q_p$, and Theorem 2 makes the homogeneous condition automatic. Taking the product of the resulting prime powers proves sufficiency for a uniform modulus when there is no failing prime.

Conversely suppose both tests hold. Choose $Q_*\in W$ admitting (6) and rescale so that its class is primitive. Let $G_*$ be an anisotropic extension supplied by Theorem 2, and choose $z\in\mathbb Z_p^8$ with $D_z C$ in the allowed closure. For large integers $m$ consider
$$
                         F_m(x)=G_*(x+z,p^m).
$$
Its coefficients are integral locally. The quadratic part $D_z C+p^m Q_*$ is permitted in the closure, since the full lattice of directions contains arbitrarily small multiples of each fixed direction. The maximum value order is $3m+3\beta$ and is attained in $\mathbb Z_p^8$ by (7), since its centre is $-z$ plus $p^m$ times a fixed vector. In particular the depth in (9) is sharp on these examples. We can realize the same maximum with **ordinary integral coefficients** by approximating the allowed quadratic and the other coefficients modulo $p^{3m+3\beta+1}$, using the given integral lattice.

Given any proposed modulus $M$, take $3m+3\beta\ge v_p(M)$. Choose an ordinary integer vector $b$ near the maximizing centre. Preserve the indicated coefficient precision at $p$ and arrange $F(b)=0$ modulo the prime-to-$p$ part of $M$ by choosing the constant by CRT. We may approximate at $p$ still more closely to preserve anisotropy of the homogenization, an open condition by compactness of primitive vectors. We have an equation without even a $\mathbb Q_p$-point and with $M\mid F(b)$. Subtract $F(b)$ from the constant to obtain a coefficientwise congruent equation with an integer point. This proves necessity in Theorem 1.

For all quadratic parts together the second test always passes at an anisotropic prime. Thus the obstruction is exactly local anisotropy at some prime, equivalent here to rational anisotropy by [the octonary Hasse theorem](../cones.md#theorem-2). At a single prime it suffices to pick a single monomial on the binary grade with nonzero class in $J$, multiplying by $\pi^{3\beta}$. Such monomials span all binary quadratics. At odd primes squares span them too. Approximate the two linear factors by rational ones preserving the test, then clear denominators, which does not change their product direction.

For the hyperplane assertion, at each anisotropic prime take a primitive linear functional on the quotient lattice reducing to the nonzero map to $J$ after identifying $J$ with the residue field. By weak approximation in the rational dual of the quotient by the polars, there is one rational functional with all these reductions. Its pulled-back kernel has dimension 27, contains the polars, and fails (4) everywhere it matters. Every integral quadratic in that hyperplane is allowed. No full-dimensional lattice of directions can have the same property through zero in the anisotropic case.


## Normalizing the remaining integral problem without a seed

There is a stronger uniformity if we are allowed to change the lattice by an explicitly forced residue class. It applies to **every top left by the eight-variable cuts** of [the large singular locus argument](large-singular.md#algorithms-and-the-remaining-octonary-case).

**Theorem 3.** Compute from $C$ a fixed positive integer $M_0$ and a finite set of allowed residue classes of lower coefficients modulo $M_0$. For any integral lower part one can either settle the integer question, or transform the equation by
$$
                F'(X)=D^{-3}F(b+D X),\qquad D\ge1,\ b\in\mathbb Z^8,   \tag{10}
$$
with the following properties.

* $F'$ is integral with the **same** top $C$. The substitution gives a bijection of all integral answers. For the primes dividing $D$ it also retains every integral local answer.
* The coefficients of $F'$ are in the fixed allowed classes. At every prime it has a smooth integral local point. At $p\mid M_0$ there is one certified by a root modulo $p^{v_p(M_0)}$ with some derivative of valuation strictly less than $v_p(M_0)/2$. At all other primes there is a smooth residual point.
* The centre determined by the quadratic part, in the sense of the next paragraph, can be put in a fixed bounded rational grid. All primes of $D$ belong to the anisotropic list of $C$.

Choose a rational linear left inverse to $z\mapsto-D_z C$. Apply it to $Q$ to obtain $\tau$, and write
$$
                   F(\tau+Y)=C(Y)+R_2(Y)+R_1(Y)+R_0 .
$$
Here the subscript denotes homogeneous degree. Under (10) the centre becomes $(\tau-b)/D$ and $R_i$ becomes $D^{i-3}R_i$. If all three vanish, use the [translated-cone decision](../cones.md#theorem-2). At any remaining input and each anisotropic prime where $\tau$ is integral put
$$
 m_p'=\min_{0\le i\le2}\left\lfloor\frac{v_p(R_i)}{3-i}\right\rfloor,\qquad
 a_p=\max_{v\in\mathbb Z_p^8\ {\rm primitive}} v_p(C(v)).
$$
The valuation of a polynomial is the minimum on coefficients, infinity for zero. These $m_p'$ are nonnegative and finite. Compute $a_p$ by exhausting primitive residue classes until none vanishes.


Every integral local solution lies in
$$
                     \tau+p^{d_p}\mathbb Z_p^8,\qquad
                     d_p=\max(0,m_p'-a_p).
$$
Indeed at $Y=p^e v$ with $v$ primitive and $e<m_p'-a_p$, the leading value has order at most $3e+a_p$, strictly smaller than every $(3-i)m_p'+ie$. Cancellation is impossible.

Take $D=\prod p^{d_p}$ and choose $b\equiv\tau\bmod p^{d_p}$ simultaneously. These choices guarantee integrality of (10) at the primes of $D$ by expanding at $\tau$. The residue requirement was forced, proving the bijection. At each anisotropic prime the transformed centre is either nonintegral, or the transformed $m_p'$ is at most $a_p$. Neither alternative changes on translating by an integer. Choose the representative of $b$ modulo $D$ so that every real coordinate of the transformed centre lies in $[0,1)$. Its denominator divides the fixed denominator of the left inverse by integrality of the new coefficients. This gives the asserted finite grid.

For each prime in the finite exceptional list of (8), use the entire compact set of integral lower coefficients, except that at anisotropic primes require the disjunction just obtained. It is clopen, recognizable at a computable finite residue depth since the centre map has fixed denominators and only bounded valuation comparisons occur. This set contains no polynomial with an integral zero but no smooth integral zero. Indeed the only such polynomial in the proof of (8) was a translate by an integral centre at an anisotropic prime, for which all three centred coefficients vanish. The tree therefore terminates with just the first two tests. Use the product of these prime powers for $M_0$ and discard all classes failing a test. This proves Theorem 3, including the stated rejection procedure before returning (10).

In particular a seven-variable oracle reduction may focus on this normalized family. The geometric restrictions in [the residual oracle](large-singular.md#what-a-failed-reduction-would-force-over-the-common-cut) are unchanged, since (10) is an invertible affine change over $\mathbb Q$. This removes arbitrarily deep local concentration caused by the approach to an anisotropic vertex. It gives no bound on the height of a first global integral point.
