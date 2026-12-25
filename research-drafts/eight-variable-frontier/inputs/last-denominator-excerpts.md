# The Last Denominator — cited research passages

Exact excerpt from the original mathematical research notebook, §§VI–VIII. Original research date: December 23, 2026. Public excerpt release date: December 25, 2026 (UTC). Source Math snapshot `d15522e79054d496e9759653ab38c2e6ca496650`, original `papers/10-Signed-Cubic-Equations/The-Last-Denominator.md`, Git blob `dd2343d4d5bdc73c4f938a70c39e0de36a881cf3`. These paragraphs are preserved unmodified, apart from this heading and provenance line. Historical internal links may not resolve in the public package. They record research arguments and open directions, not a completed decision proof.

## VI. Put the conic back in the boundary

There is a concrete way to use the December work on heights here. It changes the sort of witness we ought to be looking for. The first step owes something to [the single-point tangent program](../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Tangent-Semistability-LogK3.md) and to [the December comparison on the product cubic](descent/December-14.md). The calculation itself takes place on the plane of directions.

Clear denominators in $Q,E$ by the **same** multiplier. Write $y=t w$ with $w$ primitive and $t\ne0$ integral. There is no common rational direction since the six points form one orbit. Thus on a solution

$$
 d=|E(w)|>0,\qquad t=-Q(w)/E(w),\qquad t\,p\cdot w\equiv1\bmod p_0.
$$

Write $W=\|w\|_\infty$. The smooth conic and cubic meet transversely. Apply [OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253) with ground field $\mathbb Q$, point degree one, $X=\mathbb P^2$, $A=\mathcal O(1)$ and reduced normal crossings divisor $D=(QE=0)$. Use primitive coordinates outside a fixed finite set $S$ containing the model exceptions. We may enlarge $S$ in advance. The canonical degree is $-3$. The divisor has degree five. At a prime of contact with the cubic, divisibility forces contact with the conic. Count that prime **once**.

**Consequence 1.** Outside an effectively specified proper closed set of directions, for each fixed rational $\epsilon>0$,

$$
 (2-\epsilon)\log W-O_\epsilon(1)
 \le \sum_{\ell\notin S,\ \ell\mid Q(w)}\log\ell
 \le \log|Q(w)|\le 2\log W+O(1).
$$

Here and in the next calculations constants depend on the section. The left hand side is the effective truncated inequality with zero discriminant term. All height normalizations on this plane can be made with the usual monomial sections. This proof uses the fixed conic in a very particular way. The cubic by itself pays exactly the canonical degree. Adding an unrelated conic pays two more degrees but generally introduces two more degrees of new primes. Adding *this* conic pays two degrees while swallowing the entire old support.

There is also a way to discharge the exceptional set on the [inert sections of Theorem 19.1](radial/inert.tex). It suffices that $E$ have no rational point. A proper closed set of directions maps under $w\mapsto -Q(w)w/E(w)$ into finitely many curves and points after taking closures. A constant image is harmless. For a geometrically integral rationally defined image curve take its smooth projective normalization and the reduced inverse image of infinity. There is at least one point there, and its image belongs to the plane cubic $E=0$ at infinity of the projective surface. If there were at most two geometric points their images would give a rational point or a conjugate pair. The joining line of a pair cuts out a rational residual point. Both are impossible. Hence $2g-2+\#D_\infty>0$.

For clarity this gives effectivity as well as Siegel finiteness on the fixed exceptional curves, using Theorem A a second time. Remove singular image points and intersections of conjugate components, finite and computable. The remaining rational points lift rationally. Spread the normalization map to the projective closure away from finitely many primes. Contact upstairs with the reduced inverse image forces contact with infinity downstairs, absent for integral affine coordinates. On the curve take the big bundle $K+D_\infty$ itself and error $1/2$. Its height is bounded off a computable finite set. A sufficiently large multiple is very ample, so bounded height in its explicit embedding is a finite search. Include the exceptional points separately. Directions of nonzero images are recovered by projectivizing. In particular on the inert sections one can either list the finitely many exceptions or absorb them into the constant. This argument needs no uniform version of Siegel in a moving family.

**Consequence 2.** Let $d_1,t_1$ be the products of primes outside $S$ dividing $d,|t|$ respectively to the first power and not dividing the other integer. Then

$$
 d_1t_1\gg_\epsilon W^{2-\epsilon},\qquad
 \frac{d}{d_1}\frac{|t|}{t_1}\ll_\epsilon W^\epsilon.
$$

Indeed for $e\ge2$ we have $e\le2(e-1)$. Charge the entire repeated part to twice the loss between $\log |Q|$ and its truncated sum, and start with a smaller error. Every prime common to the two factors is repeated. Thus the two accounts can actually be separated at subpower loss. At a simple prime in $d_1$ the direction is one of the six base points in reduction. At a simple prime in $t_1$ it is on the conic away from those six. At least one account carries $W^{1-o(1)}$ in the sense of arbitrarily small fixed exponent losses.

This is a genuine restriction. It also shows why it is so difficult to turn the result into a stopping rule. The simple primes can all be new. The equation tolerates $d$ small and $t$ almost quadratic, or $d$ almost quadratic and $t$ small. The information needed to recover the direction from a base point at a prime is very different from the information supplied by a point somewhere on a conic. Calling every prime a mark has obscured that difference.

## VII. What the entire pencil of lines remembers

This is my first attempt at doing the old arithmetic of two frames on the marked problem itself. It leads to a fairly surprising exact answer. Suppose the six base points are transverse as above. Form the integral ternary resultant in the line coordinates

$$
 R(n)=\operatorname{Res}_x(Q(x),E(x),n\cdot x).
$$

Keep the standard integral resultant with its content. Over the splitting field this is a nonzero constant times $\prod_{i=1}^6 n\cdot P_i$ for homogeneous representatives $P_i$. This follows either from the product formula or by vanishing on the six distinct hyperplanes and degree six in $n$. Normalizing the $P_i$ in one rational chart identifies the product with a norm from the sextic field of one point. No rational line meets even one of them, since it would then contain all six on a smooth conic.

[The old binary algorithm](radial/planes.tex) uses one line. Here is what happens if we retain an entire integral pencil. For primitive $w$ take a basis $a,b$ of the annihilator lattice $\Lambda_w=w^\perp\cap\mathbb Z^3$ and put

$$
 \chi(w)=\operatorname{cont}_{s,t}R(sa+tb),\qquad
 g(w)=\gcd(Q(w),E(w)).
$$

Content means the positive gcd of coefficients, preserved under an integral unimodular substitution. It is important to take coefficients. A nonzero polynomial modulo a small prime can vanish on every residue vector.

**Consequence 3.** There is a computable positive integer $D$ depending only on the two forms such that for every primitive direction

$$
                     g(w)\mid\chi(w)\mid Dg(w).
$$

At good primes the two valuations are equal, including at arbitrarily deep lifts. In particular $d\mid\chi$ is necessary, and if it holds the denominator of $Q(w)/E(w)$ divides $D$. The old congruence on the actual quotient remains to be checked.

For the first divisibility complete $w$ to a unimodular basis and put it first. The transformed linear form has first coefficient identically zero for all $s,t$. When the pure first powers of degrees two and three are also set to zero, the universal resultant vanishes identically since the first coordinate point is a common zero. Hence every coefficient after substitution belongs to the ideal generated by those two coefficients $Q(w),E(w)$. The change of basis costs only a unit.

For a local picture, pass to an unramified splitting extension at a prime of good transverse reduction and use integral primitive representatives. The product formula has a unit multiplier since the reduced resultant is a nonzero polynomial. The valuation of the content of a product adds, by reduction of primitive polynomials. At most one factor can have nonunit content, since the reductions of the six points are distinct. For that point the cost is the smaller valuation of $a\cdot P_i,b\cdot P_i$. Complete these rows with a row evaluating to one on $w$. In its unit chart the two coordinates in question measure the distance to $[w]$. The two equations $Q,E$ have invertible Jacobian at the point, so they measure the very same minimum valuation. Indeed Taylor expansion has an invertible linear part and a remainder in the square of the maximal ideal of the displacement. This also explains why a prime-support test loses information.

For a global certificate including every exceptional prime, take the coefficients $F_\alpha(w)$ of $R(w\times u)$ in the dummy variables $u$. The cross product with a primitive vector maps $\mathbb Z^3$ onto $\Lambda_w$ by Smith form, so their content is $\chi$. Over characteristic zero their projective base scheme consists of exactly the six reduced points. Away from those points each factor is a nonzero polynomial in $u$. At $P_i$ the differential in the direction $z$ is a nonzero constant times

$$
 ((z\times u)\cdot P_i)\prod_{j\ne i}((P_i\times u)\cdot P_j).
$$

Its kernel is precisely the radial line. Thus the coefficient differentials generate the cotangent space and Nakayama gives the reduced ideal locally. Saturating the homogeneous ideal now puts $Q,E$ in the saturation over $\mathbb Q$. For each coordinate $j$ express $w_j^NQ,w_j^NE$ as combinations of the coefficients over $\mathbb Q$ for sufficiently large $N$. Searching in increasing degree by linear algebra terminates. Clear a common denominator $D$. At every prime some $w_j$ is a unit, proving the second divisibility. This proof also gives a mechanical way to pay for bad primes without trusting a moduli argument in bad characteristic.

For a small check take [the all-three-planes-miss example](radial/planes.tex) with

$$
 Q=x^2+y^2+z^2,\qquad
 E=-3x^3-17y^3-5z^3-xy^2-xz^2-yz^2-15xyz.
$$

For $w=(1,1,-1)$ use $n=(s+t,-s,t)$. Up to common sign the coefficients in decreasing powers of $s$ are

$$
 339,\ 2178,\ 7029,\ 13764,\ 16542,\ 11694,\ 4617.
$$

Their content is three. Here $Q=3,E=-3$ and the height row gives $15\equiv1\bmod7$. Changing the last coordinate to two preserves the first digit at three, but now $Q=6,E=-99$ and the content is still three. At $(1,-2,2)$ the two values are $9,153$ and the content is nine. The pencil detects the difference between merely meeting the six-point scheme and remaining on it to the required depth.

### Buying one binary decision

Now suppose we are supplied only a divisor $D_0$ of $d$ supported at good primes, and the base point selected at each of its prime powers by a possible witness. This datum makes sense without the witness. At a good prime a rational residue point of the six-point scheme has a unique projective lift by transversality. A primitive solution to both congruences lies on one of these projective lines modulo the prime power. There are at most $6^{\omega(D_0)}$ choices. Patch a primitive representative $P$ modulo $D_0$ for one choice.

The lattice of rows $n$ with $n\cdot P=0\bmod D_0$ has index $D_0$. Among the triples with coordinates from zero through $\lfloor D_0^{1/3}\rfloor$ two have the same reading. Their difference gives a nonzero row of sup norm at most $D_0^{1/3}$. For a prospective witness in this class of height at most $W$,

$$
             D_0\mid n\cdot w,\qquad |n\cdot w|\le3WD_0^{1/3}.
$$

Consequently **if $3W<D_0^{2/3}$ one binary plane suffices per label**. Divide the row by its content after proving exact vanishing. Run the binary procedure on the entire rational plane. Its Thue and reducible branches terminate without any height promise on points in that plane. The bounded-height hypothesis was spent on selecting the plane. It is gone at the decision stage. A refinement is to use the shortest row actually found instead of the cube bound, so the test is $3W\|n\|_\infty<D_0$.

Combine this with §VI. If a large witness has $|t|\le W^{1/2-\eta}$ for fixed $\eta>0$, the simple good part $d_1$ alone eventually beats the threshold. That gives a precise use for a collection of labels recovered with some errors. One may discard a product of size $W^{\eta/2}$ and still succeed, choosing the exponent loss small enough. If a procedure supplied a finite list of such labelled products catching at least one least witness whenever it exists in this regime, we would have a stopping theorem for that regime. Neither $W$ nor the labels have been supplied by the height inequality. Enumerating all integers as candidate divisors indefinitely would just be a new positive search.

### How short can the rescuing plane be?

A useful reverse test uses Theorem A on the flag variety $Y=\{([w],[n]):n\cdot w=0\}$ in $\mathbb P^2\times\mathbb P^{2*}$. It is a smooth $\mathbb P^1$-bundle over the first factor. Denote the pullbacks of hyperplanes by $H,N$. Adjunction gives $K_Y=-2H-2N$. The pullback of the reduced boundary of §VI has normal crossings by smoothness of the projection. Use $H+N$ for the ample error height. At a solution the truncated contact still costs at most $2h(w)+O(1)$, so off an effectively given proper closed subset

$$
 3h(w)-2h(n)\le 2h(w)+\epsilon(h(w)+h(n))+O_\epsilon(1).
$$

Thus an annihilating row shorter than $W^{1/2-\eta}$, for fixed $0<\eta<1/2$ and large $W$, forces a point on a fixed exceptional locus of flags. Take $\epsilon$ so $(1-\epsilon)/(2+\epsilon)>1/2-\eta$. This is the natural exponent. Pigeonholing the integer values of $n\cdot w$ on a cube of side a sufficiently large constant times $\sqrt W$ always supplies an annihilator of that order.

Here is an important difference from the plane argument. The components whose projection is proper are handled on inert sections as before. A surface component dominating the plane is generically finite over it and may contain the chosen short line for every direction we care about. Its rational lifts are a new problem. A finite fibre over each direction still leaves infinitely many candidate directions. This is exactly the kind of finite correspondence that appeared in the older comparison of bases. It would be a serious mistake to describe the last display as unconditional semistability of every annihilator lattice.

## VIII. The short row cannot be a rational formula

I had intended to leave the horizontal components as the next question. There is more to be said. The integer six gives a useful numerical margin.

**Consequence 4.** Assume the six-point orbit, transversality and $E(\mathbb Q)=\varnothing$, where here $E$ denotes the plane curve. Let $\nu:\mathbb P^2\dashrightarrow\mathbb P^2$ be any fixed nonconstant rational map over $\mathbb Q$. At the primitive directions of our integral witnesses where it is defined,

$$
 h(\nu(w))\ \ge\ (l-2\lfloor l/3\rfloor-\epsilon)h(w)-O_{\epsilon,\nu}(1)
 \ \ge\ (1-\epsilon)h(w)-O_{\epsilon,\nu}(1),
$$

where $l$ is the common degree of a relatively prime homogeneous presentation. This uses Theorem A. In particular a rational section of the flag projection cannot explain infinitely many short rows. A constant row confines the directions to a line, which we already know how to treat.

Here are the details, including the places at which a blowup can cost a full height. Use ordinary logarithmic heights, $h=\log W$. Blow up the six intersections, obtaining $X$ with sum of exceptional curves $A_0$, and take the reduced total transform $D_X$ of $Q+E$ (in this paragraph the plus sign denotes union of divisors). If $\pi$ is the map to the plane, then

$$
 K_X+D_X=\pi^*(2H).
$$

At a double crossing the canonical class gains one exceptional divisor and the reduced transform loses one. In contrast, blowing up a point on just one component and including its exceptional divisor gains **one** in the log canonical class. Blowing up a point off the boundary and leaving its exceptional divisor out also gains one.

We need the following height bookkeeping.

* The height of $A_0$ at a lifted direction is at most $2h+O(1)$ because $\pi^*Q$ contains $A_0$ and the remainder is effective. Points under discussion avoid the whole boundary.
* On $X$ proximity to any fixed finite collection of points **away from double crossings**, measured by the height of the exceptional divisor of their blowup, is at most $\epsilon h+O_\epsilon(1)$ for the witnesses, excluding finitely many. Take the union of conjugates and use the preceding log canonical calculation on that blowup. The boundary used there is the reduced inverse image of the original boundary. Outside a fixed set of primes, contact therefore still costs at most $\log\operatorname{rad}|Q(w)|\le2h+O(1)$. Use the pullback of $H$ as the big error bundle. The exceptional set of Theorem A projects to a proper closed set because this is a birational surface map. Apply the exceptional-curve argument of §VI. We omit points where the lift itself is undefined, a finite set of base directions.
* The same small bound holds at the double crossings, for a different reason. At infinity and at any fixed finite list of places even the proximity to the **whole pullback of the conic** is small. Indeed with standard local metrics its total height is $2h+O(1)$ and the other finite places already contribute $(2-\epsilon)h-O(1)$ by §VI. Every crossing lies over the conic. At a remaining good prime write $a=v_\ell(Q(w)), b=v_\ell(E(w))$, so $0\le b\le a$. In the blowup the exceptional order is $\min(a,b)$ and the strict orders are $a-\min(a,b), b-\min(a,b)$. This follows directly in the two charts of the ideal $(Q,E)$. Contact with a double crossing costs at most the smaller of the two orders there. It is zero for $a\le1$ and otherwise at most $a$. The total for $a\ge2$ is $O(\epsilon h)+O_\epsilon(1)$ by §VI. Use smaller errors as necessary. This argument is why it was worth retaining the multiplicities of the two separate readings.

Now write $\nu$ by forms $F_0,F_1,F_2$ of degree $l$ with no common factor. Their minimum vanishing order at each of the six points is the same integer $m$ by Galois transitivity. At least one form does not contain the conic. Restrict it to the smooth conic to obtain $6m\le2l$. After removing $m A_0$ the transformed linear system has no fixed curve, hence only finitely many base points on $X$. Its base ideal contains a fixed power of the ideal of the reduced base points, by Noetherianity. This controls even infinitely near base points. More explicitly, on a common resolution on which the base ideal and the reduced point ideal become invertible, the effective divisor for the first is bounded by that same multiple of the divisor for the second. The latter measures precisely the blowup heights just bounded. Subtracting the fixed part and this remaining base cost from $lh$ gives the displayed inequality. Equivalently one can calculate the loss as the sum of the local logarithms of the common vanishing of the three transformed sections. The local ideal containment gives the same bound up to bounded metric and model constants. This proves the claim.

Consequently after discarding finitely many witnesses, any failure of the square-root lower bound by a fixed power must lift to one of finitely many generically finite covers of **degree at least two**. To see this, decompose the exceptional locus in §VII and discard the lower-dimensional images. A geometric component carrying a dense set of rational flags descends, since otherwise its intersection with a distinct conjugate has smaller dimension. A degree-one component is the graph of a rational map on an open, and its omitted part again has lower-dimensional image. Apply the claim. The conclusion concerns a fixed power saving, not logarithmic improvements.

There is another easy deletion. Suppose a remaining surface is a smooth divisor of class $aH+bN$ on the flag variety with $b\ge2$, and its inverse image of the boundary is reduced with geometric normal crossings. Here $a\ge0$ by restricting to a general fibre of the other projection. Adjunction *on the surface* gives

$$
 K_{\rm surface}+D_{\rm surface}=(3+a)H+(b-2)N.
$$

Take $H$ as the big error bundle by generic finiteness. Already the first coefficient beats the two available degrees of contact. Theorem A leaves only a proper closed subset, whose image is again proper. This argument survives on a resolution whenever the log canonical class minus $(2+\delta)H$ has an effective representative up to rational linear equivalence for some $\delta>0$ and the chosen reduced boundary maps into the original one. Remove the support of the effective representative. The delicate cases are singular covers, boundary ramification and contractions. Adjunction on a singular equation without computing these corrections would give a spurious victory.

This is a useful place to stop and take stock of the little experiment. We asked a question about recovering a binary plane from many local labels. The answer led to a norm on a second frame, a two-scale divisibility test, and now to the geometry of certain finite covers of the plane. We have considerably narrowed the possible origin of an *unusually cheap* plane. We have no reason yet that a least point should come with such a plane. The ordinary price $\sqrt W$ is still affordable to a hypothetical solution of any height. There is no contradiction in a world where every large witness has a beautifully balanced annihilator lattice.

