# Four prime poles on the same rational cubic surface

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

## An integral comparison

Write $S$ for a smooth cubic surface over $\mathbb Q$ defined by the homogenization of an integral ternary cubic $f$, and $D$ for a smooth section by the plane at infinity. Call a rational affine point a prime pole if its least common denominator is a prime. At a prime of good reduction of the pair use the given integral coordinates.

**Theorem 1.** Suppose that $S$ has a prime pole $P$ of sufficiently large denominator $p$ at which the pair has good reduction and the reduction of $P$ is on no geometric line in the surface. Then for every finite set of primes $T$ the rational affine points integral at $T$ are Zariski dense in $S$. The size threshold on $p$ is absolute.

In particular, suppose there are four affinely independent marks with distinct prime denominators, one of them this $P$. For any modulus $m$ there are arbitrarily large positive integers $d\equiv1\bmod m$ such that
$$
                 g(Y)=d^3 f(Y/d)
$$
has an integral zero. We may take $d$ prime to all the marked denominators and to any further finite list of primes. Thus $g\equiv f\bmod m$ with exactly the same top form. The projective isomorphism $[Y:z]\mapsto[dY:z]$ from the original pair to the new one fixes the boundary pointwise and transports the four ordered marks with **each exact denominator preserved**. It is an integral isomorphism over $\mathbb Z[1/d]$. One can make the supports of the successive changes pairwise disjoint.

Indeed take $T$ to contain all the stated primes including those dividing $m$. Use any multiple $d$ of the denominator of a point supplied by the theorem satisfying the stated congruences, by CRT. The scaled point is integral. The same argument with larger $T$ works at the next step. This conclusion keeps the rational marked pair fixed up to isomorphism. The [earlier interpolation theorem](../../papers/10-Signed-Cubic-Equations/radial/surfaces.tex#L377-L433) keeps the four coordinate triples literally fixed while varying the pair.

## Two third intersections

For a point $A$ off the 27 lines let $C_A$ denote its tangent section, and $\tau_A(B)$ the third intersection on the line $AB$, counted with multiplicities. The plane cubic $C_A$ is geometrically integral. Indeed a reducible singular plane cubic has a line through its singular point, including the case that the point lies on a singular residual conic. Projection from $A$ parametrizes $C_A$ by tangent directions, with the inverse regular off $A$. The map $\tau_A$ is regular away from $A$ and contracts $C_A$ to $A$. Off $C_A$ it is a birational involution. These statements follow by factoring out the known roots of the restricted binary cubic.

**Proof of Theorem 1.** Start over the residue field. Choose $Q\in C_P$ different from $P$ and off all lines, then $R\in C_Q$ off all lines and outside the tangent plane at $P$. The tangent planes at $Q$ and $P$ are distinct since their common cubic would have two singular points. The choices exclude only boundedly many parameters by Bézout. Let $B(t)$ parametrize $C_P$ and consider
$$
                  \Psi_R(t)=\tau_P(\tau_R(B(t))).
$$
At $B(t)=Q$ the inner map gives $Q$ since $R$ lies in its tangent plane. The outer one gives $P$. In particular the composition is defined at that parameter.

For general $B$ on $C_P$ the inner image leaves the plane of $C_P$. The line through $B,R$ meets the plane only at $B$, and cannot be tangent at $B$ generically. Indeed the polar quadric $dF_B(R)=0$ of the homogeneous equation $F$ does not even contain $P$, as $R\notin T_P S$. Nor is $C_P$ contained in $C_R$, so the inner image is a curve. The outer image is therefore nonconstant. It cannot lie in the smooth genus-one boundary by Lüroth's theorem. Its coordinate forms in the parameter have bounded degree (at most $3\cdot2\cdot2$ before removing common factors). For sufficiently large $p$ there is a rational residue parameter where both operations are defined and the output is affine.

Lift $Q,R$ successively by lifting their direction parameters to $\mathbb Q$. Use the tangent planes over $\mathbb Z_p$, in bases reducing to the chosen bases. The good open conditions lift, including line avoidance by properness of the line incidence. At $p$ prescribe the parameter giving affine reduction. At every other place in $T$ approximate the parameter of $Q$, as $P$ is integral there. Weak approximation on the parameter line gives a dense set on the resulting image curve.

For density on the surface, fix the lift of $Q$ and vary the lift of $R$ on $C_Q$. The curves $\tau_R(C_P)$ cannot belong to a finite list. Each contains $R$ since $C_P$ meets the plane $T_R S$ away from $R$ and such a point maps to $R$. But none is $C_Q$. Indeed $R$ belongs to $T_Q S$, and a general $B$ of $C_P$ lies outside that plane and outside $C_R$. Thus the third point on $RB$ is outside that plane as well. Finitely many such curves could not contain infinitely many $R$ on $C_Q$. The final birational involution is defined generically on all these curves and preserves density. This proves Theorem 1.

## Arranging the first pole in the octonary reduction

**Theorem 2.** All conclusions for the four marked points in [Moving smooth affine cubic surfaces](../../papers/10-Signed-Cubic-Equations/radial/surfaces.tex#L8-L39) hold with the extra hypothesis of Theorem 1 imposed at the first mark. In particular, an active noncone in eight variables with $k(G)\le2$, smooth integral points at all finite places and no integer zero would produce a Zariski dense family of ternary failures with the comparison in Theorem 1. This assertion is conditional on the octonary failure.

**Proof.** Let $X\subset\mathbb P^8$ be the homogenized cubic and $D_0\subset\mathbb P^7$ its section at infinity. We use [the prime approximation theorem and its geometry](../../papers/10-Signed-Cubic-Equations/pencils/pencils.tex#L69-L114). Both singular loci have dimension at most three. The hyperplane sections of $X$ are geometrically integral.

First we can require that the simple pole $a/p$ reduce projectively to a smooth point $A$ of $D_0$ with **nonzero second fundamental form on $D_0$**. Here is the dimension check over characteristic zero. A component of the smooth locus on which the second form vanishes has constant Gauss map since the differential vanishes there. More explicitly restrict the map to the smooth part of that component and use separability. On its projective closure the partial derivatives are proportional to a fixed vector. A partial corresponding to a nonzero coordinate is a nonzero quadratic section there. If the component had dimension at least five, its zero divisor would lie in the singular locus and have dimension at least four. Thus the closed bad set, including the singular locus, has dimension at most four.

In [the last step of prime approximation](../../papers/10-Signed-Cubic-Equations/pencils/pencils.tex#L203-L227), the top is restricted to a rational seven-space of tangent directions. Its projective cubic there has dimension five and is irreducible over $\mathbb Q$ by $k(G)\le2$. On that projective six-space take a general rational line missing the closed bad set. In the [binary prime lemma](../../papers/10-Signed-Cubic-Equations/radial/primes.tex#L25-L89) this is an additional open condition on $u,v$. In fact $u$ has nonzero cubic value and lines through it meeting the bad set have dimension at most four in the five-dimensional family. Thus it is compatible with the progression and Hilbert conditions on $v$. The line remains disjoint in reduction away from finitely many primes by properness. Discard these primes before taking prime values. The direction $W=Xu+mYv$ is nonzero at the new prime and the numerator of the radial output reduces to a unit multiple of it, exactly as in that lemma. This proves the additional requirement without changing the initial approximation requests.

Now choose a general projective three-space through $A$ over $\mathbb F_p$. We spell out why its surface and boundary can be smooth with **no line of the surface through $A$**. For a geometric point $A$ as above in characteristic zero, the tangent hyperplane section of $X$ in coordinates centered at $A$ has equation
$$
                   tB(w)+J(w)=0,\qquad [w]\in\mathbb P^6
$$
for the directions, with $B$ nonzero by the condition on the boundary. The quadric and cubic have no common component by integrality of the tangent section. The directions of lines in $X$ through $A$ therefore have dimension four. The tangent directions of a general three-space section at $A$ are a general projective line in this $\mathbb P^6$, so they miss that set. Smoothness of both sections away from $A$ follows by Bertini with base point $A$ and avoidance of the two singular loci by dimension. At $A$ use transversality, possible since $A$ is smooth on the boundary. The boundary plane through $A$ is general there.

These open conditions are available uniformly at large primes. Indeed the bad conditions in the pointed Grassmannian are closed by projective incidence. On finitely many charts of the bundle of three-spaces through $A$, use the affine matrix cell in the Grassmannian fiber. The condition that the bad equations vanish identically on the cell is closed in the base by their coefficients. On the indicated good locus it has empty characteristic-zero fiber by the preceding paragraph, so only finitely many base primes can occur by constructibility. The bounded degrees on the cells then give a good $\mathbb F_p$ choice by the polynomial zero bound.

On this residue surface take three smooth affine points which together with $A$ span the three-space, using uniform Lang–Weil and avoidance of proper linear sections. Lift them to local points at $p$. In the [four-pole construction](../../papers/10-Signed-Cubic-Equations/radial/surfaces.tex#L231-L282), choose the first pole after the original modulus $m$ and the auxiliary least common multiple have been fixed, with $p>m$ outside the fixed exceptions. Add these three local requests at $p$ for the **remaining** prime poles, alongside the original ones. The four primitive projective vectors are independent modulo $p$, so their saturated span reduces to exactly the prescribed space. Indeed they form a basis of that span over $\mathbb Z_p$. The saturated affine frame in the construction gives another such basis after homogenization. Its final index change is by a determinant at most $m$, a unit at $p$. Thus it preserves the asserted good reduction and line avoidance. The original congruences, exact denominators and closed-set avoidance are unchanged. This proves Theorem 2.

## What the marked pair detects

The [mixed-period proposal](Gemini-Beyond-Incrementalism-2026-12-25.tex#L155-L186) has a specific obstruction before the special-locus step. Over $\mathbb C$ the complement $U=S\setminus D$ is simply connected. The smooth cubic surface is the plane blown up at six points, hence simply connected. A null homotopy of a loop in $S$ can be made transverse to $D$ relative to the loop. Removing small discs about the intersection points shows that meridians normally generate $\pi_1(U)$. They are all conjugate up to orientation since $D$ is smooth and connected. A line on $S$ meets $D$ once transversally, so a meridian contracts in this line minus its intersection point. This proves the assertion. In particular the geometric unipotent fundamental group is trivial at **every depth**. The Gysin sequence gives
$$
 0\longrightarrow H^2(S,\mathbb Q)/\mathbb Q[D]
 \longrightarrow H^2(U,\mathbb Q)
 \longrightarrow H^1(D,\mathbb Q)(-1)\longrightarrow 0.
$$
Here $H^3(S)=0$. The left term has dimension six, since the boundary class dies on the open surface. The smooth plane cubic need not have a rational origin. Write $J=\operatorname{Pic}^0 D$.

There is also a uniform arithmetic rigidity statement for the boundary restrictions. Suppose the line action is the full $W(E_6)$ as in [the reduction](../../papers/10-Signed-Cubic-Equations/radial/surfaces.tex#L165-L212). Let $K$ be the splitting field of the lines and $\Lambda=[D]^\perp$ in the geometric Picard group. Then
$$
  \Lambda\longrightarrow J(K),\qquad v\longmapsto v|_D
$$
is injective even modulo torsion. Its height pairing is a positive multiple of the $E_6$ root pairing. In particular $J(K)$ has rank at least six.

To see this, give $\Lambda$ the negative intersection form. It is the $E_6$ root lattice, of determinant three. A difference of disjoint lines is a root and restricts to the difference of two distinct points, hence is nonzero in $J$. All roots are conjugate. If a nonzero class restricts to torsion, subtract its reflection in a root pairing nontrivially with it. A nonzero multiple of that root then restricts to torsion. Thus all roots have images of the same finite order $n\ge2$. The image is contained in $J[n]$ of order $n^2$. But for every vector in the kernel, reflecting shows that all root pairings are multiples of $n$, so the kernel lies in $\Lambda\cap n\Lambda^\vee$. Its index in $\Lambda$ is at least $n^6/3>n^2$, a contradiction. Finally the Néron–Tate form is invariant under all reflections. Invariance makes each root orthogonal to its usual perpendicular hyperplane, and conjugacy gives a common squared length. This determines the form since roots span.

Thus the ordinary unipotent Kummer map in the first step of the draft is constant. The restriction classes in degree two carry substantial arithmetic, yet Theorems 1 and 2 preserve them, the entire rational marked pair, and arbitrarily many prescribed integral local identifications while changing integral solubility under the failure hypothesis. The remaining task is to control the lattice at the changing primes, or to rule out the negative input itself.
