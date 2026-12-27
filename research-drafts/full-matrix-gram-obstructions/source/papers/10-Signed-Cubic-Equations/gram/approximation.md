# Strong approximation away from each finite place and failure at infinity

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The scale family](scale.md#the-two-levels) · [Checks](check_approximation.py)

## The arithmetic contrast

Let $\mathcal X_n$ denote the two equations $F=1,\ Q_n=0$ of the [scale construction](scale.md#homogeneous-reports-and-the-scale) over $\mathbf Z$, and $X_n$ the generic fibre. The same family works throughout. In particular $F$ is fixed when $n$ varies. Over a number field $k$ write $X=X_n\times_{\mathbf Q} k$. Use the usual adelic topology, with no quotient by components at infinity.

**Theorem.** For every $n$ and every $k$ the following hold.

1. $X$ satisfies strong approximation off **each individual finite or complex place**. In particular it satisfies weak approximation. Over $\mathbf Q$, for any prime $p$, the points over $\mathbf Z[1/p]$ are dense in
   $$
       X_n(\mathbf R)\times\prod_{\ell\ne p}\mathcal X_n(\mathbf Z_\ell).
   $$
   If $k$ has a complex place then $\mathcal X_n(\mathcal O_k)$ is dense in the product of the integral sets at all finite places.
2. $X$ is geometrically rational, geometrically simply connected in the étale sense, and geometrically factorial, with only constant geometric units. Its Brauer group is $\operatorname{Br} k$. Every adelic point survives étale Brauer–Manin and descent by linear algebraic groups.
3. Strong approximation off the archimedean places **fails for every totally real $k$**, including on adeles surviving descent. In fact the scale $y$ of any integral point must be exactly one, while there are integral local points away from this hyperplane.

Over $\mathbf Q$ nonemptiness of the finite set $\mathcal X_n(\mathbf Z)$ can have any prescribed c.e. degree in $n$. Thus removing any one finite integrality requirement gives dense solutions even with arbitrary prescribed real accuracy. Enforcing them all can encode a computation. The obstruction to strong approximation in part 3 occurs on **both** answers to the decision problem.

## Two successive fibrations

We use Colliot-Thélène and Xu, [*Strong approximation for the total space of certain quadric fibrations*, Propositions 3.1 and 3.2](https://arxiv.org/pdf/1112.2991#page=6). In Proposition 3.1 the map between smooth geometrically integral quasi-projective varieties must have all geometric fibres nonempty and integral. Over a nonempty open of the base it must be smooth, the rational fibres there must have strong approximation off the chosen set, and the map there must be surjective at the omitted places. Strong approximation of the base off that set then passes to the source. We apply this twice with one omitted place $w$, finite or complex. The two bases are affine spaces. At $w$, every nonsingular quadratic form of rank at least five is isotropic, including at dyadic places, and so represents every scalar.

First use the map $y:X\to\mathbf A^1$. At zero its fibre has $v\ne0$ and
$$
                 s+u^2+c^2=0,\qquad -2v^tYv=1.
$$
The first gives the punctured cone of a nonsingular quadratic form of rank at least three, the second an affine hyperplane bundle over it, with $t,r$ free. These statements follow on each open where a coordinate of $v$ is nonzero, by solving for the corresponding diagonal entry of $Y$. Hence this fibre is geometrically integral and nonempty.

For each geometric $y=a\ne0$ eliminate $t=(s+E_n)/a$. Over the affine $v$-space the remaining equation is
$$
 \|Y\|_F^2+\sum_j L_j(v,Y)^2+\|r\|^2-2v^tYv/a
              =1/a-a^2-(s+E_n)^2/a^2.                         \tag{1}
$$
Its quadratic part $J$ in the free variables $(Y,r)$ is constant, nonsingular and of rank at least five. Indeed it is positive definite over $\mathbf R$ by the Frobenius term and the four correcting squares, hence has nonzero rational determinant. This is why even a place above two is allowed. Retaining just the four correcting squares could leave an anisotropic form there.

For fixed $a,v$ this is, after translation, $J(Z)=b_a(v)$. All geometric fibres of the projection to $v$ are nonempty and integral, even at $b_a=0$, by rank. The full fibre $X_a$ over any nonzero $a$ is geometrically integral as well, by the same rank argument over the function field of the $v$-space and primitivity (one coefficient of $r_i^2$ is one).

Take a nonempty open $W$ of the $y$-line avoiding zero where the first map is smooth, by generic smoothness and [smoothness of $X$](scale.md#geometry-and-the-local-tests). For every $a\in W(k)$ the function $b_a(v)$ is not identically zero, or the translated zero section $Z=0$ would give singular points of $X_a$. Over $b_a(v)\ne0$ the second map $X_a\to\mathbf A^{\dim v}$ is smooth. It is surjective there at $w$ by isotropy. The rational fibres over that open satisfy strong approximation off $w$ by Proposition 3.2. If they lack a point at a real place the adelic target away from $w$ is empty and the assertion is vacuous. This gives strong approximation for $X_a$ off $w$ by Proposition 3.1.

For any $a\in W(k_w)$ equation (1) is soluble over $k_w$ already at $v=0$, again by isotropy. Thus the first map too has all the required properties. Proposition 3.1 proves part 1. The integral assertions follow by taking the integral open sets at every finite place outside the omitted one and using that integrality of rational coordinates is tested at the finite places. Local integral points exist by [the explicit lifts](scale.md#geometry-and-the-local-tests) and base change. Weak approximation follows by omitting a finite place outside any given list.

## Two charts suffice for the geometric invariants

Work over $\bar k$. On $y\ne0$ eliminate $t$ again, and keep $Y$ in the base. Put
$$
 z=r_1+i r_2,\quad z'=r_1-i r_2,\qquad
 w=r_3+i r_4,\quad w'=r_3-i r_4,\qquad i^2=-1 .
$$
The equation becomes
$$
                    zz'+ww'=B(y,v,Y).                            \tag{2}
$$
Here $B$ is Laurent polynomial in $y$ and polynomial in the other variables. It is nonzero by the definite table block of $J$. The chart $U_z$ given by $yz\ne0$ solves for $z'$ and is $\mathbf G_m^2\times\mathbf A^N$ with units generated modulo constants by $y,z$. Similarly $U_w$ has coordinates including the units $y,w$. Their overlap is a product of $\mathbf G_m^3$ with affine space, with invertible coordinates $y,z,w$. This proves geometric rationality.

The two boundary divisors of $U_z$ are prime and principal. For $y=0$ we checked integrality above, and for $z=0$ on $y\ne0$ the equation is $ww'=B$ with $z'$ free. The latter is integral by primitivity and irreducibility over the base function field. The divisor of $z$ cannot have an additional component over $y=0$ since $r$ is free there. Both multiplicities are one. The divisor class localization sequence now gives $\mathrm{Cl}(\bar X)=0$, since the chart is factorial. In particular $\mathrm{Pic}(\bar X)=0$. A unit must restrict to a constant times $y^a z^b$, whose two orders force $a=b=0$.

The geometric étale fundamental group is a quotient of that of $U_z$ since every connected finite étale cover of the smooth variety stays connected on this dense open. The group of the chart is abelian by comparison with the complex torus. For every $m>1$, Kummer theory gives $H^1(\bar X,\mu_m)=0$ by the units and Picard calculations. Thus the quotient is trivial.

For the Brauer calculation use the same comparison for cohomology with finite coefficients. On a product of a split torus with affine space over $\bar k$, $H^2(-,\mu_m)$ is the exterior square on its invertible coordinate classes, after choosing a primitive $m$-th root of unity. Indeed the complex points retract onto the product of circles and Kummer classes give the coordinate generators. These comparisons use invariance under algebraically closed base extension in characteristic zero. Picard groups on the charts and their overlap are zero, so by Kummer this computes their Brauer $m$-torsion. On the overlap the two images are the summands
$$
                 \langle y\wedge z\rangle,\qquad \langle y\wedge w\rangle
$$
inside the free rank-three module over $\mathbf Z/m$. Their intersection is zero, even for composite $m$. Restriction of the Brauer group of a regular integral variety to its function field is injective. It follows that $\operatorname{Br}\bar X=0$. Hochschild–Serre using the units and Picard calculations gives $\operatorname{Br}X=\operatorname{Br}k$.

Every finite étale torsor under a finite $k$-group is pulled back from the field since the geometric fundamental group is trivial. Twisting by that field torsor gives a section, along which every adelic point lifts orthogonally to the whole Brauer group of the twist by functoriality and reciprocity. This proves the étale Brauer–Manin assertion. Apply [Cao, Demarche and Xu, Theorem 1.5](https://arxiv.org/pdf/1604.02709#page=3) on equality with the descent set for smooth geometrically integral quasi-projective varieties over number fields. Here the descent test is the usual one on the generic fibre, restricted when desired to the integral adelic open.

## Exactly which sets of places work

At each real embedding $0<y\le1$ by [the scale identity](scale.md#homogeneous-reports-and-the-scale) since $y=0$ would force $v=0$ and $F=0$. If $k$ is totally real, an integral point has $0<N_{k/\mathbf Q}(y)\le1$. Hence every conjugate is one. This forces $y=1$, and the same sum of squares gives a truthful table, $u=n,c=1,t=s$, vanishing corrections and the product circuit over $\mathcal O_k$.

Choose any finite place and take the local integral point from [a denominator prime outside that place](scale.md#geometry-and-the-local-tests), with $y=q^{-j}\ne1$. A small neighbourhood of it avoids the hyperplane $y=1$. Impose integrality at all other finite places. This open set cannot be met by a rational point of $X(k)$, even when all real places are omitted.

More generally, for every nonempty finite set $S$ of places of **any** number field,
$$
 \boxed{\quad X\text{ satisfies strong approximation off }S
             \quad\Longleftrightarrow\quad
         S\text{ contains a finite or complex place}.\quad}
$$
One direction follows by projection of part 1, since local points exist everywhere. If only real places are omitted and $k$ has a complex place, insist also on $0<|y|<1$ at every complex place. This gives nonempty local opens by the same explicit points. Integrality at every finite place would now imply a nonzero integral absolute norm strictly below one, impossible. In every failure the open contains the projection of an adelic point surviving descent.

## One family across every subring of a number field

**Corollary.** Fix an arbitrary number field $K$, let $K^+$ be its maximal totally real subfield, and take any computably enumerable set $A$. There is a choice of the circuit in the same construction, depending only on $K^+$ and $A$, for which **simultaneously for every unital subring $R\subseteq K$**
$$
 \boxed{\qquad \mathcal X_n(R)\ne\varnothing
       \quad\Longleftrightarrow\quad
       n\in A\quad\text{or}\quad R\not\subseteq\mathcal O_{K^+}.\qquad} \tag{3}
$$
All the geometric, descent and approximation conclusions above hold unchanged. The first construction proves existence. With the [finite-witness replacement](real-witnesses.md#computably-enumerable-sets-and-the-fixed-cubic), the same statement has the following exact refinement. If $R\subseteq\mathcal O_{K^+}$, the solution set is empty or finite nonempty according to the bit $n\in A$. Otherwise it is Zariski dense for every $n$. The compositum inside $K$ of its totally real subfields is totally real, since every embedding restricts to a real embedding on each. This gives $K^+$.

Use [Bhargava and Burungale, Corollary 1.1(2) and Proposition 4.3](https://arxiv.org/pdf/2612.08971v2#page=24) for $K^+$. It supplies an integer polynomial definition of $\mathbf Z$ valid over $K^+$, with **integer** auxiliary witnesses on integer inputs. Apply it to each original signed witness coordinate of the four-square version of the single-fold representation before introducing product gates. Keep the new auxiliary coordinates unrestricted. Make all the resulting equations into the same product circuit with the constant slot and selector. Every positive answer has a lift over $\mathbf Z$. Conversely if $R\subseteq\mathcal O_{K^+}$ the norm argument in $K^+$ forces $y=1$ and the actual circuit equations. The specified witness coordinates must then be rational integers, so $n\in A$. This step alone gives no bound on the number of extra witnesses. For finiteness use instead the [quartic over all subrings of $\mathcal O_{K^+}$](real-witnesses.md#integer-coefficients-and-simultaneous-subrings) on each signed witness, retaining the same integer completeness. There are finitely many original signed tuples by single-fold and four squares over $\mathbf Z$, finitely many extra witnesses per coordinate and a unique circuit evaluation per complete tuple.

The other direction uses no definability result. In fact take **any** of the circuits above and set $k=\operatorname{Frac}R$. There is a positive integer $d$ with $d\mathcal O_k\subset R$. Indeed choose a rational basis of $k$ from $R$, which spans $k$ since a finite-dimensional domain over $\mathbf Q$ is a field. Multiply the basis elements by suitable positive integers to make them integral and take the index of their additive span.

If $k$ has a complex place, let $S$ consist of one such place. Otherwise $k$ is totally real, and $R\not\subseteq\mathcal O_{K^+}$ supplies a nonintegral $\alpha\in R$. Let $S$ be the nonempty set of finite places of $k$ where $\alpha$ has negative valuation. In both cases write $\mathcal O_{k,S}$ for the elements integral at finite places outside $S$. We have
$$
                 \mathbf Z+d\mathcal O_{k,S}\ \subseteq\ R .
$$
In the finite case use $\mathcal O_{k,S}=\mathcal O_k[\alpha]$. To see this, for any $x\in\mathcal O_{k,S}$ choose $m$ so large that $x$ belongs to the fractional ideal $\mathcal O_k+\alpha^m\mathcal O_k$. The local valuation of the ideal is $\min(0,m\,\operatorname{ord}_v\alpha)$, so such $m$ works at every finite place at once. Multiplying by $d$ gives the claim.

At each rational prime $\ell\mid d$ fix **one** point of $\mathcal X_n(\mathbf Z_\ell)$ and use its image at every place over $\ell$ outside $S$. Approximate these coordinates modulo $d$ there, imposing integrality at all other finite places outside $S$. Strong approximation off $S$ gives a point in $\mathcal X_n(\mathcal O_{k,S})$ with these residues. By the ordinary Chinese remainder theorem each coordinate is congruent to a single rational integer modulo $d\mathcal O_{k,S}$. Thus all coordinates are in $R$. This proves (3), including when $R$ inverts no rational prime and has no finite list of ring generators. At any fixed finite place outside $S$ and $d$ we could also prescribe an arbitrary nonempty open inside the local integral points. The latter form a nonempty open on the smooth positive-dimensional variety. They are Zariski dense by local analytic coordinates, so the $R$-points are Zariski dense. This argument works for either circuit.

For example in $K=\mathbf Q(\sqrt2)$, take $R=\mathbf Z[2/(3+\sqrt2)]$. It admits denominators at just one of the two places over seven and hence contains no inverse of a rational prime. Nevertheless every fibre has an $R$-point. Here $2\sqrt2=6-7\cdot 2/(3+\sqrt2)$ gives $d=2$. The [finite checks](check_approximation.py) include explicit decompositions for this conductor and tests on both geometric charts.

One can fix any finite list of number fields, using their compositum for $K$. In the automatic-solubility direction even a common ambient number field is unnecessary. For any unital $R\subseteq\overline{\mathbf Q}$ containing an element $\alpha$ that is not a totally real algebraic integer, apply the density argument to $\mathbf Z[\alpha]$ in $\mathbf Q(\alpha)$. The converse above uses a definition depending on the totally real field. No uniform definition of $\mathbf Z$ over every totally real field is used here.
