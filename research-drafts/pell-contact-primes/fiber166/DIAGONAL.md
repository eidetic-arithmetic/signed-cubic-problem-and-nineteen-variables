# A power saving forces a non-Galois lift

[Companion search](PELL.md) · [Mixed matrices](MIXED.md) · [Partial records](RIVALS.md) · [Checks](check_diagonal.py)

Consider **one** integral point on
$$
 U:\quad (3x-1)y^2+xz^2=x^3-2,\qquad X=|x|,\quad M=(y^2-2)/x.
$$
Use isolation in the sense of [Descent](../descent/isolated.tex). Write $L$ for the minimum over balanced presentations of the maximum of the entry norm of a nonzero integral $Q$ and $|\det(v,Qw)|$ as in [MIXED](MIXED.md). Singular matrices are allowed.

**Theorem (paper proof).** Given rational $0<\epsilon<1/4$, compute a cutoff and finitely many normal geometrically integral finite covers of $U$ of degree at least three. For every isolated point above the cutoff with
$$
                         L\le X^{1/4-\epsilon}
$$
one of these covers has a rational lift at the point. Each extension is non-Galois and has an unramified sheet over each affine prime divisor. Even the intermediate extensions must pass this test. Each retained cover comes with a rational map to a Grassmannian giving the actual span of the short matrices in the coordinates below, and has to pass a boundary order test.

Thus off a computable thin set all four successive minima have exponent $1/4$ up to any prescribed loss. A power saving at a first isolated hit would itself force a special algebraic lift. This gives no guarantee of a saving.

Use [OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287) in the effective rational form V of [Descent](../descent/descent.tex). The differential argument adapts [Arithmetic Scales, §§4–7](../../../research/tensor-galois/forced-operations/Arithmetic-Scales.tex). The moving coefficients here can have full height. We contract with the log volume of their surface.

## 1. Eliminate the bases

Use the notation of MIXED and put $Y=y/x$, $Z=z/x$. The exact second diagonal gives
$$
  3Y^2+Z^2=1+M/x^2=1+O(X^{-1}).
$$
Indeed $M=3y^2+z^2-x^2$ and definiteness bounds $Y,Z$. For $R=g^{-1}Qh$ use the linear functional
$$
  \phi_P(R)=(1,Y)R(-Z,1)^t.
$$
Uniformly in every balanced presentation the comparison norm is equivalent to
$$
 N_P(R)=\max(\|R\|,X|\phi_P(R)|).
$$
To see this, the determinant and Gram equations give
$g=v(1,Y)+O(X^{-1/2})$ and $h=w(1,3z/(3x-1))+O(X^{-1/2})$.
For example the second column error for $g$ solves the two row equations given by $v^t A$ and $(-v_2,v_1)$ with right side $(0,1)$ and determinant $x$. Both first column norms are comparable to $\sqrt X$. Taking the adjugate of $h$ and replacing its slope by $Z$ gives
$$
 Q=gRh^{-1}=v\phi_P(R)(-w_2,w_1)+O(\|R\|).
$$
Now apply the cross determinant comparison in MIXED, valid also for rank one. The map on integral matrices is bijective. We can even replace $(Y,Z)$ by its radial projection to $3a^2+b^2=1$ at bounded norm distortion. The coefficient curve spans the full dual space since $1,a,b,ab$ are independent on this conic.

Replace the entry $R_{12}$ by $x\phi_P(R)$ and keep the others, defining $T(P)$. The Euclidean norm of $TR$ is equivalent to $N_P$ since the coefficient of $R_{12}$ in $\phi$ is one. Write $\lambda_i$ for these Euclidean successive minima. Their product is comparable to $X$ by Minkowski and $|\det T|=X$. Since
$$
 \prod_i\lambda_i=\lambda_1^4\prod_{k=1}^3(\lambda_{k+1}/\lambda_k)^{4-k},
$$
a saving as stated gives some gap $G=\lambda_{k+1}/\lambda_k\ge X^{\epsilon/2}$ for large $X$. Let $E$ be the rational span up through this gap, in the original $R$ coordinates. With $p_E$ its primitive integral Plücker vector,
$$
 \|p_E\|\max(1,X\|\phi_P|_E\|)\asymp
 \|\wedge^k T(p_E)\|\ll \prod_{i\le k}\lambda_i
 \ll X^{k/4}G^{-k(4-k)/4}.                         \tag{1}
$$
The first comparison uses the graph norm $(R,x\phi_P(R))$ and its rank-one Gram update. The last inequality compares the two block geometric means.

## 2. Only finitely many correspondences

Start on $U\times\mathrm{Gr}(k,4)$, working where $x\ne0$. On any irreducible locus dominating $U$ take a smooth projective resolution $W$ of the graph including $P,E,T(P)E$ with morphisms to the smooth quartic model $S$ and the two Grassmannians. Take as boundary $B$ only the reduced inverse image of infinity, resolved to normal crossings. Use the dense open of isomorphism and generic smoothness over $U$. Restart on its complement. Nondominating loci give effectively bounded isolated points by [the curve argument](../descent/isolated.tex). Rational points on components split over a larger field lie on smaller intersections.

Write $r=\dim W-2$. If $r>0$ we claim
$$
               h_{K_W+B}\ge r\log G-O_W(1).            \tag{2}
$$
Indeed contract a local top log tangent vector with the pullback of the volume form with divisor minus the nodal anticanonical boundary on $S$. This pullback is logarithmic, as is seen by first blowing up the node crepantly. The resulting $r$-vector lies in the exterior power of the kernel of $dP$ on the open. Map it by $dE$ to the exterior power of $\mathrm{Hom}(E,\mathbb Q^4/E)$. It is nonzero since $(P,E)$ is immersive there.

At finite places use the ordinary saturated subspace and quotient metrics. The operator just constructed is bounded, integrally at good places, by the morphisms on the proper models. At infinity transport the Hom metric by $T$. On the kernel the transported derivative is exactly $d(T(P)E)$, since $dP=0$ there. Hence the operator is bounded there too by compactness on the graph. This avoids differentiating a large coefficient in a free direction.

For a nonzero rational top log tangent vector the sum of log norms on the source is $h_{K_W+B}+O(1)$. On the image the sum is at least $r\log G-O(1)$ by the product lemma of Arithmetic Scales. Explicitly, a nonzero integral Hom sends some one of the first $k$ vectors to a nonzero projected lattice vector. The latter has length at least $\lambda_{k+1}-k\lambda_k/2$ by rounding a lift. Thus the Hom minimum is $\gg G$ for the gaps in question. Minkowski applied to its successive vectors bounds their index and the inverse normalized basis, giving spanning integral dual tests of norm $O(1/G)$. Pair with a nonvanishing exterior test and use the product formula. This proves (2).

Apply V with the big height pulled back from the product of $S$ and the **ordinary** Grassmannian. This height is $O(1+\log X)$ by (1), and the truncated count is bounded by integrality of $P$. Small enough tolerance contradicts (2) above a computable cutoff off a proper closed subset. Repeat on that subset. Dimension drops, leaving only generically finite surfaces. Normalize $U$ in their function fields and discard smaller images where the birational identifications fail.

## 3. No rational formula

For any fixed nonconstant rational map from $S$ to projective space, at isolated points of sufficiently large height its logarithmic image height is at least
$(1-\eta)\log X-O_\eta(1)$ for any rational $\eta>0$. Indeed remove fixed divisors from the linear system. The moving class is $mH$, $m\ge1$, by the invariant Picard computation for the quartic in [Tangent §34](../../../research/tensor-galois/diophantine/Tangent-Tensors.tex). Resolve base points. The loss is bounded by a fixed multiple of the exceptional heights. As in [ONE](ONE.md), those over the node cost $O(1)$ by projection and integrality. Every other exceptional has positive log discrepancy for the reduced inverse boundary, by the blowup formula starting at an affine or smooth boundary point. V with the pulled back hyperplane height bounds their total cost by $\eta\log X+O_\eta(1)$ off curves, handled by isolation.

This excludes a nonconstant rational Plücker map by (1). A constant plane also fails. For a fixed nonzero member, $\phi$ restricts to a nonzero function on the boundary in the chart with projective $x$ coordinate nonzero. The real limits lie in a compact part of that chart. Power-small evaluation forces power-small distance to one of finitely many boundary zeros, by the algebraic Łojasiewicz inequality or the finite orders on the conic and radial projection. Blowing up these smooth points contradicts the same exceptional height estimate. This rules out degree one.

Apply [Descent, Affine poles and ramified lifts](../descent/descent.tex) to the remaining covers and each nontrivial intermediate field, of which there are effectively finitely many by Galois closure. An affine prime with all sheets ramified excludes large isolated lifts. This includes every nontrivial Galois extension, hence also degree two.

## 4. Required contact on a surviving sheet

On a resolved finite correspondence let $C$ range over geometric boundary components dominating infinity, with multiplicity $n_C$ in its pullback. At the generic point use a regular frame of the tautological plane and let $j_C$ be the minimum vanishing order of $\phi$ on its members. This uses the unprojected rational $Y,Z$. Allow infinity for identically zero. A necessary condition on at least one such component is
$$
 \min(1,j_C/n_C)\ \ge\ 1-k/4+\epsilon k(4-k)/8.          \tag{3}
$$
In particular on each candidate sheet passing this test the limiting plane must lie in the kernel of the coefficient curve.

Here are details justifying the use of generic orders at a single point. Remove from the target boundary a finite set containing the node, images of vertical components, intersections, and the images of zeros or poles of the leading frame data on each component. Away from these values use a local parameter $t$ for $C$. The reciprocal affine $x$ is $t^{n_C}$ times a unit and the norm of the restricted row is comparable to $|t|^{j_C}$ for finite order. The comparison factors and inverses cost at most fixed powers of inverse distance to the removed set. Indeed the ratio $\|\phi|_E\|/|1/x|^{j_C/n_C}$ extends locally with positive bounded upper and lower bounds there. Take semialgebraic neighborhoods of the good parts of the finitely many components where these bounds hold locally, separating the components, and use semialgebraic polynomial growth on compact subsets cut out by distance at least $s$ from the removed values. The complement of the neighborhoods also has $|1/x|$ bounded below by a positive power of $s$ up to a constant, by the same argument. All powers are effective by real quantifier elimination. The smooth removed values have distance $\gg_\eta X^{-\eta}$ for arbitrarily small fixed $\eta$ by the blowups in §3. The node stays away. Thus the exponent error can be made smaller than any strict failure among the finite list in (3). Substitute into (1), using $\|p_E\|\ge1$.

The test concerns **cheap** comparisons. The second diagonal supplies both the boundary curve and the log volume used above. It does not yet force a cheap comparison. Even eliminating all the covers would leave the case of four minima of fourth-root size. A height-independent first budget or an exclusion of that case is still needed for this route to decide the conic.

## 5. Both diagonals exact, both determinant errors sublinear

Here is an unconditional obstruction to using the real norm plus congruences alone. It complements [RIVALS](RIVALS.md), which keeps both determinants exact. In this experiment the records are **integer Gram entries**, without a claim of integral bases. Set $u=3x-1$ and $q=3x+1-9M$ exactly. Given any modulus $N$ and any residue record $(x_0,y_0,z_0,M_0)$ satisfying the two determinant equations modulo $N$, there are effectively constructible records in that class at arbitrarily large scales with
$$
 |xM-y^2+2|+|uq-9z^2-53|\ll N^{4/3} X^{2/3},\qquad
 \lambda_i\asymp X^{1/4}\quad(1\le i\le4).
$$
The error constant is absolute, and the comparison constants may depend on the prescribed class and modulus. We may require both errors nonzero. Compatible classes exist by the local points in RIVALS. Even $N$ growing as a small power of the scale works, as quantified below.

Take $a=\sqrt2/4$, $b=\sqrt{10}/4$, so $3a^2+b^2=1$. The four coefficients $1,a,b,ab$ form a basis of a biquadratic field. For any nonzero integral $R$, clearing a fixed denominator and taking norms gives
$$
 |(1,a)R(-b,1)^t|\gg\|R\|^{-3}.
$$
Consequently any record with $|Y-a|+|Z-b|\le C/X$ for a fixed absolute $C$ has all four minima of the claimed size by §1 and Minkowski. To impose residues, allow $x$ to run through a class modulo $8N$ and choose $M=x/8+c$ in the required class. In general $|c|\le N$ only, so for **arbitrary** residue classes the angular shifts below may cost a factor $O(1+|c|)$. More precisely the uniform estimates for the minima in this case are
$$
 X^{1/4}(1+|c|)^{-1/4}\ll\lambda_1\le\lambda_4
 \ll X^{1/4}(1+|c|)^{3/4}.
$$
Indeed $|\phi_{a,b}(R)|\ll(1+|c|)N_P(R)/X$.

Fix a representative $x_0$ modulo $N$ and choose $c$ as above for $x=x_0+8Nn$. Put
$$
 A=c/(2a),\qquad B=(1/8-3c)/(2b).
$$
Choose a scale $T\gg N^4$ with sufficiently large absolute constant. We claim we can take $T\le x\le2T$ and
$$
 y=ax+A+e,\quad z=bx+B+f,\qquad
 D\le e,f\le3D,\quad D=C_0 N^{4/3} T^{-1/3}
$$
in the required residue classes, with absolute $C_0$. The two errors then equal
$$
 -2axe+2-(A+e)^2,\qquad -18bxf+9c-54-9(B+f)^2.
$$
Both are negative at large scale, with the claimed sizes.

For the claim set $J=T/(16N)$, $r=D/N$. Use the lattice
$$
 ((n/J),(8an-i)/r,(8bn-j)/r),\qquad n,i,j\in\mathbb Z .
$$
Its dual vectors have coordinates $(J(l-8as-8bt),rs,rt)$ for integers $l,s,t$. For $m=\max(|s|,|t|)>0$, their length is at least a constant times $\max(J/m^3,rm)$ by the same field norm. For $m=0$ nonzero vectors have length at least $J$. Hence the dual minimum exceeds any fixed dimensional constant for sufficiently large $C_0,T/N^4$, since $Jr^3=C_0^3/16$. The lattice covers by unit balls. Indeed the last minimum times the dual first minimum is bounded by a dimensional constant by applying Minkowski to both lattices and pairing opposite successive minima, whose products are at least one. Rounding in three independent vectors then suffices. Center the first coordinate at $(3T/2-x_0)/(8NJ)$ and the other two at
$(y_0-ax_0-A-2D)/(Nr)$ and $(z_0-bx_0-B-2D)/(Nr)$. Taking $y=y_0+Ni,z=z_0+Nj$ proves the claim.

For example at every $N=2^h$ take the class of $x_0=y_0=2,M_0=1,z_0^2=-7$ in the 2-adics. Here $c=3/4$ works throughout. Taking $T$ a sufficiently large fixed multiple of $N^5$ gives **absolute** fourth-root comparisons with both errors divisible by $N\asymp X^{1/5}$ and of size $O(X^{14/15})$. This demonstrates why even exact diagonal data and improving relative precision can miss the arithmetic of the two determinants. These are false records, not points on $U$.

### Uniformity over every modulus

In fact the **same** $c=3/4$ works for a compatible choice of classes at every modulus. On the line $8M=x+6$ the required exact local squares are
$$
 y^2=(x^2+6x+16)/8,\qquad z^2=(5x^2-17x-42)/8 .
$$
At two use the point above. At three take $z=0$ and lift the simple root $x=1$ modulo three of the second numerator. The first square is then a unit square. For $p=5,7,11,13,17,19,23,29,31,1129$ take respectively $x=3,1,2,5,0,4,0,2,0,0$ modulo $p$. Both values are nonzero squares and lift. For the remaining primes both quadratics are separable by discriminants $-28,1129$ and nonproportional by their coefficients. Their product is not a square even geometrically. With $F,G$ the two right sides and $\chi$ the quadratic character, the sum of $(1+\chi(F))(1+\chi(G))$ is at least $p-2-3\sqrt p$ by the quadratic sum and Weil bound. Zeros of either polynomial contribute at most eight in total. This gives the required unit squares for every remaining prime. Combine by CRT, retaining $x\equiv2\pmod8$ also for odd moduli. Use the resulting class modulo $8N$ for $x$. Thus for every $N$ and $T\gg N^4$ we get absolute comparison constants, including when $N$ contains many distinct primes.

### Improvement using V

For any rational $\rho>0$ we may replace $D$ by
$$
 C_\rho N(N/T)^{1/(2+\rho)}
$$
when $T\gg_\rho N^{3+\rho}$ and $c=3/4$. Indeed [Arithmetic Scales, Uniform exceptional spaces](../../../research/tensor-galois/forced-operations/Arithmetic-Scales.tex) gives the effective lower bound
$|l-8as-8bt|\gg_\rho m^{-2-\rho}$.
For a violation with large $m$, $|l|=O(m)$. Complete the form by two coordinate forms and use the theorem with tolerance $\rho/2$. On each exceptional rational subspace repeat in lattice coordinates with the restricted form and enough coordinate forms for a basis. Rational independence keeps the form nonzero on every rational line, so recursion terminates. The same dual calculation now uses $Jr^{2+\rho}$, and the errors are $O_\rho(TD)$.

This is sharp in the exponent for fixed $N$ **in this bounded angular window with fixed $c$**. If both determinant errors were at most $X^{1/2-\delta}$ for fixed rational $0<\delta<1/2$, the positive square root expansions would give $e,f=O(X^{-1/2-\delta})$. Here take the window $Y=a+O(1/X),Z=b+O(1/X)$. The three forms
$$
 x,\qquad y-a(x+4c),\qquad z-b(x+4(1/8-3c)/5)
$$
on the four coordinates $(x,y,z,1)$ together with the last coordinate have product $O(X^{-2\delta})$. The constants follow from $a^2=1/8,b^2=5/8$. Apply the same theorem. No fixed proper rational subspace contains such records at arbitrarily large scales since dividing an affine relation by $x$ would contradict independence of $1,a,b$ or leave a nonzero constant equation. The cutoff is effective by the bounded window. Thus the determinant error exponent in this experiment is exactly $1/2$ up to arbitrarily small power losses. A genuine witness can leave every such fixed window.
