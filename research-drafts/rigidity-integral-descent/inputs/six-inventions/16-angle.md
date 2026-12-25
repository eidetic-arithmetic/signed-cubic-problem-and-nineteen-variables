# 16. Recover a curve from one tangent

Take **one** integral point, possibly the first one found. A tangent of ordinary length can have small transverse area. On both benchmarks, under V, this forces an entire parametrized family through the point above an effective cutoff. The curve itself can be recovered by lattice reduction from the coordinates of that point alone. The recovery lemma and the converse test for a given family are unconditional.

## 16.1. What the test returns

Use the notation of [Chapter 15](15-direction.md) for either
$$
 U_3:\ yz(y+z)=6x^3+x^2+1,\qquad
 U_4:\ (3x-1)y^2+xz^2=x^3-2 .
$$
Write $A(P,v)=\|P\times v\|_\infty$. A **certificate** consists of four integral binary forms $(F_1,F_2,F_3,W)$ of common degree $e>0$ without a common projective zero, defining a nonconstant map into the projective cubic, and a rational parameter mapping to $P$. The zeros of $W$ are one rational point or a real quadratic conjugate pair. Write $B\ge2$ for the maximum coefficient size, set to two if smaller. This is the mobility condition of §8.5 with the map supplied.

**Theorem 16.1 (under V, paper proof for review).** Given rational $0<\epsilon<1$ and any computable sequence of positive rationals $\beta_e$, one can compute $D_*,H_*,\delta>0$ such that for $H>H_*$,
$$
  V_0\le H^{1+\delta},\quad A(P,v)\le H^{2-\epsilon}
    \quad\Longrightarrow\quad
  \text{a certificate with } e\le D_*,\quad B\le H^{\beta_e}.
                                                               \tag{16.1}
$$
Here $v$ is any primitive integral tangent. The map can be taken immersive at the supplied parameter with derivative line $[v]$. There is at most one such small-area tangent line. Each certificate gives infinitely many integral points, also preserving any prescribed congruences of $P$.

One can require $\beta_e\le 1/(100(e+1)^6)$. In this case an algorithm recovers defining equations for the image curve **using just $P$ and the degree $e$**, with bit cost polynomial in $\log H$ for fixed $e$. Try the finite list of degrees if unknown. Corollary 16.4 also recovers a parametrization, allowing larger coefficients.

**Converse (unconditional).** For every fixed $e$ there is a computable $\gamma_e>0$ such that a certificate of that degree with $B\le H^{\gamma_e}$ forces, above an effective cutoff, a primitive tangent with
$$
         V_0\le B^{c_e} H,\qquad A(P,v)\le H^{2-1/(2e)} .         \tag{16.2}
$$
Here and below the computable constants $c_e$ may increase. In particular for any prescribed positive length allowance $\delta$ one can decrease $\gamma_e$ to attain it. Fixed maps give the sharper estimates in §16.2. There is no claim of a common degree bound for all mobile points.

## 16.2. From a map to a tangent and infinitely many points

Write the parameter as a primitive pair $(s,r)$ of norm $T$. Integrality forces $W(s,r)$ to divide all four values. Homogeneous Bézout identities for powers of each variable, with coefficients obtained by bounded linear algebra, give
$$
    1\le |W(s,r)|\le B^{c_e},\qquad
         B^{-c_e} T^e\le H\le B^{c_e} T^e .
$$
For the lower bound use the same identities at the real normalized pair. Up to an integer factor $W=S^{e/k}$ with $S$ primitive of degree $k=1,2$ and coefficient size at most $B^{c_e}$ by factor bounds. Thus $|S(s,r)|\le B^{c_e}$. When $k=1$, translate the pair by multiples of a nonzero integral vector in the kernel of $S$. When $k=2$, use powers of an infinite order integral automorphism of the indefinite form from Pell's equation. Taking translations or a subgroup acting trivially modulo $|W(s,r)|$ times any desired modulus preserves integrality and residues. The parameter orbit is infinite and the map finite onto its image.

For a linear mark change variables by an integral unimodular matrix of size $B^{O_e(1)}$ making $S=r$. Now $r$ is bounded by $B^{c_e}$ and $|s|$ is large outside $H\le B^{c_e}$. Write $F$ for the numerator triple. A nonzero leading coefficient at the mark makes $F_s$ nonzero there in the large parameter range. This integer derivative gives a tangent of size at most $B^{c_e}T^{e-1}$. The leading terms of $F$ and $F_s$ are parallel, so $\|F\times F_s\|\le B^{c_e}T^{2e-2}$.

For $S=as^2+bsr+cr^2$, use the integral vector field
$$
              Z=(bs+2cr,-2as-br).
$$
Then $ZS=0$ and $\det((s,r),Z)=-2S$. Write $Z=\lambda(s,r)+E$ using orthogonal projection. We have $\|E\|\le B^{c_e}/T$ and $|\lambda|\ge B^{-c_e}$ for large $T$ by invertibility of the matrix. Euler gives
$$
              ZF=e\lambda F+O(B^{c_e} T^{e-2}).
$$
This is a nonzero integer tangent since $ZW=0$, and $\|F\times ZF\|\le B^{c_e}T^{2e-2}$. Dividing the derivative by its gcd only improves the estimates. Thus in both cases, for $H>B^{c_e}$,
$$
        V_0\le B^{c_e} H^{1-(2-k)/e},\qquad
        A(P,v)\le B^{c_e}H^{2-2/e}.                             \tag{16.3}
$$
This proves the converse. For comparison the [companion length calculation](../../../../../../../../papers/10-Signed-Cubic-Equations/descent/tangent.tex) permits $V_0$ of order $H$ on an immersed twice-punctured curve. The transverse area still saves a power there.

For either benchmark independent integral tangents have parallelogram area $\gg H^2$ by the same companion's covolume formula. On projecting perpendicular to $P$ we find
$$
      \|v\times v'\|_\infty\ll
       (V_0 A(P,v')+\|v'\|_\infty A(P,v))/H .
$$
Thus two directions in (16.1) agree for $\delta<\epsilon$. To identify a given direction with a certificate derivative, it will suffice to choose $\beta_e$ so small that (16.3) gives length at most $H^{1+\epsilon/3}$ and area at most $H^{2-1/e}$, and take $\delta<1/(2D_*)$ as well.

## 16.3. Recovering equations from a single sample

**Lemma 16.2 (unconditional).** Suppose such a map of degree $e$ is promised, even with arbitrary marks, and $B\le H^{1/(100(e+1)^6)}$. For sufficiently large $H$ depending effectively on $e$, the following recovers the image set-theoretically. No sample of another point is needed.

Form the vector of the $n=\binom{e+3}3$ degree $e$ monomials at $[P:1]$. Compute an LLL basis with reduction parameter $3/4$ of its integral relation lattice. Keep all basis rows of Euclidean length at most $H^{1/(4e)}$, interpreted as forms. Take their common projective zero set.

**Proof.** Substituting the four unknown parameter forms into any retained equation yields a binary form of degree $e^2$ with coefficients at most $C_e H^{1/(4e)} B^e$. If nonzero, the rational root theorem at the given pair implies $T$ is at most this bound, including parameters on the axes. But $H\le C_e BT^e$ rules this out for large $H$. Every retained equation vanishes along the image.

Conversely the substitution matrix has at most $e^2+1$ rows of entries bounded by $C_e B^e$. Maximal minors give independent integral kernel vectors spanning its rational kernel of lengths at most $C'_e B^{e(e^2+1)}$. These belong to the sample lattice. If the kernel has dimension $j$, the first $j$ LLL lengths are each at most $2^{(n-1)/2}$ times the $j$th successive minimum, so all are retained. The equations span exactly the degree $e$ ideal piece.

The curve has degree at most $e$. For any point outside it, project from a center off the curve and off the cone joining that point to the curve. The projected plane curve of degree at most $e$ misses the projected point. Pull its equation back and multiply by a suitable form to reach degree $e$. This proves the set-theoretic assertion over the algebraic closure. The lattice has a basis obtained by eliminating the unit monomial value, with bit size $O_e(\log H)$. Standard LLL complexity proves the cost statement. $\square$

For an unknown degree, reject spurious outputs by checking a certificate. Enumerate the bounded forms, check the cubic identity and marks, and solve the univariate preimage equations for the supplied point. This terminates with an answer for the bounded certificate question. The [implementation](recover.py) performs the lattice step. The [tests](check_recover.py) compare against substitution into the entire hidden curve.

The routine uses FLINT with a stronger Lovász parameter and verifies the unimodular transformation and the inequalities $\mu_{ij}^2\le1/2$, $\|b_i^*\|^2\ge\|b_{i-1}^*\|^2/2$ exactly. These suffice for the stated length bound. For $i\le j$ one of the $j$ short independent vectors has last nonzero basis index $k\ge i$, so its length dominates $\|b_k^*\|$. Sum the preceding orthogonal squares with coefficients at most $1/2$ to bound $\|b_i\|^2$ by $2^{i-1}\|b_i^*\|^2$.

**Corollary 16.4 (recover the parametrization).** For fixed $e$ under the same promise and above an effective bound, one can even output a parametrization of the image and a rational parameter above $P$ in polynomial bit time in $\log H$. The new parametrization need not preserve the coefficient bound. For a mobility certificate its normalization still has one rational mark or two real quadratic conjugate marks.

**Proof.** First $P$ is smooth on the image. At a generic smooth point, the degree $e$ equations have two independent differentials there. Indeed projection from a general center is immersive with no second point over this image point, by avoiding its tangent and the cone of its secants. The tangent planes of the resulting cones vary with the center. Multiply to degree $e$ by forms nonzero there. Thus some two of the small kernel equations from the minors proof have a nonzero Jacobian minor along the curve. After substitution its coefficients are bounded by $C_e B^{2e(e^2+1)+2e}$, and its vanishing at the supplied parameter is impossible by the same rational root estimate. Work on the affine chart, homogenizing the minor before substitution.

Here are details of the fixed degree algorithm to distinguish this assertion from searching for a small conic point. For each possible number of equations use their coefficients as parameters. Over each irreducible base compute the reduced generic curve and its normalization when geometrically integral of dimension one. If it has genus zero, compute its anticanonical plane conic, the map to the curve and its inverse on the smooth locus, in finite charts. These are fixed algebraic operations over the generic field. They specialize on a nonempty open by spreading out smoothness, finiteness, birationality and the covering identities for the charts. Cases with wrong dimension, geometric reducibility or wrong geometric genus are likewise excluded on an open, using the reduced geometric components and smooth projective models in characteristic zero. These opens can also be found by testing the constructible conditions on the proposed maps, images, chart covers and smooth curves. Repeat on the lower dimensional remainder. This finite stratification depends only on $e$. Evaluating its fixed rational formulas at the LLL coefficients costs polynomial bit time. The smooth sample now gives a rational conic point directly by the inverse map. Parametrize by lines through it, cancel common factors and invert the parametrization at that point. All polynomial degrees are bounded. The original parameter line maps surjectively to the normalization. Hence its one or two deleted marks map onto the marks there, giving exactly the claimed types. $\square$

**Exact control on a changed constant.** Replace 2 by 4 in $U_4$ and put $x=3k$, $y=k+2$. The residual conic is
$$
         (36k-35)^2-216z^2=3529 .
$$
Start at $(k,z)=(5,9)$ and multiply $36k-35+6z\sqrt6$ by $(5+2\sqrt6)^{12n}$. The twelfth power preserves the required residues, checked by integer multiplication. The derivative line is $(18z,6z,36k-35)$ with gcd dividing 3529. Its primitive length is of order $H$ but its transverse area is $O(H)$ by direct substitution. At $n=3,6,12$, using only one point each time, the routine returns five independent quadrics after homogenizing, four plane multiples and one residual equation up to change of basis. These are the full ideal piece by restriction to the plane. This checks the output directly, far below the conservative sufficient bounds. It supplies no point on the original surface.

## 16.4. Keeping the cost of the parametrization

We now assume [V](../../../../../../../../papers/10-Signed-Cubic-Equations/descent/descent.tex), effective truncated Vojta for rational points with effective proper exceptions. Put $h=\log H$, $t=\log^+(V_0/H)$. Use the [curve argument of §13.3](13-gap.md) in the following form. On a fixed surface generically finite over the cubic, let $r$ be any nonconstant rational function defined over $\mathbb Q$. Off computable curves, a rational lift of an integral $P$ satisfies either
$$
        h\le c(1+h(r))\quad\text{or}\quad
        e\le d,\qquad \log B\le c(1+h(r))                        \tag{16.4}
$$
for a certificate. Here $c,d$ are computable from the pencil. On any discarded fixed curve downstairs one has the same alternatives with $h(r)$ replaced by zero, using a constant base. In the fixed curve assertion include the finitely many singularities in the bounded case.

Indeed resolve the pencil and use its Stein base. The height from the finite map to the parameter line is ample. Positive log degree on the general fiber gives the first bound by V, and two split or imaginary marks give it by the Laurent calculation in §13.3. The remaining general fibers are smooth genus zero with one mark or two real quadratic conjugate marks on specialization. Here is why one can retain the second bound even if the generic fiber lacks a rational point.

Embed the generic genus zero curve by the anticanonical system as a plane conic. Spread out the conic and the map to the cubic away from finitely many base points. Equations for these fixed data specialize with logarithmic heights $O(1+h(r))$ by the height comparison on the base. A smooth fiber with the supplied rational lift has a rational point of logarithmic height $O(1+h(r))$ by the small-zero theorem for ternary quadratic forms (Cassels). Projection from this small point parametrizes the conic by quadratics of the same logarithmic cost. To compose, take homogeneous coordinate expressions of the map on a dense chart of the generic conic and clear denominators. Exclude the finitely many fibers where the expressions vanish identically. Cancel common binary factors after parametrization, using the fixed degree factor bound. The resulting morphism agrees everywhere by properness and separatedness. Its parameter above the original lift is rational since the conic parametrization is an isomorphism. Its marks are exactly the inverse boundary. This gives (16.4). All operations use bounded degree once the pencil is fixed.

## 16.5. A differential whose residues detect the radial direction

Work on the ordinary cubic $X$ with boundary $D$ and the bundle of lines in $E=T_X(-\log D)$. For $U_4$, the line and conic at infinity meet at two nonreal points. Integral points have $x\ne0$ and $3y^2+z^2=x^2+(y^2-2)/x$. Positivity of $3-1/x$ gives $H\asymp |x|$ for large points. Thus only the smooth conic can be approached. For $U_3$ the whole boundary is smooth. Write $J$ for the radial section over the relevant smooth boundary, taking its closure. At a real lift $Q=(P,[v])$ use its local height
$$
     \lambda_J(Q)=-\log\max(H^{-1},A(P,v)/(HV_0))+O(1)
$$
as in §15.5. We prove the following statement for each **fixed** irreducible surface of directions dominating $X$.

**Lemma 16.3.** For fixed rational $\rho>0$, on the part with $\lambda_J\ge\rho h$, either the points lie above computable curves or a computable bounded box, or there is a nonconstant rational function $r$ on a smooth model of the surface such that
$$
               h(r)\le c(t+\eta h)+O_\eta(1).                    \tag{16.5}
$$
Here $c$ and the function can be chosen before the arbitrarily small positive rational tolerance $\eta$. The excluded curves and box can depend on $\eta$.

**Proof.** Resolve to $f:Y\to X$, keeping $L,G,R$ as in §15.2. Work on the isomorphism open, discarding smaller images throughout. For components split over an extension only intersections of distinct conjugates matter for rational points. By (15.2) in the fixed case,
$$
         h_R\le\eta h+O_\eta(1),\qquad h_{L^\vee}\le t+O(1).
$$
A moving multiple of $R$ or $L^\vee+bR$ gives (16.5) directly by taking a ratio of sections. This finishes the smooth elliptic case by Proposition 15.5.

Otherwise take $N\sim m(L^\vee+bR)$ from Lemma 15.3. It contains the support of $R$, and
$$
                  h_N\le m(t+b\eta h)+O_\eta(1).
$$
The system has a unique divisor, hence it is defined over the ground field. Use the root cover $\pi:W\to Y$ and the nonzero logarithmic form $\alpha$ of Lemma 15.4. Take any geometric component. The pole cycle $C$ on $Y$ consists of the actual poles of $f^*\omega$. Every other component of $G$ is in $N$.

Let $I$ consist of the components of $C$ outside $N$ dominating the conic where the chosen line is generically radial. This collection is invariant under Galois. On each component over $I$, the residue of $\alpha$ is zero. Indeed in coordinates with $\omega$ a unit times $d\log w\wedge dz$, contraction by a radial vector leaves an ordinary differential along the conic. Pullback creates no residue there. The scalar twist and its root are units at the generic point.

Conversely, take a component $C_i$ outside $N$ dominating the conic with generically nonradial line. Its residue upstairs is generically nonzero, since the coefficient of $d\log w$ in the contraction is then nonzero and pullback multiplies it by the positive ramification index. This residue is a **constant** on each complete component upstairs, since $\alpha$ is logarithmic. Consequently the line cannot become radial anywhere along $C_i$ over the smooth conic outside $N$. At such a specialization the scalar factors are still units and the residue formula would give zero. This also follows by writing $f^*w$ as a unit times powers of local boundary equations. The cover is étale off $N$.

Here is the height consequence. For such $C_i$, on the real region under consideration,
$$
         \min(\lambda_{C_i},\lambda_J)\le c_1\lambda_N+O(1).
$$
We pull $J$ back to $Y$. The common zero locus is contained in $N$ away from the crossings downstairs, so a power of the ideal of $N$ lies in the sum of the two ideals there. Apply this identity on compact charts separated from the crossings. Components mapping to the boundary line or the crossings have bounded real proximity. A pole component contracted to a smooth point of the boundary is impossible, since pulling back $d\log w\wedge dz$ there gives zero residue. Local heights of components in $N$ are controlled by $h_N+O(1)$, with fixed multiplicities and field factors. If $c_1\lambda_N+O(1)\ge\rho h$, we have $h\ll_\rho t+\eta h+O_\eta(1)$ and can use any fixed nonconstant coordinate for (16.5). Otherwise **every** component of $G$ outside $I$ has archimedean proximity $O(t+\eta h)+O_\eta(1)$.

On the rational surface $W$ there exists a nonconstant rational function $u$ with divisor supported over $N$ and the components of $G$ outside $I$. To see this, take the residue relation for $\alpha$ in the first Chern classes of its polar components. Some residue is nonzero since $W$ has no holomorphic one-forms. The kernel of this matrix of divisor classes is defined over the rationals by the cycle class description of the Picard group of a rational surface. Hence there is a nonzero integral relation on the same allowed support. It is principal by rationality and torsion freeness. This argument needs only one relation. It never requires that the residues themselves be rational.

At any lift to $W$ the height of $u$ is bounded above by the height of its polar divisor up to $O(1)$. This divisor is dominated by a fixed multiple of the pullback of $N$ plus the indicated components of $G$. At finite places the entire boundary contribution is bounded in sum by integrality on $X$, since $G\le f^*D$. At infinity all embeddings project to the same rational lift on $Y$, and the support restriction holds also for all conjugates. The preceding estimates give $h(u)\ll t+\eta h+O_\eta(1)$. Descend by taking a nonconstant coefficient of the monic minimal polynomial over $\mathbb Q(Y)$. Such a coefficient exists since $u$ is geometrically nonconstant. Off the discriminant and excluded loci its specializations are symmetric functions of the values on the finite sheets including conjugates, all with the same bound. This proves (16.5).

For effectivity, search simultaneously for a moving pencil or the negative definite divisor, root cover and function with the stated support. The second search can verify the support of the function and the incidence ideal inclusions directly. Intersection matrices, divisor identities and nonconstancy are finite algebraic checks. The alternative above guarantees termination. All geometric data are fixed before choosing $\eta$. $\square$

## 16.6. Finishing the implication

By the [companion shortest-vector bound](../../../../../../../../papers/10-Signed-Cubic-Equations/descent/tangent.tex) we can suppose $V_0\gg H^{1-\epsilon/4}$ off computable curves. Thus (16.1) implies $\lambda_J\ge(\epsilon/2)h$ above a fixed box. Blow up the radial section in the direction bundle, first separating the crossings of $D$ by a log crepant blowup if needed. The section on the strict conic is smooth and is generically in exactly one boundary component. Its blowup contributes one exceptional divisor with coefficient one to the log class. The estimate in §15.5, now **keeping** the exceptional subsets from V, gives
$$
            \lambda_J\le 2t+(\epsilon/8)h+O_\epsilon(1)
$$
outside a computable proper subset. This uses $V_0\le H^2$ to fix the big height comparison. For $\delta<\epsilon/16$ this leaves only that subset and bounded points.

Apply Lemma 16.3 to each remaining dominant surface with $\rho=\epsilon/2$. For each resulting pencil compute (16.4). First decrease the requested $\beta_e$ if necessary as in §16.2. The degrees on each pencil have a bound known **before** choosing $\eta$. Choose $\eta$ and an upper bound on $\delta$ small enough that the first alternative in (16.4) forces bounded height and the second gives $\log B\le\beta_e h$ above a box, using the minimum of the finitely many relevant $\beta_e$. On the additional discarded curves use (16.4) with constant base. Their maps have fixed coefficient costs, so however large their degrees, only the box needs enlarging at this step. Take the maximum degree $D_*$ and decrease $\delta$ once more as in §16.2. This gives the derivative assertion and proves Theorem 16.1. $\square$

**What remains open.** The test separates a type of family from isolated points. It does not force the first integral point to have such a direction. If a first witness is isolated and large, every direction in the length range must instead have large transverse area. Recovery from one point is conditional on a small map, and the numerical exception bounds of V are unavailable. Neither the lattice experiment nor the theorem decides either benchmark.
