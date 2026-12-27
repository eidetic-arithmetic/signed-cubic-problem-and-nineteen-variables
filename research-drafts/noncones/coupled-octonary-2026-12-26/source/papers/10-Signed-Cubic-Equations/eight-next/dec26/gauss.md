# Removing the extra test on the quinary block

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Decision with the critical point test](rank-one.md#the-decision) · [Short divisor estimate](strip.md#the-estimate)

## The full rank-one coupling

**Theorem.** The [rank-one coupling theorem](rank-one.md#the-decision) holds under its first **two** hypotheses alone. Thus for
$$
              G(x,u)+auv+H(v,w),\quad
        \dim x=4,\quad \dim w=2,\quad a\ne0 ,
$$
one may use arbitrary affine terms in both blocks, provided $G_3(x,0)$ is smooth, the critical Hessians of $G_3(x,1)$ have rank at least two, and $H_3(0,w)$ is squarefree. The decision and the weighted asymptotic with a saving of a positive logarithmic power are unchanged.

The only remaining obligation is the first [minor arc second moment](rank-one.md#a-logarithmic-saving-for-the-first-moment). We prove the geometric test automatically away from cones. On cones the marked prime argument gives a logarithmic rate by marking the least divisor prime in a growing interval.

## A Gauss map at infinity

Here is a general statement in the dimension we need. Let $Y\subset\mathbf A^9$ be a geometrically integral cubic, $X\subset\mathbf P^9$ its projective closure and $D\subset\mathbf P^8$ its geometrically integral section at infinity. Suppose $D$ has finite singular locus and every singular point there has Hessian rank at least three for its defining cubic. Then either $Y$ is a translated cone or on $Y_{\rm sm}$ a general linear function has at least two distinct nondegenerate critical points over the algebraic closure.

Work in characteristic zero over the algebraic closure. We recall the elementary Gauss fiber argument for a hypersurface in $\mathbf P^N$. If the image of its smooth locus under the projective Gauss map has dimension $r$, then through a general point there is a projective $(N-1-r)$-plane on which the tangent hyperplane is constant wherever defined. Indeed at general points the map is submersive onto its image. Differentiating the contact identity shows that the point annihilates the entire affine tangent space to the cone over that image. The resulting plane has the dimension of the fiber and hence equals the closure of the component through the point. In particular for $r<N-1$ the point lies on a line of constant tangent hyperplane. On the line the homogeneous gradient equals a fixed nonzero vector times a binary quadratic. Its zeros are singular points.

For $D$ the projective dual must be a hypersurface. Otherwise through each general point there is such a line to one of finitely many singular points. One of these points is then a vertex, since the union of its lines on $D$ is closed. A cubic cone has zero Hessian at the vertex, a contradiction.

Consider now the map $\gamma$ on $X$ given by the first nine entries of the homogeneous gradient, the spatial normal direction in $\mathbf P^8$. Its restriction on the smooth part of $D$ is the Gauss map just considered. If $\gamma$ is dominant, it cannot have degree one. In fact in that case let $x(v)$ be the rational inverse on a general normal direction $[v]$, in affine coordinates, and set
$$
                     h(v)=v\cdot x(v).
$$
Then $\nabla h(v)=x(v)$, since $v$ annihilates every differential of $x(v)$ along $Y$. Homogenize the equation as $F^*(z,t)=0$, where $t=0$ cuts out $D$. Near a general point of $D$ normalize $v=\nabla_z F^*/F^*_{z_i}$ with nonzero denominator. Euler's identity gives
$$
            h(v)=v\cdot(z/t)=-F^*_t/F^*_{z_i}
$$
as rational functions on this chart of $X$. The right side is regular there. Since $D$ maps dominantly to the dual hypersurface, $h$ has no pole at its generic image point. Indeed a local equation of that hypersurface pulls back with positive order and units there pull back to units. By degree-one homogeneity the same regularity holds on the affine cone over a dense open of the image. All derivatives of $h$ are therefore regular at its generic point. But their pullbacks are $z/t$, which has a pole at $D$. This contradiction rules out degree one. For a dominant map the general fibers are separable, consist of affine smooth points, and give exactly nondegenerate critical points there. In tangent coordinates the differential of the normal map is the restricted second fundamental form.

If $\gamma$ is not dominant, the full projective Gauss image of $X$ has dimension at most seven. Indeed it projects to the image of $\gamma$ with generically finite fibers. To see this on the smooth affine locus, normalize the spatial part of the normal to $v$ as above. The remaining coordinate is $-v\cdot x$, with zero differential on each fiber of $\gamma$, hence constant on each component. Apply the Gauss fiber argument on $X$. The singular locus has dimension at most one because its intersection with infinity is finite. Lines joining two distinct singular points sweep a set of dimension at most three. Thus on a constant-tangent line through a general point the gradient has a double zero at a singular point $A$. The Hessian at $A$ kills the whole line by differentiation and homogeneity.

The projective kernels for Hessian rank at least three have dimension at most six, so even as $A$ varies their union has dimension at most seven. The singular points of rank at most two form a finite set since this projective closed locus misses infinity by the hypothesis on $D$. Consequently one fixed kernel contains $X$, and hence all of its ambient space. Zero Hessian at $A$ makes $A$ a vertex by polarization. It is affine, so $Y$ is a translated cone. For a rational equation this vertex is rational by solving the linear equations for the translation radical. In the present hypotheses there is no vertex at infinity. This proves the geometric statement.

Apply this to $J=G(x,u)-G(x',u)$. Its [boundary calculation](../noncones/mixed-proof.md#geometry-of-the-shared-collision) gives finite singularities of Hessian rank at least four and geometric integrality for both hypersurfaces. Thus the first proof applies unless $J$ is a translated cone.

## The least marked prime on a cone

Retain the nonary notation of [the first moment](rank-one.md#a-logarithmic-saving-for-the-first-moment). Suppose $J$ is a translated cone. After the fixed scalar substitution and clearing denominators its polynomial has the form
$$
                 J'(z)=c J_3(Wz+x_0)
$$
with $x_0$ integral, $W$ a positive integer and $c$ a nonzero rational number. Include the exceptional primes of these constants in the fixed set. The absolute [tightness bounds](../noncones/mixed-proof.md#the-nonary-collision-mean) still hold, including the small-box estimate. We claim the signed estimate
$$
 \frac1{XB^9}
 \left|\sum_{q\in I}\sum_{0\ne v\in\mathcal V}
                q^{-5}S_q(v;J')\right|
                       \ll(\log X)^{-\beta},\qquad B=X^{1/3},       \tag{1}
$$
with $\beta>0$, uniformly for all intervals $I\subset[X,2X]$ and axis-parallel boxes $\mathcal V$ in $|v|\le B(\log X)^2$, of side at most $B$.

Truncate the exceptional part $b$ of $q$ at $(\log X)^\epsilon$ for a small fixed $\epsilon>0$. The normalized cost is $O((\log X)^{-\epsilon\sigma})$ with $\sigma>0$ by tightness. For fixed $b$ write $q=bk$ as in the [ordinary factor proof](../../nonary/cancel.tex#L1-L43). Apart from a factor of absolute value at most $b^5$ depending on $k,v$ modulo $Wb$, the summand is
$$
              e(-v\cdot x_0/(Wq))\prod_{p\mid k} G_p(v).
$$
Indeed for every good prime of the squarefree $k$, translation contributes its character, and the homogeneous sum is invariant under every unit scaling of the frequency by change of variables and permutation of scalar numerators. The translation characters combine by reciprocity as in the cited proof. The exceptional factors at $b$ have the indicated trivial bound from their definition, with all their indicator conditions periodic. The prime functions include the level-zero restriction, vanish at zero, and have the [ordinary bounds](../../nonary/mixed.tex#L129-L157)
$$
 |G_p|\le K,\qquad\mathbb E_p|G_p|^2\le1,\qquad
                            |\mathbb E_pG_p|\ll p^{-1/2}.
$$
The last bound follows also by orthogonality over all frequencies before the deletion, followed by Cauchy–Schwarz on the $O(1/p)$ deleted proportion. The first real character above can be replaced by one at power cost by tightness, since $|v|\ll B(\log X)^2$.

For this $b$, set $U=2X/b$. The proportion among $k\le U$ with no prime divisor in
$$
                       (\log X)^{10}<p\le X^{1/20}
$$
is $\ll(\log\log X)/\log X$. Use the multiplicative mean argument [in the short box proof](rank-one.md#keeping-the-saving-in-a-short-box) with the zero-one indicator and Mertens' product theorem. Cauchy–Schwarz and the [ordinary second moment lemma](../../nonary/mixed.tex#L148-L187) bound the corresponding sum divided by $UB^9$ by
$O(b^5((\log\log X)/\log X)^{1/2})$, extending the frequency box to side $B$ for that upper bound.

For every other $k$ mark its **least** prime divisor in the interval. Write $k=pm$ and group $p\asymp L$ dyadically. For each fixed $m$ the admissible primes form a subset independent of $v$. Split $v$ into classes modulo $Wb$, so the extra coefficient depends only on $p,m$ in that class. All marked primes are prime to $Wb$ for sufficiently large $X$. In each class the sum over $p$ with coefficients of modulus at most one satisfies
$$
  \sum_{v\in\mathcal V\ \mathrm{in\ class}}
                \left|\sum_p d_p G_p(v)\right|^2
                       \ll (B/(Wb))^9 L .
$$
Indeed for distinct primes the complete average is $O(1/L)$ by CRT. The incomplete-box error after division by $(B/(Wb))^9$ is $O(L^2 Wb/B)$ per pair by tiling with complete periods. It is $O(1/L)$ since $L\ll X^{1/20}$. There are $O(L)$ diagonal terms with bounded mean. This calculation also holds for boxes of shorter sides, using absolute errors relative to the full reference volume.

Sum over classes and apply Cauchy–Schwarz in $m,v$ to the product of this prime sum and $G_m(v)=\prod_{p\mid m}G_p(v)$. The ordinary second moment lemma applies on the whole enlarged box. Since $m\ll U/L$, this costs $O(b^5 L^{-1/2})$ after division by $UB^9$, restoring the exceptional weight. Sum the geometric series over $L$ and then sum over $b$ with factor $U/X=2/b$. Taking for example $\epsilon=1/100$ gives (1).

### From boxes to the real weight

For clarity about the rate, take $Q=P^{3/2}$ and $M=(\log P)^\tau$ with $\tau>0$ sufficiently small. By the [dyadic absolute estimates](../../nonary/circle.tex#L126-L216) the part $q<Q/M$ costs $O(M^{-c_1})$ for some $c_1>0$, using the power estimate for the small-box error [as in the first proof](rank-one.md#summing-the-real-weights). At $Q/M\le q\ll Q$ restrict $|t|\le M^2$ at the same cost by the arbitrary decay in $T/(Q/X)$ there. For $q\asymp X$ in this range take $|v|\le M^4 B$, since the real integral has arbitrary decay in $P|v|/q$ beyond this box by nonstationary phase. Tiling by boxes of side $B$ and using tightness bounds the discarded tail by any inverse power of $M$.

In the normalized Poisson formula the weight at fixed $t$, after extracting $X^{-4}=(XB^9)^{-1}$, is
$$
       (X/q)^4 p(q/Q,t)J_P(t,Pv/q),
$$
using the notation for the Fourier kernel and real integral in the [nonary formula](../../nonary/circle.tex#L62-L124). In the variables $q/X,v/B$ this weight and its derivatives through order ten are $O(M^{C_2})$ for some fixed $C_2$. This follows by differentiating the defining finite kernel sums with $q/Q\gg1/M$ on the compact real cutoff and the smooth real integral with $PB/X\ll M^{2/3}$. Tile the scaled frequency box by $O(M^{36})$ unit boxes. Repeated partial summation on the ten coordinates, using (1) on every subbox, costs $O(M^{C_2+36}(\log P)^{-\beta})$ after enlarging $C_2$ if necessary. This applies with $4\tau<2$ so the centers lie in the stated range for (1). The $t$ interval and the $O(1+\log M)$ dyads cost at most $O(M^3)$. Choosing $\tau$ small gives a logarithmic power saving for the nonzero frequencies.

The zero frequency and the major arc subtraction are unchanged from the [first proof](rank-one.md#summing-the-real-weights). Thus its first moment estimate holds also on translated cones, completing the theorem with the same [ternary estimate](strip.md#the-estimate).
