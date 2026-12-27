# Rank one at a critical point of the quinary block

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Bilinear link](gauss.md#the-full-rank-one-coupling) · [Cubic link](cubic-link.md#the-decision)

## Both decisions with one more rank allowed

In both linked theorems replace the lower bound two on the rank at every critical point of $G_3(x,1)$ by **one**. All the conclusions still hold, including the respective logarithmic savings. Equivalently one only has to exclude
$$
                   G_3(x,u)=E(x-pu)+c u^3,\qquad E(x)=G_3(x,0)
$$
for a vector $p$ and scalar $c$, as seen by Taylor expansion. A rank-zero critical point is unique since the smooth $E$ has zero translation radical, so the excluded presentation descends to the rationals.

The entire change is to the common first moment. For its [collision polynomial](../noncones/mixed-proof.md#geometry-of-the-shared-collision) $J=G(x,u)-G(x',u)$, the leading singularities are still isolated and have Hessian rank at least two. Hence the same irreducibility, zero radical, affine gradient bounds and estimates at the later Hessian digits hold. The same scalar progressions and order-eight minor are available. Two dimension arguments require adjustment.

## Level two without classifying conics

Use the [common contact argument](../noncones/mixed-proof.md#contact-levels) through the treatment of level one. At level two it suffices to obtain the geometric codimension and rational saving
$$
                          c_2=3,\qquad \rho_2=7/2 .
$$
We explain both the geometric assertion and its numerical use.

A frequency component of codimension at most two must have the entire projective contact curve inside the projectivized tangent annihilator at its general point. Hence this is a line. Its gradient is a fixed vector times a binary quadratic, nonzero since the singularities are finite. Two different roots determine the line, both being singular marks. A repeated root at $A$ implies that the Hessian there kills the direction of the line. In nine coordinates the kernel has dimension at most seven, so modulo the radial direction the projective family has dimension at most five. Each line determines its frequency, contradicting projective frequency dimension at least six.

A **linear** component of codimension three is also impossible. Its tangent annihilator is a fixed projective plane. Each general frequency is the projective gradient of a smooth point in that plane since the singular locus is finite. The image has dimension at most two, whereas this frequency component has projective dimension five.

Consequently one has the claimed rational saving on progressions $v=v_0+m z$ in a box of side $Y$ for $z$. Indeed components of larger codimension have saving four by finite projection. For a geometrically integral nonlinear component of codimension three, project by a fixed general integral linear projection to a nonlinear hypersurface in seven coordinates, with finite fibers. Such a projection is finite by choice of center and preserves a span of dimension at least seven, so the image is nonlinear. The progression stays scalar after projection, and the projected integer coordinates of $z$ are in a box of side $O(Y)$. Use the [uniform progression form of Pila's bound](../noncones/one-square.md#two-codimension-calculations) to count $O_\epsilon(Y^{5+1/2+\epsilon})$ possibilities. Non-rational geometric components may first be replaced by their intersections with distinct conjugates.

### Numerical use in the collision mean

In [estimate (1) for cube-free moduli](../noncones/mixed-proof.md#the-nonary-collision-mean) keep its original factor $\max(1,(D/Y^3)^{4/3})$. At rational level two, $D^{1+\tau}Y^{-7/2}$ is bounded by this factor for $0<\tau<1/6$, on either side of $Y=D^{1/3}$. Rational level one keeps the old saving $5/3$. At rational level zero the [unknown divisor argument](../noncones/one-square.md#cube-free-moduli-in-a-progression) now saves $\min(Y,\operatorname{rad}(d_2))^2$ on the exceptional reduced level-two part. This absorbs $d_2^\tau$ if $Y\ge D^{1/3}$, since $\operatorname{rad}(d_2)\ge d_2^{1/2}$ and $d_2\ll D$. For $Y<D^{1/3}$ the extra cost is at most $(D^{1/3}/Y)^2$. The mean exceptional prime factors in the tightness step need only $c_i\ge i$, also satisfied. Thus the remaining high-power and mixed estimates go through with the same powers.

## The Gauss argument at a rank-two singular point

In the [normal direction proof](gauss.md#a-gauss-map-at-infinity) the only use of rank at least three beyond excluding vertices at infinity is in bounding the union of the kernels of projective Hessians at singular points $A$ of the projective closure $X$. In the rank-two case intersect those kernels with $X$ first. Each projective kernel is a seven-plane. No such plane lies on $X$ since its intersection at infinity would give at least a projective six-plane on the cubic $D$ in $\mathbf P^8$ with isolated singularities. The two normal quadrics on that six-plane would have common zeros of dimension at least four, all singular. Thus the intersection of each kernel with $X$ has dimension at most six, and the moving union has dimension at most seven. The rank-at-most-one locus among singular points is finite since it misses infinity. This gives the same vertex conclusion on the nondominant branch.

Both the absolute logarithmic saving in the noncone case and the signed saving on translated cones therefore apply. The second moments and the final local arguments are unchanged.
