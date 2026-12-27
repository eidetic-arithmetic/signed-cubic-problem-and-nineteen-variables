# Which shared variables keep the Gram condition?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The two fixed cubics](shadows.md#the-two-cubics) · [Independent observations](independent.md#the-dichotomy) · [Checks](check_coupled.py)

## Losing even one linear reading

Take $G,H$ from [the fixed pair](shadows.md#the-two-cubics). They use a common tuple $(v,z)$, and $G$ also has its own table $Y$ and four squares $r$. Now give them **different** arguments $(v_G,z_G),(v_H,z_H)$, asking only that
$$
                         L(v_G,z_G)=L(v_H,z_H)
$$
for an arbitrary rational matrix $L$. If $L$ has full column rank we recover the original image, with computably enumerable complete membership. Otherwise the image of this partially shared pair is **all of $\mathbb Z^2$**. This includes every choice of a single lost linear direction, oblique or coordinate.

The reason for the jump is that a free change in $v_G$ gives a negative term of order eight along a suitable integer trajectory. A free change in the height alone gives a negative term of order four. We give the full result allowing many tables and mixtures of the output values.

## The general classification

In each of finitely many groups indexed by $\alpha$, use one copy of $H$ at a reference tuple $(v_\alpha,z_\alpha)$ and any positive number of copies $G_{\alpha j}$ at tuples
$$
             (v_\alpha+a_{\alpha j},\ z_\alpha+b_{\alpha j}) .
$$
The vector $d_\alpha=((a_{\alpha j},b_{\alpha j}))_j$ of all displacements must lie in an arbitrary rational linear subspace $D_\alpha$, with integral coordinates. The different groups have independent reference tuples and displacements. Each score $G_{\alpha j}$ has its own unrestricted table and four squares. This permits coupled restrictions among all the arguments in a group, including any system of equalities of linear readings. One can eliminate all sharing equations by parametrizing their saturated integral solution lattice.

Stack the output values as $y=((g_{\alpha j})_j,h_\alpha)_\alpha$. Observe only $My$ for any integral matrix $M$. Let $V=\ker_{\mathbb Q} M$. Call a group fixed in its last value if $h_\alpha(V)=0$, equivalently if that value can be read as a rational linear combination of the observations. Let $I$ consist of the positions $(\alpha,j)$ such that

* the group is fixed in its last value, and
* $a_{\alpha j}$ vanishes identically on $D_\alpha$.

Thus the $v$ argument is unchanged at these positions. The height can still move.

**Theorem.** Test the rational linear system
$$
 \exists \xi\in V,\ d_\alpha\in D_\alpha\qquad
          g_{\alpha j}(\xi)-b_{\alpha j}(d_\alpha)>0
                                   \quad ((\alpha,j)\in I).           \tag{1}
$$
Here $g_{\alpha j}(\xi)$ denotes the coordinate of the output displacement, and $b_{\alpha j}(d_\alpha)$ the height coordinate of the argument displacement. The system is feasible if $I$ is empty.

* **Feasible.** The observed image is exactly $M(\mathbb Z^{\dim y})$. Membership is uniformly decidable by integer linear algebra.
* **Infeasible.** Membership is computably enumerable complete. Write $p_n$ for the output vector with all $g_{\alpha j}=0$ and all $h_\alpha=2^n$. Then $Mp_n$ occurs exactly for $n$ in the fixed complete set $K$ of the pair.

Equivalently, by the strict linear alternative, hardness holds exactly when there are rational weights $\lambda_{\alpha j}\ge0$, supported on $I$ and not all zero, for which the combination $\sum\lambda_{\alpha j}g_{\alpha j}$ lies in the row span of $M$ and
$$
             \sum_{j:(\alpha,j)\in I}\lambda_{\alpha j} b_{\alpha j}=0
                                \quad\text{on }D_\alpha
                              \quad\text{for each }\alpha.             \tag{2}
$$
These are simultaneous requirements. No individual height need be fixed. For example, two scores can have their heights displaced by $t,-t$ and only their sum read alongside $H$. This is a hard instance with neither score individually observed.

For a single pair observed in full, $D=\ker L$ and $V=0$. A nonzero variation of $v$ removes the only position from $I$. If only the height can move, take a negative height displacement in (1). This proves the first claim.

## Why a rejected target forces strict positivity

Write $s(v)=v^t v$. The identity used throughout is
$$
             G=E(v,Y)+z^2-s(v)^2+r^tr,\qquad
 E(v,Y)=\|Y-vv^t\|_F^2+\sum_i q_i^*(v,Y)^2.                         \tag{3}
$$
For any $u=2^n$ with $n\notin K$, $E(v,Y)$ is strictly positive for every signed tuple with that input. Otherwise the table would be truthful and all the source tests would pass.

Suppose $Mp_n$ occurs at such an $n$. The actual output is $p_n+\xi$ with $\xi\in V$. In each group fixed in its last value, $H=2^n$ forces $u_\alpha=2^n$ and $z_\alpha=s(v_\alpha)$ by the odd divisor argument. At each position in $I$ we obtain
$$
      g_{\alpha j}(\xi)
         = E(v_\alpha,Y_{\alpha j})+2s(v_\alpha)b_{\alpha j}
                  +b_{\alpha j}^2+r_{\alpha j}^t r_{\alpha j}
         >2s(v_\alpha)b_{\alpha j}.
$$
Using $2s(v_\alpha)d_\alpha$ as the displacement in (1) now proves feasibility. On the other hand, for $n\in K$ use honest arguments in every group and zero displacements. This proves the hard direction, including enumerability.

## Attaining any linear target in the feasible case

Assume (1) holds, and choose integral directions $\xi,d_\alpha$ satisfying it, after scaling by a common positive integer. We may require the following extra properties.

1. In every group free in its last value, $h_\alpha(\xi)\ne0$. Set $d_\alpha=0$ in these groups.
2. In the remaining groups $a_{\alpha j}(d_\alpha)\ne0$ wherever that displacement can be nonzero.

Indeed the strict inequalities are open in the product of rational vector spaces, and only finitely many proper subspaces must be avoided. Suppress the arguments of these chosen directions. Fix an arbitrary integral output vector $y^0$. We will realize all its desired **observations** by producing the output
$$
                           y^0+k\xi .                                \tag{4}
$$
We use $k=2L^2 t^4+O(1)$ as $t$ tends through large positive integers. Here $L$ is a sufficiently large fixed positive integer, and the bounded adjustment will serve the groups free in their last values.

### Groups fixed in their last value

Put $h=h_\alpha(y^0)$ and take the reference tuple with $u=h$, $e=Lt$ and all other entries of $v$ zero, in the notation of [the selector equations](shadows.md#the-two-cubics). Set $z=s(v)=h^2+L^2t^2$. This gives the required $H=h$. On the truthful table the residual is
$$
                      E(v,vv^t)=L^2t^2+h^2(1-Lt)^2=O(t^2).
$$
Use actual displacements $t^2 d_\alpha$.

At a position in $I$, use the truthful table and initially put $r=0$. The score in (3) is
$$
                   (2L^2 b_{\alpha j}+b_{\alpha j}^2)t^4+O(t^2).
$$
The target in (4) is $2L^2 g_{\alpha j}(\xi)t^4+O(1)$. By (1) we may and do fix $L$ large enough that
$$
              2L^2(g_{\alpha j}(\xi)-b_{\alpha j})>b_{\alpha j}^2
$$
at every such position. Thus the required increase is a nonnegative integer for all sufficiently large $t$.

At every other position in this group the new vector is $v'=t^2 a+O(t)$ with $a\ne0$, and the new height is $O(t^2)$. Choose the integral symmetric table nearest to $\epsilon t^4 aa^t$ entry by entry, keeping symmetry, for a small fixed positive rational $\epsilon$. Write $\ell_i$ for the linear part of $q_i^*$ in the table entries. The coefficient of $t^8$ in the asymptotic expression for $G$ before the extra squares is
$$
              -2\epsilon(a^ta)^2+
               \epsilon^2\left((a^ta)^2+\sum_i\ell_i(aa^t)^2\right).
$$
This follows from the expanded cubic in [the definition of the pair](shadows.md#the-two-cubics). All other terms are $O(t^7)$ or smaller. Choose $\epsilon$ so this coefficient is strictly negative. We can then reach the required $O(t^4)$ score by an increase. In both cases the independent four squares supply exactly the increase by Lagrange's theorem.

### Groups free in their last value

Choose a distinct prime $p_\alpha\equiv3\bmod4$ for each such group, avoiding the nonzero slope $h_\alpha(\xi)$. Impose
$$
                    h_\alpha(y^0)+k h_\alpha(\xi)=0\bmod p_\alpha .
$$
The Chinese remainder theorem permits these conditions simultaneously with $k=2L^2t^4+O(1)$, since the period is fixed.

Take $\delta=(p_\alpha+1)/4$, $u=-(h_\alpha(y^0)+k h_\alpha(\xi))/p_\alpha$, $e=1$, all remaining entries of $v$ zero, and $z=s(v)-\delta$. The $H$ value is exactly the required one. With zero displacements and truthful tables, every score before the extra squares is
$$
                        1+\delta^2-2\delta(u^2+1).
$$
It tends to minus infinity quadratically in $k$, while all desired scores are affine in $k$. Again four squares per score suffice. This completes the proof of attainment in (4).

## Scope

The criterion includes arbitrarily many copies and arbitrary linear restrictions on the displacements within each group. The number of variables eliminated by those restrictions is unrestricted. It uses the private tables and the four independent squares per score. In particular every single linear observation in this class has a decidable image, since any hard row space must contain a last-value coordinate and a nonzero combination of score coordinates. Sharing the table entries themselves, changing their roles by [permuting the full argument tuple](shared.md#the-same-effect-for-the-pair), and general verdict reductions are different operations.
