# One false system defeats every cubic vanishing on its rational solutions

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Gram guide](README.md) · [Earlier score theorem](fixed.md#statement)

## The theorem

There is one computable finite list of quadratic equations over $\mathbb Z$ with no signed integral solution, smooth integral local solutions at every prime and smooth real solutions, such that **every proper sublist has an integral solution**. It has the following property.

For every rational polynomial $F$ of degree at most three, in **any** finite number of variables, and every rational polynomial map $\phi$ of degree at most two taking integers to integers, suppose
$$
                 F(\phi(w))=0
       \quad\text{for every rational solution }w\text{ of the list}.
$$
Then $F$ has an integral zero.

Use the [character chain](partial.md#one-omitted-character) with any even $m>E(2048,3)$ from [the projection theorem](forget.md#a-projection-theorem-including-division). The recursion gives a very large bound. We make no claim here that 44 rows suffice under this hypothesis. Solubility of proper sublists follows from [integral specialization](partial.md#combining-finite-and-real-requirements). At units $x$ smoothness follows by differentiation in $y_i$, and the real parametrization is immediate.

Thus even the one-way implication on the rational zero set forces a false acceptance. In particular this applies if a Gram checker preserves the honest real zero set, regardless of the scores elsewhere. A check on **integral** honest inputs alone is vacuous on this false instance. A verdict reduction can also preprocess the list, change the degree of the honest maps, or dispense with honest maps entirely. The general signed cubic problem remains open.

## Spanning and local points

Write $W$ for the full chain. Its rational points are Zariski dense, so the displayed identity holds on $W$. Work first on the rational affine span of the image. This span has an integral point because its rational linear equations have integral local solutions at all primes, by continuity of the integer-valued map and the unit choices on the chain. Use Smith normal form. With such an origin, a basis of its saturated direction lattice extends to an integral basis in the original space. Thus the new readings extend as integer-valued quadratic or lower polynomials on **all** original inputs, even when their values outside $W$ are not in the span before projection.

If the polynomial is zero here we are done. Otherwise a geometric irreducible factor vanishes on the image because $W$ is geometrically irreducible. This factor has degree at least two by spanning. It is unique of that degree, so descends up to a scalar to $\mathbb Q$. Replace $F$ by this factor, clear denominators and split off all its dead directions in an integral unimodular basis. The remaining image still spans. For dimension at most 2048 apply [bounded projection](partial.md#all-relations-on-boundedly-many-readings), padding by zero readings. Thus take dimension greater than 2048 throughout.

**Smooth integral points locally.** At each prime the integral local images obtained from $x$ a unit span over the local field, by Zariski density. If none of these points is smooth, all are singular. Any two then span a line on $F=0$, by double vanishing at both ends and degree at most three. Some such line has a smooth point with integral coordinates. Indeed otherwise each first derivative vanishes on all the lines, by varying the line parameter through local integers. A polynomial of degree at most two vanishing on all these lines is zero. Homogenize it to degree two and polarize on every pair of lifted spanning points $(1,v)$, which span the full vector space. This would make all derivatives identically zero. Smooth local neighborhoods on the absolutely irreducible hypersurface are Zariski dense. We may in particular require any one active directional derivative to be nonzero there.

For later use, a regular function on $W$ bounded on its real points is constant. More precisely, if a regular function is bounded along each ray
$$
            x=H,\qquad z_i=H b_i,\qquad y_i=H b_i^2+d_i/H
                       \quad(H\longrightarrow+\infty)
$$
for $b$ in any nonempty real open set, it is constant. A nonconstant normal form has [nonzero leading coefficient](forget.md#independent-coordinates-with-many-rows-left) on a dense open of these rays.

## Quadratic and large cubic parts

If $F$ is quadratic the rank is at least the dimension minus one by activity. If a linear coefficient remains along the radical, solve the equation by CRT modulo the gcd of those coefficients using local points, then solve the resulting linear equation. If the part is semidefinite and there is no such coefficient, completing the square gives bounded readings modulo the radical, contradicting spanning by the preceding paragraph. Otherwise use [Birch for one indefinite quadratic](fixed.md#two-classical-inputs).

For cubic $F$ with leading form $C$, use the cases and proofs in [Choosing the base](fixed.md#choosing-the-base), including Watson and Pleasants for $C$ in at least twenty essential variables with $h(C)\ge5$. The hypotheses used in that case are precisely absolute irreducibility and smooth integral local points for $F$ and the stated top conditions. In the other cases take
$$
            F(y,u)=Q_y(u)+L(y)u+c(y),\qquad
            Q_y=Q_0+\sum_{i=1}^k y_i Q_i                         \tag{1}
$$
with $\deg L\le2$, $\deg c\le3$, and either $k\le4$ or $k\le19$ with $Q_y$ constant and $\deg L\le1$.

The generic rank is greater than 400. Otherwise each coefficient of the pencil, including $Q_0$, has rank at most 400 by closure. For $k\le4$ the polynomial uses at most
$$
                      4+5\cdot400+15=2019
$$
linear readings, counting all rows of these forms and all coefficients of $L$. In the constant case at most $19+400+20$ suffice. Both contradict activity. This test applies also after any change of base of these types.

If the rank is at most thirteen along a geometric divisor, [the projection and division argument](collapse.md#when-a-rank-drop-gives-this-factor) proves the theorem. This will be understood again whenever we change the presentation. In particular if there is just one base variable the rank is now at least fourteen for **every** geometric value of that variable.

## Reaching one semidefinite slope

If some slope is indefinite, the [open cone construction](fixed.md#indefinite-fibres) applies. The rank-at-most-two locus has codimension at least two, the generic rank exceeds four, and we have the required fibre-smooth local neighborhoods. The same applies whenever the fibre form is indefinite for bases going to infinity in an open cone as specified there. For a constant semidefinite form use the [constant fibre proof](fixed.md#constant-fibre-form), since its rank exceeds four and the polynomial is still cubic. In both cases the cited proof uses the rank and local hypotheses just verified, independently of any pullback score.

The [base exchange and kernel arguments](fixed.md#one-semidefinite-slope) now apply. We spell out where they stop. A nonzero slope space without an indefinite member is spanned by one semidefinite form, so $Q_y=Q_0+tS$ with $t$ one primitive coordinate, $S\ge0$. Unless $\ker S\subseteq\ker Q_0$ there is an open cone of indefinite fibres. With this inclusion the rank of $S$ is greater than 400. A term $L_2$ nonzero on $t=0$ gives an exchanged base of the same size with an indefinite slope, by replacing one coordinate with a linear reading as in the cited proof. Apply the generic rank and divisor tests to that base before the open cone construction. If $c_3$ is nonzero on $t=0$, fix large positive integral $t$ preserving smooth local points in the fibre, as there. Indeed the three-minors have no common geometric root in $t$ and hence only finitely many exceptional primes. The remaining polynomial is cubic with constant semidefinite fibre of rank greater than 400, already handled.

Otherwise $C$ is divisible by $t$. Return the other base coordinates to the fibre, and apply the generic rank, divisor and indefinite tests once more. This leaves, in unimodular integral coordinates,
$$
   F=tA(t,u)+B(u),\quad
   A_2(t,u)=S(u)+tL_*(u)+c t^2,\quad B_2=Q_0,\qquad
   S\ge0,\quad \ker S\subseteq\ker Q_0 .                           \tag{2}
$$
Here $A,B$ are integral polynomials of degree at most two, obtained by division of $F-B$ by $t$ with $B=F(0,u)$. Every member of the homogeneous pencil of $S,Q_0$ has rank at least fourteen, including $S$ itself.

## The last semidefinite case

If $A_2(1,u)=0$ has a real point with a nonzero derivative in $u$, use the [two-quadric argument](fixed.md#the-graph-of-the-quotient). For clarity the equations are
$$
                   A(t,u)-v=0,\qquad B(u)+tv=0.
$$
At the given leading point take $t=1$ and $v=-Q_0(u)$. The gradients are independent by the $v$ entry. The rank bound for their leading pencil holds already on $u$. The extra equation has unit pivot and preserves smooth local points. Thus [Birch for the pair](fixed.md#two-classical-inputs) gives an integral solution.

We may therefore assume $L_*$ vanishes on $\ker S$, since otherwise $A_2(1,u)$ can be solved along this kernel with nonzero derivative. If the kernel is nonzero, its coordinates now occur only linearly with coefficients affine in $t$. Some such coefficient is not identically zero by activity. Choose a fixed integral $t$ keeping a nonzero coefficient and local fibre points at every prime. In detail, the absence of a common root of the three-minors of $Q_0+tS$ gives a fixed finite set outside which every $t$ works by a regular ternary block. At the finite set choose $t$ sufficiently close to local bases with smooth fibre points. For this integer $t$, split the kernel in a unimodular basis and use the gcd and CRT argument for a linear variable. This finishes the kernel case.

Thus $S$ is positive definite. Complete the square in $A_2$ by the rational shear $s=u+t b$ and rewrite (2) as
$$
          F=t\{S(s)+\delta t^2+\alpha t+\ell(s)+c_0\}+B(s),
                                                                    \tag{3}
$$
where $\ell$ is linear. Indeed $B(s-tb)-B(s)$ has a factor $t$ and contributes only terms of degree at most one inside the braces. All readings $t,s$ on $W$ are regular and span their joint affine space.

If $\delta<0$ there is a smooth leading point as above. If $\delta>0$, (3) is impossible on the honest rays with $|t|\longrightarrow\infty$. Such rays exist in a nonempty open set because $t$ is nonconstant. The positive definite part bounds $\|s\|^2+t^2$ up to a constant, and the terms $O(1+|t|+\|s\|)$ and $B(s)/t$ are too small to cancel it.

Only $\delta=0$ remains. On all those rays the same absorption now gives
$$
                  \|s\|^2\ll 1+|t| .
$$
Consequently the expression in braces, equal to $-B(s)/t$, stays bounded there. **It is constant on $W$**, by the normal-form argument. Call this rational constant $a_0$. If $\alpha=0$ we obtain bounded $s$ on the real points from the constant positive-definite quadratic level, contrary to spanning. Thus $\alpha\ne0$, and the honest readings satisfy
$$
 \alpha t=a_0-S(s)-\ell(s)-c_0,\qquad
 B(s)+\frac{a_0}{\alpha}\{a_0-S(s)-\ell(s)-c_0\}=0.                 \tag{4}
$$

The second equation is a single quadratic of rank at least fourteen by the pencil bound. Scale the $s$ coordinates if needed so the image of the original integer lattice in $(t,s)$ is a finite-index sublattice of the standard one, changing coefficients accordingly. At each prime there are integral local honest readings satisfying (4), and their $s$ values span. In particular we can choose them off the singular affine space of this quadratic. At the primes dividing the lattice index or any denominator in the formula for $t$, prescribe $s$ sufficiently close to these values to ensure the reconstructed pair belongs to the local lattice. This gives one full congruence coset by CRT. At all other primes no additional condition is necessary. On this coset use the quadratic argument above. A semidefinite part with no linear term on the radical would bound a nonconstant linear reading on the real points of $W$, impossible. An indefinite part gives Birch, and a linear radical gives the elementary congruence solution. This yields an integral $s$ in the coset, hence a lattice point $(t,s)$ solving (3). Reversing all coordinate changes proves the theorem. ∎
