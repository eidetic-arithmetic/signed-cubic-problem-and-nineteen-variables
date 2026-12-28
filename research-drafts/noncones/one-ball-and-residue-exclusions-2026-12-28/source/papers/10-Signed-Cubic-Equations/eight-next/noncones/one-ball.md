# The entire rational image of an affine cubic in eight variables

**Jason Gray and Nick Etz · Eidetic Arithmetic**

28 December 2026. Research manuscript with OpenAI Codex assistance. We use [the graded criterion](quadratic-window.md#exactly-which-quadratics-admit-an-anisotropic-extension) and [the homogeneous Hasse theorem](../cones.md#theorem-2). The extra assertion here is uniqueness of the missing set, including its dependence on the coefficients. The local result holds over every finite extension of every $\mathbf Q_p$.

## At most one missing ball per prime

Let $k$ be a number field without a primitive cube root of unity. Write
$$
           P(x)=C(x)+Q(x)+L(x),\qquad x\in k^8
$$
with homogeneous terms of degrees three, two and one. A constant translates all the sets below. Suppose $C$ is geometrically integral with zero translation radical. This includes **every anisotropic octonary top**, since a radical, a linear factor over $k$ or a triple of conjugate linear factors would give a nonzero zero.

**Theorem 1.** One can compute a finite set $S$ of finite places and one ball $B_v=b_v+\mathfrak p_v^{r_v+1}\mathcal O_v$ at each of them such that
$$
       P(k^8)=\{b\in k:\ b\notin B_v\text{ for every }v\in S\}.        \tag{1}
$$
The integer $r_v$ can be negative. In (1) $S$ is contained in the places of anisotropy of $C$. If $C$ has a nonzero $k$-zero there is even one affine $k$-line on which $P$ takes every value with degree one.

Over a completion $K$ where $C$ is anisotropic, one can hold $Q$ fixed while letting **all nine coefficients** $(L,b)$ vary. The excluded pairs for the value equation $P=b$ are empty or a **single coset of a full lattice in $K^9$**, computed below. When nonempty, the ball exponent for a fixed linear part depends only on $C,Q$. The description applies to singular anisotropic tops.

Over $\mathbf Q$ each nonempty $B_p\cap\mathbf Z$ is one residue class, allowing modulus one. Thus the **entire set of integers represented rationally** is obtained by deleting at most one class per listed prime. The corresponding integral local assertion with the arguments restricted to $\mathbf Z_p$ requires an additional bounded test. We give it below. No unrestricted integral Hasse principle is assumed.


## Only one ternary completion

Work with an anisotropic $C$ over $K$. Use the basis, weights $\sigma_i$, binary weight $\beta$, lattice $\mathcal B$ and map $\rho$ of [the missing coefficient](quadratic-window.md#the-missing-coefficient). Write $v$ for the normalized valuation and $\pi$ for a uniformizer.

Over the residue field let $f$ be the reduced binary cubic. In a fixed basis of its plane, prescribe a binary quadratic $q$ as coefficient of $s$ in an anisotropic ternary cubic extending $f$. There is **exactly one** such ternary polynomial if $q$ has nonzero class modulo the binary polars, and none otherwise.

Indeed over the splitting field write $f=a_1a_2a_3$ with pairwise nonproportional linear factors. Every anisotropic ternary cubic over the finite field is a scalar multiple of the norm from its cubic extension. Its factors restrict to the given three, in some order and up to scalars, whose product is fixed by $f$. Reorder and rescale to write the extension as
$$
                     \prod_{j=1}^3(a_j+u_j s).
$$
Comparing $q$ determines **all three** $u_j$ by independence of the three pair products. Thus it also determines the coefficients of $s^2$ and $s^3$. Existence for the stated class is [the restricted norm isomorphism](quadratic-window.md#the-missing-coefficient). This argument works with polynomial coefficients also in characteristics two and three.

## A single coset for the nine lower coefficients

Write
$$
 G_{L,b}(x,t)=C(x)+tQ(x)+t^2L(x)-b t^3 .
$$
An excluded pair is exactly one for which $G_{L,b}$ is anisotropic, since $C$ already is. Find $a\ne0,z$ such that
$$
            B=a Q+D_z C\in\mathcal B,\qquad \rho(B)\ne0.             \tag{2}
$$
If none exist there are no excluded pairs. Otherwise use the [construction of an extension](quadratic-window.md#exactly-which-quadratics-admit-an-anisotropic-extension) to find one excluded pair $(L_0,b_0)$.

**Use this same $a,z$ for every excluded pair.** Let $(z',a')$ be a weight-$\beta$ completing vector obtained from any other anisotropic extension. The quadratic classes of $B$ and $B'=a'Q+D_{z'}C$ are both primitive in the image of $\mathcal B$ modulo the polar space, since $\rho$ kills the polars there. Hence $\theta=a/a'$ is a unit. We have
$$
                D_{z-\theta z'}C=B-\theta B'\in\mathcal B .
$$
The [polar lemma](quadratic-window.md#the-missing-coefficient) gives $v(C(z-\theta z'))/3\ge\beta$. Thus replacing $(z',a')$ by $(z,a)$ preserves the weight and independence in the missing grade. It scales the new residue vector by a unit and adds an old vector of that grade.

For the increments $\ell=L-L_0$, $d=b-b_0$ the change under $(x,t)=(X+sz,as)$ is
$$
           s^2 a^2\ell(X) +s^3a^3\big(\ell(z/a)-d\big).
$$
Put $m=-v(a)$ and $r=3m+3\beta$. Then the exact conditions for exclusion are
$$
 \begin{aligned}
 v(\ell_i)&\ \ge\ 2m+\lfloor 2\beta+\sigma_i\rfloor+1
                                    &&(1\le i\le8),\\
 v\big(d-\ell(z/a)\big)&\ \ge\ r+1 .&
 \end{aligned}                                                       \tag{3}
$$
Here $\ell_i$ are in the adapted basis. For the first line the coefficient bound requires order at least $2\beta+\sigma_i$ after the change. This bound is integral exactly for $\sigma_i=\beta$, where the unique ternary completion forces agreement through that order as well. The same uniqueness gives the last condition. Conversely these inequalities preserve all coefficient bounds and all three anisotropic reductions. This proves both directions and the full lattice assertion. In particular, for each $L$ satisfying the first line the missing ball for $b$ has centre
$$
                         b_0+(L-L_0)(z/a)
$$
and exponent $r+1$. At every value inside it the maximal order of $P(x)-b$ over $K^8$ is $r$, attained throughout the [same translated valuation lattice](quadratic-window.md#exactly-which-quadratics-admit-an-anisotropic-extension). There is no iteration over possible values.


## From the completions to rational values

If $C$ is anisotropic over $k$, a nonzero $k$-point on $G_{L,b}=0$ necessarily has $t\ne0$. By [Theorem 2 for homogeneous forms](../cones.md#theorem-2) such a point exists exactly when there are nonzero points over all finite completions. This last condition is automatic at a place where $C$ has a nonzero zero, by taking $t=0$ there. The remaining places give exactly (3). Only finitely many require consideration, effectively, by geometric integrality and the finite-field estimate outside the bad reduction list. At each of the others the anisotropy test terminates, by finding a smooth local point or excluding all primitive zeros at finite depth. Indeed a nonzero singular zero gives a smooth point by projection since the radical is zero. Adapted bases and the elimination in (2) can use elements of $k$, by openness and ordinary elimination over a discrete valuation ring. This proves the claim in this case.

If $C$ has a nonzero $k$-zero, the smooth $k$-points are dense by [projection or Kollár's theorem](../cones.md#theorem-2). Choose one $u$ at which $D_u C$ does not vanish on $\ker dC_u$. Such points form a nonempty open. Otherwise at a general point the second fundamental form would vanish, so the Gauss map would have zero differential. In characteristic zero its image would be a single point and the hypersurface would be contained in a hyperplane, which is impossible. Choose $w$ in the affine hyperplane $dC_u(w)=-Q(u)$. On the line $w+hu$ the coefficient of $h^2$ is zero, and the linear coefficient is
$$
                     D_u C(w) + dQ_u(w)+L(u).
$$
Its quadratic part on the hyperplane is nonzero by choice of $u$. Choose $w$ there with nonzero linear coefficient. This proves the last assertion and gives an effective line by enumeration. Denominators of this line matter for integral inputs.

## What happens with integral arguments

Take the hypotheses of [the quadratic window](quadratic-window.md#the-classification) over $\mathbf Q$, with $C,Q,L$ integral. Compute a single $M_C$ from $C$ only. Then, simultaneously for every $Q,L$,
$$
 \begin{split}
    \mathbf Z\cap\bigcap_p P(\mathbf Z_p^8)
     &=\{b\in\mathbf Z:\ b\bmod M_C\in P((\mathbf Z/M_C)^8)\}\\
     &\hspace{14mm}{}\cap P(\mathbf Q^8).                            \tag{4}
 \end{split}
$$
Indeed multiply the prime powers from [the bounded test (8)](quadratic-window.md#the-extra-precision-is-determined-before-the-affine-terms-arrive). For anisotropic $C$ the remaining homogeneous tests are precisely (1), and for isotropic $C$ all pass. In particular after the bounded test **all further exclusions** for a given $L$ cost at most one residue class at each bad prime, with both the centre and the depth explicitly given by (3). An intersection with the integer lattice of the excluded pairs in (3) is empty or one coset of a finite-index sublattice of $\mathbf Z^9$.

The same argument computes the exact images on every fixed full rational lattice coset by change of variables and clearing denominators. The image over the integers lies in (4). Equality in the unrestricted case would be a global theorem, going beyond the [known approximation cases](quadratic-window.md#where-the-local-modulus-gives-a-global-decision). In particular (4) alone supplies neither a bound for a first integral point nor a reduction of its search to seven variables.

## Exact checks

[MissingCoefficient.lean](MissingCoefficient.lean) proves independence and spanning of the three products, polar injectivity, the integer order bounds for the centre and the scaling calculation. [The finite checker](check_quadratic_window.py) exhausts every binary quadratic and every linear and constant completion for one restricted cubic norm at each of $2,3,5,7$. There are respectively $4,18,100,294$ admissible quadratics and **exactly one** completion per admissible quadratic. It also exercises all three positions of the missing grade. The finite-field norm classification, the valuation lemma and the global arithmetic are used in the mathematical proof.

GPT-6.2 Sol developed both Lean files and the two checkers. [OneBall.lean](OneBall.lean#L197) proves uniqueness after normalization and permutation of the factors in a splitting field, and [the affine shear](OneBall.lean#L244) over a commutative ring. Both modules passed Lean 4.36 and leanchecker. [The boundary checker](check_one_ball.py) uses 648 exact shear and order checks and 81 integral roots on the individual coefficient boundaries at $2,3,5$.

## Prescribing the holes over the integers

Here the [five plus three theorem](split.md#theorem) makes (1) exact **over the integers**. Fix any nonempty finite set $S$ of primes and choose $j_p\in\{0,1,2\}$ for each of them.

**Theorem 2.** There is a single effectively constructed integral homogeneous cubic $U(x,y,z,d)$ with $x,y$ triples, $z$ a pair and $d$ scalar. Both $U$ and its section $C=U|_{d=0}$ are projectively smooth and anisotropic over $\mathbf Q$. For every integer $d\ne0$,
$$
       U(\mathbf Z^3,\mathbf Z^3,\mathbf Z^2,d)
            =\{b\in\mathbf Z:\ v_p(b)\le 3v_p(d)+j_p\quad(p\in S)\}. \tag{5}
$$
At $d=0$ the image is $\mathbf Z$, with only the origin over zero. At every represented pair $(d,b)\ne(0,0)$ integral solutions are Zariski dense, with approximation at any finite list of smooth integral local points.

In particular for arbitrary $e_p\ge1$ and residues $b_p\bmod p^{e_p}$, one affine cubic in eight variables has integer image precisely
$$
        \mathbf Z\ \setminus\ \bigcup_{p\in S}
                               (b_p+p^{e_p}\mathbf Z).               \tag{6}
$$
Use $j_p\equiv e_p-1\bmod3$, $v_p(d)=(e_p-1-j_p)/3$ and add a constant matching the $b_p$. In each of the $3^{|S|}$ choices of grades the top stays fixed for all depths. The empty list is realized using $d=0$ for any nonempty list.

### The three blocks

Take
$$
                        U=A(x)+B(y)+H(z,d).
$$
At each $p\in S$ assign the three weights $0,1,2$ bijectively to $A,B,H$ with $H$ assigned $j_p$. For weight $i$ require divisibility of the coefficients by $p^i$ and require the reduction after division to be the norm from $\mathbf F_{p^3}$ in a basis. These are finite congruences. For $H$ the binary restriction of the reduced norm is automatically anisotropic. Require each ternary block smooth projectively in characteristic zero and the binary restriction separable. These open conditions hold simultaneously by Zariski density of any full coefficient progression, since diagonal sums of cubes show geometric nonemptiness. They make $U,C$ projectively smooth by disjointness of the blocks.

Choose $A$ first. At each $q\notin S$ with $q\le12$ or bad projective reduction for $A$, additionally prescribe $B\equiv y_1^2 y_2\bmod q$. There are only finitely many such $q$ and the smoothness open in characteristic zero is unchanged. Thus at every $q\notin S$ one of $A,B$ represents every residue smoothly. This is immediate at the prescribed $q$. Otherwise $A=0$ has a smooth projective point by the Hasse bound. A separable binary restriction exists because its discriminant as a polynomial of the two spanning vectors is nonzero by transversality of a general line and has degree at most twelve, less than $q$. For any nonzero target, the plane cubic equating that restriction to the target times a cube is smooth. The Hasse bound gives more than three points, hence an affine one. Euler's identity supplies smoothness on the affine level. This gives every required local integral point outside $S$ by Hensel, holding the other slots fixed arbitrarily.

### The exact levels at the prescribed primes

Write $\nu$ for minimum entry valuation and put $i_p,i'_p$ for the weights of $A,B$. At $p\in S$ we have over the whole local field
$$
 v_p(U)=\min\{3\nu(x)+i_p,\ 3\nu(y)+i'_p,\
                      3\min(\nu(z),v_p(d))+j_p\}.                   \tag{7}
$$
Indeed each norm reduction is anisotropic and the possible orders in different blocks are distinct modulo three. This proves both anisotropies and the necessity in (5). It also forces **every local field solution** for integral $b,d$ to have integral coordinates.

Fix $d\ne0$. Zero is an excluded value by (7), so the unique missing ball of Theorem 1 is centred at zero. Its last attained order is $3v_p(d)+j_p$ by (7), taking $x=y=z=0$. Thus (3) proves sufficiency at this prime. Equivalently take the completing vector in the $d$ direction with scalar $1/d$, with no translation. At $d=0$ the quadratic part vanishes, so (2) is impossible and every value occurs locally.

All these integral local points can be taken smooth when $(d,b)\ne(0,0)$. By [the singular alternative in (8)](quadratic-window.md#the-extra-precision-is-determined-before-the-affine-terms-arrive), otherwise the level would be a translated homogeneous cone. At $d\ne0$ its quadratic part cannot be a polar, since the value zero is excluded and (2) holds. At $d=0$ every nonzero value is smooth by Euler.

Finally group the variables as the **five** $(x,z)$ with term $A(x)+H(z,d)-b$ and the **three** $y$ with term $B(y)$. The quinary top $A(x)+H(z,0)$ is smooth projectively, so the condition on rational singular vectors in [the split theorem](split.md#theorem) is vacuous. The full top has zero radical and no rational zero direction by (7). The split theorem gives the integral points, density and approximation asserted. At the origin level (7) already settles the question. This finishes (5) and (6).
