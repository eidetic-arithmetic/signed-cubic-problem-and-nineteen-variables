# Finite witnesses for the rational integers in totally real rings of integers

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The scale family](scale.md#the-two-levels) · [Approximation](approximation.md#the-arithmetic-contrast) · [Checks](check_real_witnesses.py)

## One polynomial for a fixed totally real field

[Effective construction and short witnesses](effective-witnesses.md#effective-choice-and-a-prescribed-exponent) makes the field-dependent choices algorithmic and bounds every logarithmic witness height by any prescribed positive power of the integer input size in absolute value, up to a constant.

**Theorem.** For each totally real number field $K$ there is a polynomial
$D(X,\mathbf Z)$ over $\mathbf Z$ of degree at most four with the following properties.

* For $x\in\mathcal O_K$ the set of solutions of $D(x,\mathbf z)=0$ in $\mathcal O_K$ is finite. It is nonempty exactly when $x\in\mathbf Z$.
* For every $x\in\mathbf Z$ at least one complete tuple $\mathbf z$ belongs to $\mathbf Z^m$.

Thus **the same polynomial** works with finite fibres over every unital subring of $\mathcal O_K$. Its coefficients and number of variables may depend on $K$. For any finite list of totally real number fields one can take their compositum. No uniformity in fields of bounded degree is asserted.

The [field and subring definitions of Bhargava–Burungale, Theorem A and Corollary 1.1](https://arxiv.org/pdf/2612.08971v2#page=2) give ordinary existential definitions. The issue here is the number of witnesses. Clearing common denominators can leave infinitely many. The [Miller–Shlapentokh finite-fold result](https://arxiv.org/abs/1706.03302) uses polynomial rings. Here every witness is a constant algebraic integer.

The argument uses the [first difference of the elliptic height in OpenAI's single-fold proof](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/elliptic.tex#L288-L330). In higher rank we take differences along a basis in **both** directions. This bounds the whole Mordell–Weil vector. One lower difference forces it to be large. We apply the resulting two bounds to a Pell equation with one large real conjugate. Its index then controls even the size of the freely chosen Pell parameter.

## Finite witnesses for inequalities and norm comparisons

First work in a fixed totally real field $L$ of degree $d$ with coefficients in $R=\mathcal O_L$. Write $N$ for its field norm and $s\preceq t$ for the weak inequality at every embedding. We use finite systems of polynomial equations. A disjunction uses idempotent selectors summing to one, with **all** variables of unselected branches set to zero. Every inequality below has finitely many auxiliary tuples for fixed arguments.

**Positivity.** There are finitely many totally positive $g_j\in R$ such that
$$
                    0\preceq s\quad\Longleftrightarrow\quad
          s=\sum_j g_j\sum_{\nu=1}^4 z_{j\nu}^2.                  \tag{1}
$$
Indeed a nonzero such $s$ is totally positive. By Dirichlet's unit theorem one can multiply $s$ by a square of a unit so that the ratio of its largest to its smallest embedding is bounded by a constant of $L$. This follows by rounding the centered logarithms in the lattice of logarithms of squared units. The balanced directions form a compact subset of the interior of the positive cone on the unit sphere. Cover them by finitely many interiors of simplicial cones with totally positive rays in $R$, using the density of rational directions for the lattice $R$. In each cone any lattice element is a nonnegative integer sum of its integral ray generators and a lattice point in their bounded half-open parallelepiped, by subtracting integer parts of coefficients. Use all these rays and nonzero remainders for $g_j$. Apply four squares to each multiplicity and absorb the inverse unit into the square variables. Thus the balancing unit never enters (1) as a free witness. Conversely (1) gives the inequalities, and bounds each variable at every embedding. Bounded boxes meet $R$ in finite sets.

Weak inequalities at any single embedding also have finite witnesses. Take the union over the possible signs at the other embeddings, multiplying by a fixed element of $R$ with the chosen sign pattern before applying (1). Such elements exist by weak approximation and clearing integer denominators.

For $s\ne0$ use
$$
                      1\preceq s^2z^2\preceq C(1+s^2).
$$
With $\rho$ a sup-norm covering radius of $R$, round the vector with entries $1/\sigma(s)+(\rho+1)\operatorname{sgn}(\sigma(s))$ to $R$. A fixed positive integer $C$ suffices. The bounds exclude zero and leave finitely many $z$ for nonzero $s$.

**Norm comparison.** For totally positive $S,T\in R$ write $S\triangleleft T$ for the system
$$
                         u u'=1,\qquad u^2S\preceq C_0 T.
$$
Choose the fixed integer $C_0$ by the same unit rounding applied to $S/T$. Then
$$
          N(S)\le N(T)\quad\Longrightarrow\quad S\triangleleft T
            \quad\Longrightarrow\quad N(S)\le C_0^d N(T).        \tag{2}
$$
The displayed inequality bounds $u$ at all embeddings, and $u'$ is determined. The norms in (2) occur only in the proof.

## Integral coordinates for the elliptic height

Use $E\colon y^2=x^3-25x$ and $T_1=(25/4,75/8)$, of infinite order by Nagell–Lutz. Extend $T_1$ to a basis $T_1,\ldots,T_r$ of $E(L)\otimes_{\mathbf Z}\mathbf R$ consisting of points of $E(L)$, using Mordell–Weil. Only finitely many field constants are used. We need no rank stability.

For $z\in L$ take $A,B,U,V\in R$ with
$$
   z=A/B,\qquad B\ne0,\qquad AU+BV=m,\qquad H=A^2+B^2,
   \qquad 1\preceq C_1 H,\qquad U^2+V^2\preceq C_2 H .          \tag{3}
$$
Here $z$ denotes a fraction throughout. We clear denominators in all equations involving it. The positive integers $m,C_1,C_2$ can be chosen once, as follows.

Scale an integral pair for $z$ so its coordinate ideal is one of a fixed finite list of integral ideal class representatives. Choose $m$ lying in every representative. Scale by a unit so all conjugates of $H$ are comparable. Since $N(H)\ge1$ this gives the lower bound in (3) with a fixed $C_1$. Start with any Bézout solution for $m$. At each embedding its vector differs from the real minimum-length solution $m(A,B)/H$ by a real multiple of $(B,-A)$. Round this vector of real multipliers to a single element of $R$ and subtract the corresponding multiple of $(B,-A)$. The new squared length is at most $m^2/H+\rho^2 H$, so a fixed $C_2$ suffices.

Conversely every pair in (3) has $(m)\subseteq(A,B)\subseteq R$. Hence for the absolute logarithmic height $h$,
$$
                            \log N(H)=2d\,h(z)+O(1).             \tag{4}
$$
Indeed at each real place $H$ lies between the squared maximum and twice that maximum. The common ideal has norm at most $m^d$. For bounded $h(z)$ the product bound (4) and the individual lower bounds in (3) bound every embedding of $H$. Thus all the coordinates and auxiliaries in (3) have only finitely many possibilities.

Take a point $P$ with finite $x(P)$ different from all $x(T_i)$. Use (3) for $x(P)$ and $x(P\pm T_i)$, writing $H,H_{\pm i}$ for the resulting quantities. These are polynomial conditions over $R$. For the central point use the additional coordinate $W=B^2y(P)$, satisfying
$$
                           W^2=A^3B-25AB^3.
$$
It belongs to $R$ by integral closedness and fixes the sign of the ordinate when used in the addition formulas. Impose the equations for the translated fractions by the slope formula with nonzero denominators, clearing also the fixed field denominators. No independent affine coordinates in $L$ are quantified. For the Néron–Tate height normalized by $h(x(P))=2\widehat h(P)+O(1)$, (4) gives
$$
 \begin{aligned}
   \log N(H)&=4d\,\widehat h(P)+O(1),\\
   \log N(H_{\pm i})-\log N(H)
        &=\pm8d\,\langle P,T_i\rangle+4d\,\widehat h(T_i)+O(1).
 \end{aligned}                                                    \tag{5}
$$
Here the pairing is the polarization of $\widehat h$ with $\langle P,P\rangle=\widehat h(P)$. We use the standard bounded height difference and positive definiteness modulo torsion (Silverman, *The Arithmetic of Elliptic Curves*, Chapter VIII, §9).

## Both bounds on the Pell index

Fix a real embedding $\sigma_1$. Take $a,X,Y\in R$ and require
$$
 t=\sigma_1(a)\ge t_0,\qquad
 |\sigma(a)|\le\tfrac12\quad(\sigma\ne\sigma_1),\qquad
                       X^2-(a^2-1)Y^2=1.                         \tag{6}
$$
Here $t$ is real notation used only in the proof and the first two tests use the one-place inequalities above. The integer $t_0$ will be sufficiently large.

**Index lemma.** Define $X_j(a),Y_j(a)$ by the formal power
$$
       (a+\sqrt{a^2-1})^j=X_j(a)+Y_j(a)\sqrt{a^2-1}
                         \qquad (j\in\mathbf Z).
$$
In (6) one has $Y=Y_k(a)$ for some signed integer $k$, and $Y\equiv k\bmod(a-1)R$.

Indeed write $\alpha=t+\sqrt{t^2-1}$ and evaluate the given norm-one element at $\sigma_1$ with the positive square root. Divide by the power of the formal unit with exponent nearest to the logarithm of the absolute value in base $\alpha$. The reduced real value and its inverse both have absolute value at most $\sqrt\alpha$. The new coefficient of the square root therefore has absolute value at most $\sqrt\alpha/\sqrt{t^2-1}$ here and at most $2/\sqrt3$ at each other embedding by its norm-one equation. For large $t_0$ their product is below one. This integral coefficient vanishes and the reduced element is $\pm1$. Absorb the overall sign in the index of $Y$, using $Y_{-j}=-Y_j$. Reduction at $a=1$ gives the congruence, since $(1+\epsilon)^k=1+k\epsilon$ when $\epsilon^2=0$.

Write $S=1+a^2$ and $B_*=1+Y^2$. Impose (3) and its point conditions as above, and the following tests with a fixed positive integer $b$ as follows.
$$
 \begin{aligned}
     H S &\triangleleft H_{+1},\\
     H_{+i},\,H_{-i} &\triangleleft H S^b\qquad(1\le i\le r),\\
     B_* &\triangleleft H^b,\qquad H\triangleleft B_*^b .
 \end{aligned}                                                     \tag{7}
$$
For the middle row both comparisons are imposed for every $i$. We will choose $b$ before $t_0$.

In every solution $\log N(S)=2\log t+O(1)$. By (2) and (5), the first row forces $\langle P,T_1\rangle\gg\log t$ for large $t$. The next bounds $|\langle P,T_i\rangle|\ll\log t$ for **every** $i$. Since the $T_i$ span and the pairing is positive definite on the real vector space, these two bounds imply
$$
                 \widehat h(P)\asymp(\log t)^2,\qquad
                 \log N(B_*)\asymp(\log t)^2,                     \tag{8}
$$
the second by the last row. The other conjugates of $Y$ are bounded by $2/\sqrt3$. At the first embedding, for $k\ne0$,
$$
              |\sigma_1(Y)|=
              \alpha^{|k|-1}\frac{1-\alpha^{-2|k|}}{1-\alpha^{-2}} .
$$
The lower bound in (8) excludes $k=0$. It follows that
$$
                               |k|\asymp\log t .                   \tag{9}
$$
In particular the size of $a$ is bounded once the index is known. This is the use of the lower bound.

## Forcing the input and counting all witnesses

For the input $x\in R$ impose two more conditions
$$
                   (1+x^2)^2\triangleleft S,\qquad
                         x-Y=(a-1)q,\quad q\in R.                 \tag{10}
$$
By (2), $N(1+x^2)\ll t$. The congruence makes $x-k$ a multiple of $a-1$. Yet by Cauchy–Schwarz at each embedding and (9),
$$
   |N(x-k)|\le N(1+x^2)^{1/2}(1+k^2)^{d/2}
      \ll \sqrt t\,(\log t)^d
      < (t-1)2^{1-d}\le |N(a-1)|
$$
for all sufficiently large $t_0$. Thus $x=k\in\mathbf Z$. For fixed $x$ the bound (9) now bounds $t$, so there are finitely many $a$. The Pell solutions at this index and the quotient $q$ have finitely many choices. By (8), (5) and (3) all the point coordinates and their Bézout witnesses range over finite sets. The unit and inequality witnesses are finite for fixed arguments by (1)–(2). This accounts for the complete tuple.

**Completeness and order of choices.** Fix $\lambda\in R$ with $\lambda_1=\sigma_1(\lambda)>1$ and $|\sigma(\lambda)|<1$ elsewhere. For $d>1$ use Dirichlet's unit lattice in the open cone of these logarithmic signs and square the unit. For $d=1$ take $\lambda=2$. Given $x=n\in\mathbf Z$, set $j=|n|$, $a=\lambda^j$, $Y=Y_n(a)$, $X=X_n(a)$ and $P=[Mj]T_1$. For all large $j$ the point avoids the finite exceptional list. Choose a fixed integer $M>0$ with $8dM\widehat h(T_1)>2\log\lambda_1$. Then (5) gives the first comparison in (7) already with the exact norm inequality for large $j$. All translated differences are $O(j)$, while
$$
   \log N(S)=2j\log\lambda_1+O(1),\quad
   \log N(H)=4dM^2\widehat h(T_1)j^2+O(1),\quad
   \log N(B_*)=2j^2\log\lambda_1+O(j).
$$
Choose $b$ large enough for every remaining exact norm comparison in (7) for large $j$. Both tests in (10) follow from exponential growth and the index congruence. With this $b$ fix $t_0$ large enough for soundness. All sufficiently large $|n|$ now have witnesses. Add the finitely many missing small integers by a disjunction of equalities, zeroing inactive variables. This proves the assertion over $R$ with coefficients in $R$.

## Integer coefficients and simultaneous subrings

Take $L$ to be the Galois closure of $K$, which is totally real. Fix an integral basis $\omega_1,\ldots,\omega_d$ of $R$. In each equation of the preceding system substitute
$$
                         z_j=\sum_i\omega_i Z_{ji}
$$
for every witness, leaving the input $x$ unchanged. Expand the polynomial in this basis and impose all $d$ coefficient equations over $\mathbf Z$. For an integer input a witness in $R$ supplies ordinary integer coordinates.

Conversely, given a solution in $R$ of the expanded equations, for **each** $\tau\in\operatorname{Gal}(L/\mathbf Q)$ the tuples $\sum_i\tau(\omega_i)Z_{ji}$ solve the system with coefficients conjugated by $\tau$ at the same input $x$. Applying $\tau^{-1}$ gives the original system at $\tau^{-1}(x)$. The identity embedding forces $x\in\mathbf Z$. For each $\tau$ only finitely many recombined tuples are possible. Since the embeddings matrix $(\tau(\omega_i))$ is invertible, only finitely many complete coordinate tuples are possible. This last argument prevents the unbounded kernel of a single recombination from entering the witness count.

Use product gates to reduce the integer equations to quadratics and sum their squares. The gates are determined by their inputs, and one real embedding suffices for equivalence to the quartic. Restriction to any unital subring of $\mathcal O_K$ retains the ordinary integer witnesses and preserves finiteness. This completes the theorem.

## Computably enumerable sets and the fixed cubic

By [OpenAI's single-fold theorem over the naturals](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/main.tex#L41-L60), any c.e. relation on natural tuples now has a finite-fold definition over all these subrings simultaneously. Require every natural variable to pass the integer test and to be a sum of four squares. Four squares give ordinary integer witnesses, and all representations of a fixed integer in $R$ are finite in number by the real bounds. Signed integer arguments can be split into nonnegative parts with product zero. In particular every c.e. subset of $\mathcal O_K^s$ in integral basis coordinates has a finite-fold Diophantine definition with coefficients in $\mathcal O_K$, by introducing its unique signed integer coordinates.

Use this finite system for the input and witnesses in [the product circuit](scale.md#homogeneous-reports-and-the-scale). For a fixed totally real $K$ and any c.e. set $A\subseteq\mathbf N$, **one** integer family $F=1,\ Q_n=0$ has finite solution sets over every unital subring of $\mathcal O_K$, nonempty precisely for $n\in A$. Indeed the [scale identity](scale.md#homogeneous-reports-and-the-scale) forces $0<\sigma(y)\le1$ at every embedding for a solution, so the nonzero integral norm forces $y=1$. The table and residual equations are then exact, and each accepted tuple has its determined lift. The same holds for $Q_n\succeq0$. The [approximation conclusions](approximation.md#the-arithmetic-contrast) continue to apply. The finite-fibre assertion uses integrality throughout and gives no such conclusion over the field $K$.
