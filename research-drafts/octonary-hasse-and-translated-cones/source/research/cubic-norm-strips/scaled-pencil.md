# Irreducibility of the sixteen-line cover at every smooth cubic in eight variables

## Theorem

Let $C=0$ be a smooth cubic in projective seven-space in
characteristic zero. For the
[polar construction](eight-section.md#the-polar-construction),
the first two [geometric tests](eight-section.md#sufficient-geometric-tests)
always hold. More precisely, at a general two-space $U$,

* the three linear conditions are independent, the determinant
  of the pencil is squarefree and the two binary restrictions
  are separable for every one of the sixteen lines,
* the cover of $U$ by these lines is geometrically irreducible,
* the product of the two binary discriminants is nonsquare
  in the function field of that cover over the algebraic
  closure of the ground field.

We work geometrically throughout. The argument uses a
specialization near a line on the cubic, without any
assumption that such a line is rational over the ground
field.

## The scaling

Choose a line $L$ as in [the triple contact lemma](triple-planes.md#lemma).
Use coordinates $(X,Y,Z)$ in groups of sizes $2,3,3$,
where $L$ is the $X$-space and $D_L$ is $Y=0$.
Write the terms of $C$ involving at least two $X$
coordinates as $B(X,X;Y)$. Here $B$ is symmetric in its
first two arguments, and $Y\mapsto B(X,X;Y)$ identifies
that coordinate space with all binary quadrics. Write
$Q_X(Z)$ for the terms of type $XZ^2$ and $G(Z)=C(0,0,Z)$.
The rest of the terms are of types
$XYZ,XY^2,Y^3,Y^2 Z,YZ^2$.

The ternary pencil $Q_X$ has squarefree determinant
and four transverse base points, none on $G=0$.
Put
$$
 u(X)=(X,r^2 JX,0),\qquad f(X)=B(X,X;JX)
$$
for a variable linear map $J$ and parameter $r$.
This gives the moving two-space $U$. The linear map
$J\mapsto f$ is onto the four-dimensional space of
binary cubics, since all binary quadrics times linear
forms occur. We have $r^{-2}C(u(X))=f(X)+O(r^2)$.
All order estimates below refer to regular functions
at $r=0$ or formal power series.

For $r\ne0$ parametrize $D_U$ by
$$
                    v=(x,r^2 y,r z)
$$
where $x,z$ are free and $y$ is determined by the
vanishing of the coefficient of $a^2b$ in
$C(a u(X)+b v)$, identically in $X$.
After division by $r^2$ these are linear equations
regular at zero with leading equations
$$
             B(X,X;y_0)=-2 B(X,x;JX).
$$
In particular the coefficient matrix is invertible at
zero, and $y=y_0+O(r)$ is linear in $x,z$. The coefficient
of $ab^2$ divided by $r^2$ is then
$$
       Q_X(z)+B(x,x;JX)+2B(X,x;y_0)+O(r)
                  =Q_X(z)-df_x(X)+O(r),                         \tag{1}
$$
by polarizing the displayed equation for $y_0$ in $X$.
Thus the limiting five-dimensional pencil is a direct
sum of the ternary pencil and the negative binary
derivative pencil of $f$.

For general $f$ the latter has two simple determinant
roots disjoint from the fixed three. Indeed the
determinant is a constant multiple of the binary
Hessian, with distinct roots for $s^3+t^3$ and its
coordinate changes. Therefore the scaled pencil has
simple determinant at $r=0$ and generically.
We analyze all sixteen lines of this limit.

## A rational parametrization of the incidence

Write $x=(s,t)$ and $Q_X=X_1 Q_0+X_2 Q_1$.
At a separable $f$ every common isotropic two-space
of the limit projects isomorphically to $x$.
Otherwise it contains $(0,w)$ with $[w]$ a common
point of the conics. Orthogonality says that all
its $z$-coordinates are multiples of $w$ by
transversality. It then also contains a nonzero
$(x,0)$ with $df_x=0$, a contradiction.

The two-space is thus a graph $z=A s+B' t$.
Equations (1) say at $r=0$ that
$$
             Q_0(As+B't)=f_s,\qquad Q_1(As+B't)=f_t .           \tag{2}
$$
Eliminate $f$. The only two conditions on $A,B'$
are equality of the cross derivatives, since compatible
quadratic gradients recover a unique homogeneous cubic
by Euler. Choose coordinates with
$Q_0=\sum c_i z_i^2,\ Q_1=\sum c_i\lambda_i z_i^2$,
all $c_i$ nonzero, all $\lambda_i$ distinct.
One may change the coordinates of $L$ first to make
$Q_0$ nonsingular. With $d_i=B'_i-\lambda_i A_i$
the equations become
$$
       \sum_i c_i A_i d_i=0,\qquad
       \sum_i c_i(\lambda_i A_i d_i+d_i^2)=0.                   \tag{3}
$$
Where at least two $d_i$ are nonzero these are
independent linear equations in $A$. This is an
irreducible family of dimension four. Exactly one
nonzero $d_i$ is impossible. The locus $d=0$ has
dimension three and cannot give a component dominating
the space of $f$.

Over the open of simple determinant and separable
$f$ the incidence is finite étale of degree sixteen
by [the line formula](pencil-lines.md#the-line-formula).
Every component there dominates the base. Consequently
(3) proves irreducibility over the function field of
$f$, and also over that of $J$, a purely transcendental
extension. Moreover the second restricted cubic divided
by $r^2$ has limit $f(x)$ on every graph. Indeed on
any orthogonal pair with coordinates $u,v$,
$$
                   C(v)-C(u(x))=C(v-u(x)).
$$
Here $v-u(x)=(0,r^2(y-Jx),rz)$, so the difference
is $r^3G(z)+O(r^4)$. This proves separability of
both generic restrictions.

The finite étale scheme of lines on the scaled pencil
over the power series ring in $r$ with coefficient
field the function field of $J$ has irreducible special
fiber, hence irreducible generic fiber. At $r\ne0$ it
is the actual cover pulled back to the moving $U$.
If the original finite étale cover on the good open
of the Grassmannian had more than one geometric component,
each would be open and closed and surject onto that
open. The pullback just found rules this out.
This proves the first test.

## Separating the two discriminants

The leading restrictions agree on each graph.
Nevertheless their discriminant product is nonsquare.
To see where the square class changes, make the first
binary cubic have a double root at $e=(1,0)$ and write
$$
                          f=a st^2+b t^3,\qquad a\ne0 .
$$
Continue to use $Q_0$ nonsingular. We first show that
(2) has a simple graph above this special $f$, even
though the determinant of the binary part now has
a repeated root.

Take a common conic point $[w]$ and put $A=\kappa w$
with $\kappa\ne0$. Use $Q_i(u,v)$ for the symmetric
bilinear forms polarizing the quadrics, normalized by
$Q_i(u,u)=Q_i(u)$. Choose
$z_0\in w^{\perp_{Q_0}}$ independent of $w$.
Then $c=Q_0(z_0)\ne0$ by nonsingularity and
$d=Q_1(w,z_0)\ne0$ by transversality.
The six equations in (2) are solved in order by
$$
\begin{aligned}
 Q_0(A)=Q_1(A)&=0,\\
 Q_0(A,B')=0&\ \Longrightarrow\ B'=\alpha z_0+\beta w,\\
 Q_0(B')=a&\ \Longrightarrow\ \alpha^2 c=a,\\
 Q_1(A,B')=a&\ \Longrightarrow\ \kappa\alpha d=a,\\
 Q_1(B')=3b&\ \Longrightarrow\
           \alpha^2 Q_1(z_0)+2\alpha\beta d=3b .
\end{aligned}
$$
The first pair has independent derivatives in the
two projective directions of $A$, and all successive
steps have nonzero derivative in their remaining
coordinate. Thus the Jacobian with respect to the six
graph entries is invertible. In particular this graph
deforms uniquely in formal parameters.

Let $J$ now move with one further parameter $\tau$,
adding $\tau s^3$ to $f$. For generic $\tau$ the
binary derivative pencil has distinct determinant roots
disjoint from those of $Q_X$. In fact at $X=(1,0)$
the binary determinant is $3\tau a$, and at $X_2\ne0$
the term independent of $\tau$ is $-a^2 X_2^2$.
The binary discriminant has derivative $-4a^3$ at zero.
The graph therefore lifts over the formal ring in
$r,\tau$ by the preceding Jacobian, and its generic
point lies over the good open of the original cover.

Write
$$
 F=r^{-2}C(u(x)),\qquad F'=r^{-2}C(v(x))
$$
in the two graph coordinates. The exact difference
identity above gives
$$
       F'=F+rG(As+B't)+O(r^2),\qquad F=f+\tau s^3+O(r^2),       \tag{4}
$$
where in the first expression the entries may be taken
at $r=0$ with their $\tau$ dependence. The equation
$\operatorname{disc}(F)=0$ is a smooth prime of the
formal ring, a graph $\tau=\tau(r)=O(r^2)$.
On it, by the binary discriminant differential,
$$
              \operatorname{disc}(F')=-4a^3 r G(\kappa w)+O(r^2).
$$
The coefficient is nonzero by the
[triple contact lemma](triple-planes.md#lemma).
It follows that the product of discriminants has order
one along this prime. Dividing the two original forms
by $r^2$ has no effect on the square class.

Finally, a square on the function field of the
geometric cover gives a square on this pullback.
Indeed on a basis chart of the good cover the
discriminant product is a unit, and a rational square
root of a unit on a normal variety is regular. The
cover is smooth there by étaleness. Basis changes
multiply the product by a square. Its pullback to
the fraction field of the formal ring would thus
be a square, contradicting the odd order. This
proves the second test.

## Verification

Run `python3 -B smooth_eight.py`. It verifies the
polar identities symbolically and counts all graphs
in (3) at five and seven, giving 685 and 2,611.
For the model
$$
  Q_0=z_1^2+z_2^2-2z_3^2,\qquad
  Q_1=z_1^2+3z_2^2-4z_3^2,\qquad
  f=2st^2+\tfrac43t^3
$$
it computes Jacobian determinant 256 at each of
the eight displayed simple choices of graph. This
is a check on (2) at the repeated determinant root,
where étaleness of the entire sixteen-line cover
cannot be used.
