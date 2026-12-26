# Planes with triple contact along a line on a smooth cubic sixfold

## Lemma

Let $X:C=0\subset\mathbb P^7$ be smooth over an
algebraically closed field of characteristic zero and
write $C(x)=T(x,x,x)$ with $T$ symmetric. For a general
line $\mathbb P(L)\subset X$ the following hold.

1. The three equations $T(L,L,-)=0$ are independent,
   with common kernel $D$ of dimension five.
2. On $W=D/L$, of dimension three, the pencil
   $T(l,w,w)$ for $l\in L$ has three distinct
   determinant roots. The two conics have four
   transverse intersection points.
3. At every one of these four points $[w]$ a lift
   to $D$ has $C(w)\ne0$.

Indeed the four plane sections given by $L$ and
such a point cut out the same line with multiplicity
three. The statements concern a **geometric** line,
with no rationality requirement on $L$.

## Lines and planes

Use vector dimensions for subspaces. Lines exist by
taking a point of $X$ and intersecting the tangent
quadric and cubic on the projective five-space of
directions there. At any line the quadrics
$T(-,l,l)$ on $L$ obtained from complementary vectors
are base-point-free by smoothness. They contain two
coprime quadrics, whose products by linear forms span
all binary cubics by absence of a linear syzygy.
These products give the first variations of the
restriction of $C$. Thus the variety of lines is
smooth of dimension $12-4=8$.

We use the finite map on ambient projective space
given by $v\mapsto T(v,v,-)$, finite since there
are no base points and the pullback of $\mathcal O(1)$
is ample. The locus where $T(v,-,-)$ has rank $r$
has dimension at most $r-1$. Indeed the projective
differential has rank $r-1$ and the map on each
irreducible component is generically separable onto
its image. If the rank of the three equations in
part 1 is less than three, a nonzero binary quadratic
tensor on $L$ in their kernel factors as $v v'$.
The two factors are independent since there are no
base points. Such ordered projective pairs have
dimension at most $(r-1)+(8-r-1)=6$ on each rank
stratum, by $T(v,v',-)=0$. This proves part 1.

We next bound the dimension of the variety of
**planes** on $X$ by five. Let $\mathbb P(A)$ be
such a plane. Write $N$ for the span in the dual
ambient space of $T(a,a,-)$ for $a\in A$, and
$D_A=N^\perp$. The system of quadrics on $A$
obtained from the complementary vectors is
base-point-free, of dimension $\dim N\ge3$.
If this dimension is at least four, products by
linear forms span all ternary cubics. To see this
directly, a functional annihilating the products
would be a symmetric cubic tensor whose contractions
all annihilate the given system of quadrics.
The latter annihilator has dimension at most two.
A nonzero such tensor therefore uses at most two
variables. In one variable its contractions include
a nonzero square. In two essential variables the
contractions span a binary pencil containing a square
over the algebraic closure, by the binary determinant.
Either square gives a base point, a contradiction.
Thus the tangent dimension is $15-10=5$ in this case.

In dimension three for the system of quadrics, there
are three quadrics with no common projective zero.
They form a regular sequence in three variables,
hence have no linear syzygy. As in the
[rank-two calculation for lines](polar-avoidance.md#rank-two-without-mixed-terms)
every infinitesimal motion of the plane in $X$ then
has values in $D_A/A$. The tangent dimension is
$3(5-3)=6$. If a component had dimension six, at
a general smooth point of its reduction the rank
would be three and **every** element of
$\operatorname{Hom}(A,D_A/A)$ would be an allowed
motion preserving that rank.

In particular take a motion $a\mapsto \ell(a)w$
with $w\in D_A$. For $z\in D_A$ the initially
zero quadric $T(a,a,z)$ must have derivative in
the old three-dimensional system. This follows
by lifting $z$ in the kernel bundle of the
constant-rank map. Thus every
$\ell(a)T(a,w,z)$ belongs to that system.
If the linear factor $T(a,w,z)$ were nonzero the
system would consist of all its linear multiples
and have a base line. Hence $T(A,D_A,D_A)=0$.
Now the derivative of $A\mapsto N$ is zero, since
the variations of all $T(a,a,-)$ annihilate $D_A$.
But this map has finite fibers by the ambient
finite map. Each plane is a component of the
preimage of the projective plane $\mathbb P(N)$.
The zero derivative contradicts generic separability
on a six-dimensional family. This proves the bound.

Each plane contributes a two-dimensional family of
lines. Since $5+2<8$, a general line lies in no plane
on the cubic.

## The four transverse directions

Over the rank-three open of the line variety,
the planes containing $L$ on which the cubic restricts
to a multiple of the cube of the line equation are
given inside $\mathbb P(D/L)$ by the two conics
in the statement. Indeed expanding $C(l+tw)$
gives the conditions $T(L,L,w)=T(L,w,w)=0$
besides $C|_L=0$. This describes the incidence
scheme, since these are exactly the coefficients
in degrees zero, one and two in $t$. For a general
line the multiple is nonzero by the plane bound.
There is at least one common point of the conics
over the algebraic closure.

The incidence where the multiple is nonzero is
smooth of dimension eight on the rank-three open.
In fact consider the restriction to the containing
plane with coordinates $x,y,t$, where $t=0$ is
the line. The nonzero pure cubes form a smooth
three-dimensional cone off its vertex with tangent
space $t^2\langle x,y,t\rangle$. The line itself
is recovered regularly from the cube by the inverse
Veronese map on the projectivization. The complementary
polar quadrics on the plane restrict to **all**
binary quadrics on the line, by the rank-three
assumption. Their products by $x,y,t$ therefore
span the seven-dimensional normal quotient, first
the pure binary cubics and then $t$ times binary
quadrics. This proves the assertion by transversality
on the Grassmannian of dimension fifteen.

The projection to the line variety is consequently
generically finite on every dominating component and
generically étale by characteristic zero. The other
components miss the general line. Thus the intersection
of the conics is finite and reduced, hence consists
of four points by Bézout. No three are collinear
since that would force a common line component.
The three ways to partition them into pairs give
three distinct singular conics in their pencil.
The pencil contains a smooth conic, as is immediate
by sending the four points to a projective frame.
This proves parts 2 and 3.
