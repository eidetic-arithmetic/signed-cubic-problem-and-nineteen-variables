# A full matrix cannot remove the Gram guard

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

25 December 2026

## The question

Write $q=(q_i)$ for a finite list of integral quadratic polynomials,
allowing lower degrees. Put $s=v^tv$. The Gram construction on a
symmetric table $Y$ and a height $z$ uses

$$
 G=\|Y-vv^t\|_F^2+z^2-s^2
   =\|Y\|_F^2-2v^tYv+z^2.
$$

Add the sum of the squares of affine readings for the equations
$q_i=0$. With $z\ge s$ a zero certifies the table, the height and
all the equations. On the honest table $\phi(v)=(v,vv^t,s)$ the
score is $R(v)=\sum q_i(v)^2$. Can one drop the inequality by adding
a cubic vanishing on the honest table? The [unread-space
obstruction](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/what-forces-eid/eisenstein-divisors/Cubic-Wall-Interfaces.tex#L109)
gives false acceptances with three jointly unread directions. The
[directional tests](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/what-forces-eid/eisenstein-divisors/Gram-Corrections-Secant-Histories-and-the-Trace-Sieve.tex#L29)
allow certain readings of the whole matrix.

**Theorem 1.** There is no algorithm taking every such list $q$ to
a rational polynomial $F$ of degree at most three, in any finite
number of signed integer variables, with both properties

1. $F$ has an integral zero exactly when the input has a common
   integral zero.
2. For some rational polynomial map $\phi$ of degree at most two,
   $F\circ\phi=\sum_i q_i^2$.

No access bound, monomial restriction, auxiliary count, or correctness
of individual zeros is imposed. The map in (2) need not be supplied.
In particular an arbitrary computable honest cubic correction with
full access to the original input, height and product matrix cannot
remove the guard. The same holds if the right side in (2) can be
any positive definite constant weighted square $q^tWq$.

## Pulling rank back

Let $b(P)$ denote the codimension of $\nabla P=0$ over the algebraic
closure in the affine space of variables of a homogeneous form $P$.
If a quartic is a sum of $a$ products of homogeneous forms of positive
degree, then $b(P)\le 2a$. The common zero set of the factors lies
in the critical locus, contains the origin and has codimension at most
$2a$. Also $b(P)$ cannot increase on restriction to a linear subspace,
by the same dimension inequality for cones.

Let $k$ be the active dimension of $F$, the rank of the map
$d\mapsto\partial_d F$. It is computable over $\mathbb Q$. Splitting
off its kernel, we have $F\circ\phi=f(l+u)$ for $k$ linear forms
$l$ and $k$ quadratic forms $u$, absorbing constants in $f$. With
$T$ the symmetric polarization of $f_3$, the quartic part is

$$
 (F\circ\phi)_4=f_2(u)+3T(l,l,u).
$$

It lies in the ideal of the $k$ entries of $u$, with homogeneous
quadratic cofactors. In particular

$$
                      b((F\circ\phi)_4)\le 2k.                 \tag{1}
$$

Adjoin to an arbitrary input the seventeen equations
$w_i^2-w_i=0$ on separate new variables. This keeps the answer.
On the $w$-space the new quartic part is $\sum w_i^4$. In the
weighted version it is $(w_i^2)^t W' (w_i^2)$ with $W'$ the
corresponding principal submatrix. In either case only zero is
critical, since every principal submatrix on a nonempty support
is invertible. Thus $k\ge9$. Clear denominators and apply
[the active dimension theorem](../eight/eight.tex#L26-L40).
This would decide arbitrary systems of quadratic equations over
the integers, contradicting the Davis–Putnam–Robinson–Matiyasevich
theorem by introducing intermediate products. This proves Theorem 1.
The proof works even for finitely many output cubics, each satisfying
(2), with any effective Boolean combination of their solubility bits.

## Keeping only the honest zero test

There is also an elementary obstruction when even the values of the
score on the graph are abandoned.

**Theorem 2.** In Theorem 1 replace (2) by the following much weaker
condition on **positive inputs only**. There exists a rational
polynomial map $\phi$ of degree at most two such that for every
integral $v$,

$$
                    F(\phi(v))=0\quad\Longleftrightarrow\quad q(v)=0.
$$

Such an algorithm still does not exist.

Adjoin seventeen independent multiplication gates $t_i=x_i y_i$.
Suppose the original input has a witness and fix it. If $k\le8$,
the active readings on the lifted remaining inputs are $k$ quadratics
with linear part $Ax+By+Ct$. Choose $x\in\ker A$ integral with at
least $17-k$ nonzero coordinates. Indeed at most $k$ coordinates
vanish identically on that rational kernel, and we can avoid the
remaining coordinate hyperplanes. Next choose an integral

$$
 y\in\ker(B+C\operatorname{diag}x),\qquad
 t=\operatorname{diag}(x)y\ne0.
$$

The first kernel here has dimension at least $17-k>k$ and the
excluded subspace has dimension at most $k$. The active readings
are identical at $(x,y,t)$ and $(-x,-y,-t)$ since the linear parts
vanish and the other terms are even. Only the first passes the
products, a contradiction. Hence every positive input after adjoining
the gates gives active dimension at least nine. Return **no** at
smaller dimensions and use the active dimension theorem otherwise.
This gives the same contradiction.

The last proof needs the honest test only above one fixed original
witness on each positive input, for all settings of the added gates.
It permits unlimited spurious zeros off the graph on positive
instances. It leaves open transformations that retain only the verdict
with no such test on a quadratic graph, and reductions from a specially
restricted family that need not admit these extra gates. Neither result
decides the general single cubic problem.
