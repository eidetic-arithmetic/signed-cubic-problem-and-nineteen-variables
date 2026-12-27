# One orbit for every signed cubic

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The orbit question](../../../research/cubic-transfers/Handoff-2026-12-26.md#put-the-computation-in-an-orbit) · [The Gram equation](active.md#the-question) · [Exact checks](check_orbit.py)

## Two equivalent tests and a change at two readings

There is a **fixed** integral cubic $F$ with pure square coefficients one and every other nonconstant monomial multiaffine. Its signed integral zero set is one orbit of the origin under the coordinate Vieta involutions. Each involution exchanges the two roots in its own coordinate, leaving all other coordinates fixed.

For the following two problems the reduction goes both ways by computable many-one reductions. Each is equivalent to deciding solubility of one arbitrary cubic over the signed integers.

* Does this **whole orbit** meet a given primitive affine eight-dimensional lattice? The lattice can be given as the graph of integral affine functions over eight of the ambient coordinates.
* In a certain **fixed free abelian subgroup** of the reflection group, does the orbit of the origin meet a given affine hyperplane? Rank eight suffices. The hyperplane can have a primitive integral normal.

The second equivalence holds for each fixed rank $N\ge8$, with a corresponding explicit $F_N$. For one sufficiently large fixed $N$, two fixed primitive linear readings $A,B$ on this same abelian orbit have the following stronger property. For a computably enumerable complete set $K\subseteq\mathbb N$,
$$
   (0,2^{n+1})\ \text{occurs as } (A,B)
       \quad\Longleftrightarrow\quad n\in K .
$$
Every one of these target pairs has **finitely many** preimages on the orbit. The readings extend to an integral unimodular coordinate system. In contrast, on the whole reflection orbit their joint range is $\mathbb Z^2$.

The two readings result comes from a statement about two fixed cubics in their own right, [proved below](#two-fixed-cubics-and-only-one-moving-value). It uses OpenAI's single-fold theorem under its natural-number hypothesis. We obtain finite fibres over the specified targets over the signed integers.

## A transitive group of coordinate exchanges

Choose a finite set of disjoint triples of indices $(a,b,c)$. Give each index $i$ a private partner $\bar i$. Write $J$ for all these indices and partners together, and add one further index $0$. For every $i\in J\cup\{0\}$ take two signed integer coordinates $x_i,y_i$. Put
$$
 d_i=x_i-y_i,\qquad s_i=x_i+y_i,\qquad
 R=d_0\sum_{i\in J}d_i+\sum_{i\ {\rm unbarred},\ i\ne0}d_i d_{\bar i}
       +\sum_{(a,b,c)}d_a d_b d_c .
$$
Use the single cubic
$$
                F=\sum_{i\in J\cup\{0\}}(d_i^2+s_i)+2R.                 \tag{1}
$$
Thus the $d,s$ coordinates satisfy $s_i\equiv d_i\bmod 2$. We keep this condition throughout. The formula is multiaffine in the $d_i$ apart from their displayed squares.

Write $R_i=\partial R/\partial d_i$. With the other pairs fixed, the exchanges in $x_i$ and $y_i$ respectively have the following effect on $d_i$,
$$
             d_i\mapsto-d_i-1-2R_i,\qquad
             d_i\mapsto-d_i+1-2R_i.
$$
They are integral polynomial involutions since each pure square has coefficient one. Exchanging $x_i$ and then $y_i$ gives a word $T_i$ adding two to $d_i$. A single exchange changes parity. With all other pairs fixed we can therefore move $d_i$ by **any** integer $h$. In this move only its own $s_i$ can change, and invariance of (1) gives
$$
       s_i\longmapsto s_i-2h d_i-h^2-2h R_i.                         \tag{2}
$$
The word realizing an odd step may depend on the current point.

First reach all the desired differences $d_i$ from zero. For each $i\in J$, change $d_0,d_i,d_0,d_i$ successively by $1,1,-1,-1$. The net changes of $s_0,s_i$ are $2,-2$ by (2), since the mixed derivative $R_{0i}$ is one. All differences have returned. Reversing the loop reverses the transfer. Two points on $F=0$ with the same differences have the same sum of the $s_i$ and agree in every $s_i$ modulo two. These transfers therefore suffice to reach any integral zero. The argument includes zero differences and both signs. It also supplies an effective word back to the origin.

## The whole orbit and affine eight-spaces

For $N\ge8$ take $\binom{N+2}3$ triples, at least 120. Only 45 are needed in this section. Given a cubic $f$ in $t_1,\ldots,t_8$ over $\mathbb Z$, set $t_0=1$ and write
$$
                f(t)=\sum_{0\le i\le j\le8} t_i t_j L_{ij}(t)
$$
with integral affine $L_{ij}$. This follows by padding each monomial to three factors with ones. Assign to the corresponding triple the differences $(t_i,t_j,L_{ij}(t))$. Take $x_i=d_i,y_i=0$ on each used unbarred index, and $x_{\bar i}=-d_i,y_{\bar i}=0$ on its partner. Set all other coordinates to zero, including pair zero. The two pure squares cancel the partner product in $2R$, and the two sums cancel one another. The restriction is exactly $2f(t)$. Eight unbarred coordinates read the eight $t_i$ literally, so every integral point of this affine space comes from an integral $t$.

The [active dimension theorem](../eight/eight.tex#L26-L40) gives a many-one reduction from arbitrary signed cubics to eight variables. Delete dead directions by a unimodular basis. In active dimension at least nine run the decision procedure and output the constant zero or one accordingly. Pad shorter inputs with unused variables. Conversely substitution of any integral affine parametrization into (1) gives one signed cubic. This proves the first equivalence.

## Eight commuting words and one hyperplane

Index the triples by the following distinct linear forms in $t\in\mathbb Z^N$,
$$
     t_i,\qquad t_i+t_j,\ t_i-t_j\ (i<j),\qquad
     t_i+t_j+t_k\ (i<j<k).
$$
There are $N+2\binom N2+\binom N3=\binom{N+2}3$. For the triple indexed by $L$ let $D_L$ apply $T_a,T_b,T_c$ in that order. The $D_L$ commute as polynomial maps. Different triples interact only through $d_0$, which these words fix, and each private partner is fixed too. Form the $N$ fixed words
$$
             U_j=\prod_L D_L^{[t_j]L},
$$
where $[t_j]L$ denotes the coefficient of $t_j$. On the orbit of zero their product with exponents $t_1,\ldots,t_N$ applies $D_L^{L(t)}$ on each triple. On the singleton triples $d_a=2t_i$, so the action on this orbit is free and the subgroup has rank $N$.

For $k=L(t)$ one has on its triple
$$
    d_a=d_b=d_c=2k,\qquad
    s_a-s_c=16k^2,\qquad s_a+s_b+s_c=-12k^2-16k^3.                   \tag{3}
$$
Indeed the last formula is conservation within that triple, since the central pair and all partners stay zero. For a step from $k$ to $k+1$, (2) uses $R_a=4k^2$ and $R_c=4(k+1)^2$. The change in the difference of sums is $16(2k+1)$, proving the middle formula for both positive and negative $k$. Each individual sum has a quadratic first difference, so every original coordinate is a polynomial of degree at most three over $\mathbb Q$ in the exponents.

Conversely the rational span of the coordinates contains all polynomials of degree at most three with zero constant term. Use (3) for $L,L^2,L^3$. Pairwise sums give the products of two different variables. The difference and sum of $(u+v)^3,(u-v)^3$ give the two mixed cubes after subtracting the pure terms. Finally
$$
 6uvw=(u+v+w)^3-(u+v)^3-(u+w)^3-(v+w)^3+u^3+v^3+w^3 .
$$
Thus pulling back an affine hyperplane gives one signed cubic after clearing denominators, and every such cubic in $N$ variables is obtained up to scale. When converting a cubic to a hyperplane, after clearing denominators add a frozen partner coordinate with coefficient one. This ensures primitivity even for a constant polynomial. The reduction to eight variables above now proves the second equivalence.

## Two fixed cubics and only one moving value

Fix a computably enumerable complete set $K$ and let $S=\{2^n:n\in K\}$. By [OpenAI, *Single-fold Diophantine representations*, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/main.tex#L41-L66), there is a fixed polynomial $P(u,w)$ with exactly one tuple $w\in\mathbb N^m$ for $u\in S$ and none for other natural inputs. The numerical constants of this existence theorem need not be supplied to fix a finite polynomial.

Replace each $w_j$ by a sum of four integral squares. Every permitted value has a nonempty finite set of such representations. Multiply the resulting polynomial by $u$ and expand. Realize each nonconstant monomial by successive product equations and take the final linear combination equal to zero. This gives a fixed list of quadratics $q_i(v)$ with no constant terms, where $v$ includes $u$, the four-square variables and all intermediate products. For every **positive** $u$, the signed fibres are finite and are nonempty exactly on $S$. The extra factor $u$ ensures the zero constant terms. No condition at nonpositive $u$ is needed.

Let $Y$ be a symmetric integral table and let $q_i^*(v,Y)$ replace every quadratic monomial by its table entry. With $s=v^tv$ and one signed variable $z$ use the fixed cubic
$$
 G=\|Y\|_F^2-2v^tYv+z^2+\sum_i q_i^*(v,Y)^2
   =\|Y-vv^t\|_F^2+z^2-s^2+\sum_i q_i^*(v,Y)^2 .
$$
For **any** fixed positive multiple $M$ of four use the split cubic
$$
                    H=2u\big(1-M(s-z)\big).
$$
Then
$$
       G=0,\quad H=2^{n+1}
           \quad\Longleftrightarrow\quad
       u=2^n,\quad q_i(v)=0\ \text{for all }i,\quad
       Y=vv^t,\quad z=s .                                            \tag{4}
$$
Indeed the parenthesis is an odd divisor of $2^n$, hence $1$ or $-1$. It is $1\bmod4$, forcing $1$. This also excludes zero content, $u=0$, and the wrong sign. Now $z=s$ and the sum of squares gives exactly the remaining conclusions. The reverse implication is immediate. In particular **two fixed cubic polynomials with just one varying right side** already give computably enumerable complete simultaneous solvability, with finite fibres at the displayed targets.

Take $N$ to be the total number of variables in $G,H$, increasing it to eight if necessary by adjoining variables forced to vanish in the quadratic list before forming the Gram table. Both polynomials have zero constant term. By (3) an integral linear reading realizes a positive multiple of $G$. A rational linear reading realizes $2u(s-z)$. Choose $M$ divisible by four and its denominators. Then $H$ is an integral linear reading since $2u$ is a singleton difference. To the first reading add $x_{\bar a}$ and to the second add $x_{\bar b}$ for two distinct private partners. Call the results $A,B$. These two columns form an identity matrix, and the remaining original coordinates complete the readings to a unimodular basis. The partners stay zero on the abelian orbit. Formula (4) and freeness establish the claim there.

Finally on the whole orbit take $x_{\bar a}=y_{\bar a}=p$, $x_{\bar b}=y_{\bar b}=q$, $x_0=y_0=-p-q$ and all other coordinates zero. These are zeros of (1), hence reachable, and their readings are precisely $(p,q)$. Allowing arbitrary words therefore gives a false positive at **every** rejected target of (4).

## What remains

The input of the whole-orbit equivalence changes the direction of the eight-space. The one-hyperplane equivalence uses a subgroup and allows the normal to change. The undecidability proof keeps both normals fixed and needs both readings on that subgroup. Its factorization fixes the Gram height and the input simultaneously, while the other reading enforces the residuals. None of these operations yields a single signed cubic deciding membership in $K$.
