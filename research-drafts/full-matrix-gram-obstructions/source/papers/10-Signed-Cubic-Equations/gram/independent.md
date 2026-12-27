# Classifying every linear observation of independent cubic blocks

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [One fixed pair](shadows.md#the-two-cubics) · [The orbit construction](orbit.md#eight-commuting-words-and-one-hyperplane) · [Exact checks](check_independent.py)

## The dichotomy

For each $D\ge2$ there is a fixed polynomial map $\Psi_D:\mathbb Z^{N_D}\to\mathbb Z^D$ given by integral cubics with zero constant terms. Its image $E_D$ contains every point outside the coordinate plane of the first two entries. On that plane the image is exactly the [fixed image $E$](shadows.md#a-fixed-image-in-the-integer-plane). In particular, writing
$$
                p_n=(0,2^n,0,\ldots,0),
$$
the fibres above $p_n$ are finite and nonempty exactly for $n$ in one computably enumerable complete set $K$. The same $K$ works for every $D$.

Take **any** positive number $m$ of independent copies and **any** integer matrix $M$ with $mD$ columns. Write each block of the output as $(g_j,\eta_j)$ with $\eta_j$ the last $D-1$ coordinates. Determine
$$
   V=\ker_{\mathbb Q} M,\qquad
   S=\{j:\eta_j(v)=0\ \text{for every }v\in V\}.
$$
Test the following linear feasibility condition,
$$
              \exists v\in V\qquad g_j(v)>0\quad(j\in S).             \tag{1}
$$
For empty $S$ the condition holds. Otherwise one may replace each strict lower bound by $g_j(v)\ge1$ by scaling.

* **When (1) holds**, $M(E_D^m)=M(\mathbb Z^{mD})$. Membership is uniformly decidable. Even within each specified output residue class, the same attainable values persist after removing any finite set of polynomial zero loci from the output tuples, provided they are removed on both sides.
* **When (1) fails**, membership in $M(E_D^m)$ is computably enumerable complete. In fact
  $$
             M(p_n,\ldots,p_n)\in M(E_D^m)
                   \quad\Longleftrightarrow\quad n\in K .
  $$

Thus one can tell which image membership problems are decidable from the observation matrix alone. There is no upper bound on the number of independent copies, rows, columns or coefficient sizes.

## Making the missing plane

Start with $G,H$ of [the fixed pair](shadows.md#the-two-cubics). Use $D-2$ new triples of variables $t_j,w_j,b_j$ and set
$$
 \Psi_D=
 \left(
   G+\sum_j(w_j^2+b_j^2),\
   H+8\sum_j t_j b_j,\
   (t_j(1+w_j^2))_j
 \right).                                                          \tag{2}
$$
If the last entries vanish, each $t_j$ vanishes. The added squares can be absorbed by the four free squares of $G$ by Lagrange's theorem. Conversely set the added variables to zero. This proves the assertion on the plane. At $p_n$ the [odd divisor test](shadows.md#the-two-cubics) forces equality of the Gram height and hence every added square to vanish. The original finite fibres are preserved.

Suppose a prescribed last entry is $c\ne0$. Set all $w_j=0$, all $t_j$ to their prescribed entries and all $b_j=0$ except for the corresponding $b$. In the [second specialization](shadows.md#every-progression) take $\delta=8|c|$. For the first two coordinates we obtain
$$
  g=1+\delta^2-2\delta(u^2+1)+b^2+r^tr,\qquad
  h=(1-4\delta)u+8cb .
$$
Every $h$ is attainable as the coefficients are coprime. In a solution replace $(u,b)$ by $(u+8ck,b-(1-4\delta)k)$. The coefficient of $k^2$ in the first expression before adding $r^tr$ is
$$
          (1-4\delta)^2-2\delta^3<0
$$
because $\delta\ge8$. Thus one can reach every $g$ by taking $|k|$ sufficiently large and adding four squares. This proves that every point outside the plane occurs.

## Why the test is exact

Assume (1). Choose a rational vector in its relatively open solution set with $\eta_j(v)\ne0$ for every $j\notin S$. This requires avoiding finitely many proper linear subspaces of $V$. Clear denominators and multiply by a common positive modulus to preserve all required residues.

Take any tuple $y\in\mathbb Z^{mD}$ satisfying those residues and the required nonvanishings. The tuples $y+kv$ have the same $M$-value. In block $j\in S$, the first coordinate eventually becomes positive as $k\to+\infty$, so this block lies in $E_D$. In any other block whose final $D-2$ coordinates do not vanish identically along the line, (2) works with at most one exception. In a remaining block the second coordinate has nonzero slope, and [the density-one theorem](shadows.md#every-progression) applies. The finitely many sets of good $k$ of density one have intersection of density one. Each excluded polynomial is nonzero at $k=0$, so excludes at most finitely many more $k$. This gives simultaneous attainment by independent witnesses.

One can avoid density estimates in this argument. For each block needing the density theorem use its own prime $p\equiv3\bmod4$ avoiding its nonzero second slope. Choose $k$ by the Chinese remainder theorem so the second value is divisible by that prime. In that block set $\delta=(p+1)/4$. Both sufficiently distant tails of this class work by [the quadratic lower endpoint](shadows.md#every-progression). Intersecting all the classes leaves an arithmetic progression.

Now suppose (1) fails. When $n\in K$ the stated value is attained by taking the same honest tuple in each copy. Otherwise any preimage of $M(p_n,\ldots,p_n)$ in $E_D^m$ would differ from $(p_n,\ldots,p_n)$ by an integral vector $v\in V$. In each block $j\in S$ its last coordinates remain exactly $(2^n,0,\ldots,0)$. The odd divisor test makes the first coordinate nonnegative, and zero is impossible since $n\notin K$. Hence this very $v$ satisfies (1), a contradiction. Enumeration gives the other complexity bound.

## How many rows could retain the hard question?

Every observation of rank below $D$ passes (1), even on arbitrarily many copies. In fact if the columns belonging to each individual block have rank below $D$, the kernel contains a nonzero vector supported on each such block. On blocks in $S$ these vectors can be oriented with positive first coordinate and added.

For one copy **every proper linear projection** therefore has the full lattice image. In particular any surjective homomorphism $\mathbb Z^D\to\mathbb Z^{D-1}$ sends $E_D$ onto $\mathbb Z^{D-1}$. Rank $D$ already permits the hard identity observation. Taking $D=3$ gives a fixed triple of cubics with undecidable joint image and full image under every surjective integral projection to two coordinates.

If membership is hard but no individual block can be recovered by rational linear combinations of the observations, at least $2D-1$ independent rows are needed. Indeed $S$ must contain at least two blocks, since a single member would either admit a positive first displacement or be entirely fixed. All $(D-1)|S|$ corresponding last-coordinate rows lie in the row span. If these alone spanned it, the first coordinates would be free. Thus the rank is at least $(D-1)|S|+1$. Equality at $2D-1$ occurs by reading both tails of two blocks and the **sum** of their first coordinates. On two rejected dyadic targets the two first coordinates would both have to be positive.

## Arbitrary auxiliary variables and rational preprocessing

Let $Y$ denote the $mD$ formal outputs and $x$ any additional free signed variables. Allow rational functions of $(Y,x)$ in the scalar equations, provided that substitution of the $m$ independent maps gives ordinary polynomials of total degree at most three. Denominators may be required nonzero. After cancellation, each such equation has the form
$$
                     aY+f(x)=0,\qquad \deg f\le3,                    \tag{3}
$$
where $a$ is a **constant** rational row.

Indeed the [polynomial section over $\mathbb Q(i)$](shadows.md#even-after-polynomial-cancellation) extends to (2) by taking $w_j=b_j=0$ and using the last coordinates as $t_j$. Take the product of the sections and retain $x$ unchanged. Pulling back a cleared rational identity proves polynomiality in $(Y,x)$ before substitution. The leading cubics of (2) are the independent leading pair and $t_j w_j^2$ on disjoint variables. Their union over all copies is algebraically independent, also with $x$. Giving $Y$ weight three and $x$ weight one, the highest weighted part therefore survives substitution. This proves (3). An invertible rational affine change of all original variables preserves the degree argument. To preserve the integer witness domain as well, a unimodular integral affine change suffices.

In particular, consider **any computably generated sequence of single cubic solubility queries** built this way. Suppose each query genuinely depends on some output after cancellation. The number of independent copies and free auxiliary variables may vary without bound, and queries may be adaptive. Include any polynomial nonvanishings in $(Y,x)$ and arbitrary conditions on residues modulo fixed positive integers in the query. Every such query is uniformly decidable. The one nonzero row has rank $1<D$ and passes (1). Thus these queries cannot implement a verdict reduction of $K$, even if no relationship between accepting witnesses is required.

Here is the algorithm in greater generality. Stack (3) as $MY+f(x)=0$ after clearing denominators. Suppose $M$ passes (1) and has full row rank. For each fixed $x$ we can replace the outputs by unrestricted integer variables by the dichotomy, with the same residues and nonvanishings. To decide the resulting query, enumerate joint residue classes modulo a common modulus and make the affine substitutions. Smith reduction solves for one group of $Y$ coordinates in terms of $x$ and leaves the others free. The divisibilities imposed on $x$ depend on finitely many residues, so split into these classes too. Reject a class if the product of all excluded polynomials becomes identically zero in its free parameters. Otherwise some integral tuple avoids all of them by polynomial density of the integer lattice. This decides the query. If a redundant row also gives a polynomial identity on the right it may be discarded. Other row dependencies may impose independent auxiliary equations and are outside this decision claim.

The argument uses arbitrary polynomial conditions on residues of the **outputs and free variables**, and allows arbitrary polynomial exclusions there. It does not reserve independent witnesses after imposing equations between the underlying coordinates of different copies. Such sharing changes the attainable joint image.
