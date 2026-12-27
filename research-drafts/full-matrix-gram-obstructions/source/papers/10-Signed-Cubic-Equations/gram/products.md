# How the missing character comes back

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Fixed-degree obstruction](tensors.md#the-result-and-the-quantifiers) · [The system](partial.md#one-omitted-character)

[Finite checks](check_products.py) expand the telescoping identity and the square-class action through fourteen rows, and verify the derivative interpolation determinants through reading degree eight.

## The character product

For **each** even length $m$ there is a cubic with no signed integral zero which vanishes on the entire rational honest image of the chain under readings of degree at most $m$. Thus the [fixed-degree theorem](tensors.md#the-result-and-the-quantifiers) cannot take the chain first and allow arbitrary degrees afterwards.

Write $D=\prod_{i<m}p_i$, $x=8a+3$. Then $\prod_i(-d_i)=2D^2$. The identity on the chain is
$$
              Z^2-2D^2=x\sum_{i=1}^m U_i V_i ,
             \qquad Z=\prod_{i=1}^m z_i,
$$
where
$$
 U_i=\prod_{\substack{j<i\\ j\le m/2}}z_j^2,\qquad
 V_i=y_i\prod_{\substack{j<i\\j>m/2}}z_j^2\prod_{j>i}(-d_j).
$$
This follows by replacing the factors $-d_i$ by $z_i^2$ one at a time, using $z_i^2+d_i=xy_i$. The degrees of $U_i,V_i$ are at most $m,m-1$ respectively. Now use the **single cubic** in independent outputs
$$
                 (8a+3)\sum_i U_i V_i-Z^2+2D^2.
$$
It has no integral zero. Every prime factor of $8a+3$ would divide $D$ or see $2$ as a square. All are then $\pm1\bmod8$, impossible even allowing a minus sign.

This test has exactly the correct negative verdict for the chain and satisfies honest rational vanishing. It makes no claim about detecting violations of each row on other rational inputs.

## A sharp degree test at the bad fibre

Suppose $Z_0,W_0$ are arbitrary rational polynomial readings with
$$
                   Z_0^2-2W_0^2=0
                     \quad\text{on the fibre }x=0
$$
as a polynomial identity there, and $W_0$ is nonzero on this fibre. Then
$$
                         \deg Z_0+\deg W_0\ \ge m .
$$
In particular the constant-denominator construction above has the least possible maximum degree among all constructions retaining that residue identity with $W_0$ constant nonzero. Divisibility by $x$ in the coordinate ring suffices, even with an unrestricted quotient.

Indeed the $-d_i$ are independent square classes. Every $p_i$ forces the two neighboring exponents in a square product to agree, while $2$ excludes taking all the rows. Thus the fibre ring over $\mathbb Q$ is $K[y_1,\ldots,y_m]$, with $K=\mathbb Q(\sqrt{-d_1},\ldots,\sqrt{-d_m})$ of degree $2^m$. Its basis over the polynomial ring consists of the squarefree products $z_S$. In this domain
$$
                       Z_0=\pm D^{-1}z_{[1,m]}W_0 .
$$
Each nonzero support $S$ in $W_0$ gives the complementary support in $Z_0$ with a nonzero scalar multiplier. Reduction $z_i^2=-d_i$ only lowers degree, proving the inequality.

For a moving denominator the support bound itself is sharp. Take $|S|=m/2$, $W_0=D z_S$ and $Z_0=(\prod_{i\in S}(-d_i)) z_{S^c}$. Both degrees are $m/2$. This identity alone no longer gives a negative verdict since $W_0$ might vanish modulo a prime of $x$.

## Why a second equation suffices

Two simultaneous equations already suffice at degree two in the honest readings, for arbitrary input lists of quadratics. Take the [usual Gram polynomial](active.md#the-question) with the affine residual squares added, and impose the extra equation $z=v^tv$. Substitution leaves a sum of honest integer squares. Every zero then gives $Y=vv^t$ and every residual zero. The construction works for every length. The single-output equation in the obstruction theorem is essential.
