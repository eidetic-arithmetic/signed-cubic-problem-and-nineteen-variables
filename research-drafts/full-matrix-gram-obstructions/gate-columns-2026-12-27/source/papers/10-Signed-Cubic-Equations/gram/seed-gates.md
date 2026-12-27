# Removing the seed gates and the spare column

**Jason Gray and Nick Etz · Eidetic Arithmetic**  
Research draft developed with OpenAI Codex assistance in derivation, exposition and checks.

We reduce the dimension in [Two coordinates per multiplication gate](gate-columns.md#2-counting-gates-instead-of-slots). Two different savings occur. An input already holds the product by the unit seed on the forced scale. In the fixed pair the seed really varies, but an existing gate can do the work of the additional column used to fill the negative levels. The full image, including both tails, is preserved.

## 1. Short blocks

Keep the gate model of the cited paper. Each of $N$ gates multiplies an integral linear combination of the seed and previous gate outputs by one of $m$ coordinates $X_i$. A homogeneous linear output $L$ gives the answer on the truthful table. Write $w_j$ for the combination at gate $j$, $i(j)$ for its label, $n_i$ for label counts and $s=\|X\|^2$.

With $m=10$ we can use
$$
        D=2N+\sum_{i=1}^{10}\min(8,(-n_i)\bmod16)
                    \ \le\ 2N+80                                  \tag{1}
$$
reports, always counting residues from zero. Indeed one report per gate records the desired product. For each label separately we still have to represent $(s-X_i^2)\sum w_j^2$ by bilinear squares. Every full block of sixteen takes sixteen squares by the [nine-input composition](gate-columns.md#1-isolating-the-required-products). For a remainder of $k$ slots with $1\le k\le8$, multiply the first eight remaining inputs by the zero-padded block by octonion multiplication. Multiply the ninth input separately by the $k$ slots. This takes $8+k$ squares. For $9\le k<16$ use sixteen squares. The total gives (1). We keep the stated output sizes even when particular bilinear forms later vanish. For $m=9$ the earlier octonion construction gives $D\le2N+63$.

For $m=11$ use the minimum of the padded 32-square composition and the nine-input construction plus $k$ separate products for the tenth remaining input on each nonempty remainder of length $k<32$. For $k\le16$ the latter costs at most $16+k$, and for $k>16$ padding costs $32$. Thus $D\le2N+176$. These bounds are for independent slots. The substitutions below may lower the dimension further.

## 2. A homogeneous guard with the seed gates removed

Let $b$ be the number of gates whose slot is an integral multiple of the seed alone, using the formal linear combinations before any substitutions. Remove these $b$ gates and replace each of their outputs $c y X_i$ by $c X_i$ in all subsequent slots and in $L$. This replacement is required to be exact only at $y=1$. Put $N'=N-b$ and construct the table for the remaining list. Write $T$ for its vector of bilinear products including the remaining outputs of the compositions, and $Z$ for the reports, so $\|T\|^2=s\sum w_j^2$. Keep $y$ as the seed in the linear combinations. Define
$$
 \begin{split}
 Q&=yt-s,\\
 F&=y^3+2yQ+2y(\|Z\|^2+L^2)
                   +2t\sum_j w_j^2-4Z\cdot T .
 \end{split}                                                       \tag{2}
$$
The literal extra term $2yQ$ costs no variable. At $F=1,Q\ge0$ we have
$$
      y=y^4+2Q(y^2+\sum w_j^2)+2\|yZ-T\|^2+2y^2L^2.
$$
The cubic is even at $y=0$, so $y=1$, $Q=0$, $Z=T$ and $L=0$. Now all deleted gates have their true values, and induction recovers the computation. Conversely each signed witness gives exactly one solution. This works even with no remaining gates.

Using the [nine-witness input and the two versions of the guard](gate-columns.md#3-a-homogeneous-pair-on-a-rank-eleven-guard) gives the following bounds.

| Guard | What varies | Total variables at most |
|---|---|---|
| $yt-s$ on nine active inputs | $2yL_n^2$ | $2(N-b)+74$ |
| $yt-s-(u-ny)^2$ on ten active inputs | guard only | $2(N-b)+92$ |

In the second row keep $Q=yt-s$ **in the cubic**, so the extra lower bound forces $u=ny$ as well. Both rows preserve equality with the boundary problem and the bijection with signed witnesses. For the independent ten-witness input the corresponding bounds are $2(N-b)+92$ and $2(N-b)+189$. These are circuit costs. They do not assert that $N$ is a small absolute constant.

## 3. A fixed pair without the spare column

Use ten inputs $X=(u,x_1,\ldots,x_9)$ and the [signed predicate (3)](gate-columns.md#4-a-fixed-cubic-pair-with-an-exact-image) for the primes $p_j\equiv3\pmod4$ indexed by a c.e. set $W$. Suppose two gates have the following form in order, with harmless reordering of the first gate to the beginning.

* Gate 1 has slot $a$ (the seed) and label $x_1$.
* Some later gate $k$ has slot $Z_1$.

This holds for a monomial prefix tree with any monomial of degree at least two involving a witness variable, by starting that monomial with such a variable. We may build the tree with that order, or append two gates if necessary. Below $N$ counts the actual list, including any appended gates.

Use weights $r_1=2$, $r_k=4$, $r_j=1$ otherwise. Apply Section 1 to the slots $r_j w_j$. Call the resulting products $T$. Write $R$ for the vector with entries $r_j Z_j$ in the prescribed positions and independent unrestricted integral reports in the remaining positions. The unweighted $Z_j$ still enter the linear combinations. On the **saturated integer kernel** $L=0$ put
$$
 \begin{split}
 G&=t\sum r_j^2 w_j^2-2R\cdot T+\|R\|^2+(a-y)^2,\\
 H&=u(y^2+4(s-t)).
 \end{split}                                                       \tag{3}
$$
Here $L$ is the homogeneous linear output in $a,Z_1,\ldots,Z_N$. It is nonzero because the predicate polynomial cannot be identically zero. Use an integral basis of that kernel once and for all, so there is no imposed condition on the inputs of the resulting two cubics. This saves one variable. Set $\delta=s-t$. Then
$$
        G=\|R-T\|^2+(a-y)^2-\delta\sum r_j^2 w_j^2 .                \tag{4}
$$

**Theorem.** The image is exactly the one in [Theorem 2 of the gate construction](gate-columns.md#4-a-fixed-cubic-pair-with-an-exact-image), with at most
$$
                         2N+92
$$
variables. Each c.e. degree occurs and each nonzero scalar projection is the full coefficient lattice. With eleven inputs from the alternative ten-witness representation the bound is $2N+189$.

**Proof.** Let $h$ be the target of $H$. A positive divisor $d$ of $h$ is admissible if $4\mid d$, or $d>1$ and $d\equiv1\pmod4$. At every $h$ take $u=h$, $y=1$, $a=0$, $\delta=0$, and all gate and remaining outputs zero. This gives $G=1$, $L=0$. At least four of the remaining outputs are independent, appear in no slots or linear test, and can add arbitrary four squares. This proves the positive tail.

If $h\ne0$ has an admissible divisor, take $u=h/d$, $y=0$ or $1$ with $\delta=(d-y^2)/4>0$. If $h=0$ take $u=y=0$, $\delta=1$. Put all $x_i=0$. Allow $a$ and $Z_1=q$ arbitrary, evaluating **every gate except the first** truthfully from these values. Set the remaining composition reports truthfully as well. Now $L$ is one homogeneous integral linear equation in $a,q$ since the inputs are fixed. It has a nonzero integral solution and all its multiples. The first error costs $4q^2$, but the first and $k$th slots alone contribute at least $4a^2+16q^2$ to the weight multiplied by $\delta$. Thus
$$
                G\le 4q^2+(a-y)^2-4a^2-16q^2 .
$$
This tends to minus infinity on the multiples of **every** nonzero solution. Four independent remaining errors fill the entire line. The argument allows the linear equation to depend arbitrarily on $u$.

In all other cases $u\ne0$, $\delta\le0$, and (4) makes $G$ nonnegative. At zero, truthfulness and $a=y$ follow. We have $y\ne0$ since $4\nmid h$. The first slot forces $\delta=0$, whence $y^2=1$ by the divisor test and $u=h$. The kernel equation now gives $0=L=yP(X)$. Conversely any desired signed witness gives zero by the truthful table with $a=y=1$. This proves the asserted image including the negative and zero targets. The degree and scalar assertions follow directly from the same image. Counting $X,y,t,a$ and the reports minus the one kernel equation gives $10+3+D-1\le2N+92$, or $11+3+D-1\le2N+189$. $\square$

For **any** list with no condition on the first two gates, one can keep the original extra slot $2x_1$ and still impose the kernel equation and use (1). The truthful fillers in the original proof have $a=0$ and $L=0$. Thus the unconditional bounds on a given list are $2N+94$ and $2N+191$, respectively. As in the earlier construction the cubic tops in (3) are independent. The $t$ coefficient in (3) dominates $4a^2+16Z_1^2$, which cannot vanish identically on a single linear kernel. With the extra slot the coefficient dominates $4x_1^2$. The second cubic top contains $uy^2$ and no $t$.

## 4. Extra linear savings for a fixed image

Suppose $c$ further distinct witness coordinates $x_i$, $i\ne1$, have seed gates $j(i)$ computing $x_i a$. Impose the $c$ equations
$$
                      Z_{j(i)}=x_i
$$
as well as $L=0$. These equations are independent together with $L$ by their distinct input coordinates. In the positive and negative fillers take all these inputs zero as in Section 3. In the hard slice sufficiency uses $a=1$. Necessity on the restricted lattice follows from the larger one, including the case $a=-1$. Thus the image is unchanged. A full first layer gives $c=8$ on ten inputs and $c=9$ on eleven, for respective bounds $2N+84$ and $2N+180$ at the same gate counts. The remaining outputs used as four errors are untouched.

There is a computable version using **all linear identities** on the explicit witness families, without deciding the represented predicate. Before any kernel elimination form the following polynomial vectors of coordinates.

1. Take arbitrary $X$ with $a=y=1$, $t=s$ and the truthful table. Omit the equation $P=0$ at this step.
2. Take arbitrary $u$, $x_i=0$, $a=0$, $y=1$, $t=s$ and the zero table.
3. Take arbitrary $u,a,q,t$, $x_i=0$, $y=0$ or $1$ and the table computed from $Z_1=q$ as in the proof.

For each take the span over $\mathbb Q$ of all coefficient vectors, then sum these spans and include the four standard vectors for the remaining errors. Call the result $V$. Its dimension is exactly the rank of this finite coefficient matrix, since a polynomial vanishing on the integer grid vanishes identically. Parametrize the saturated integer lattice in $V\cap\ker L$. This uses precisely $\dim V-1$ variables since $L$ on family 1 is the nonzero polynomial $P$. The three witness constructions, including arbitrary adjustments in the four error slots, survive. Every point still comes from the larger image. This proves an effective bound which can be smaller than the label count and is automatically at least as good as imposing the $c$ displayed equations. No universality of the coefficient rank as a lower bound on alternative encodings is asserted.

[Exact checks](check_seed_gates.py) exercise the short compositions, both homogeneous identities and the one-error lift including the kernel restriction.
