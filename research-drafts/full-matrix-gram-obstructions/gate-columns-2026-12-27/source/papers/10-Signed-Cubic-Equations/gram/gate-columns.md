# Two coordinates per multiplication gate

**Jason Gray and Nick Etz · Eidetic Arithmetic**  
Research draft developed with OpenAI Codex assistance in construction, exposition and exact checks.

The [rectangular table](rectangular.md#a-rectangular-table) charges for every product of an input coordinate and an intermediate calculation. Most of these products are never read. We give a construction which retains the one product needed in each column and stores the others jointly. For the nine signed witnesses from Sun the variable cost for a cubic and a homogeneous quadratic is at most **$2N+74$**, where $N$ counts multiplications by individual input variables. For a **fixed pair of cubics** realizing any specified computably enumerable degree the cost is at most **$2N+165$** with ten inputs. Here $N$ refers to the appropriate polynomial in each construction. It can be very large. Neither constant alone is a dimension bound.

## 1. Isolating the required products

Let $X\in\mathbb Z^m$, $s=\|X\|^2$, and let $w_j$ be scalars with labels $i(j)\in\{1,\ldots,m\}$. Put $N_i=\#\{j:i(j)=i\}$, $N=\sum N_i$. Use $(m,b)=(9,8)$ or $(10,16)$. There are integral bilinear forms $T_\nu$ with
$$
 \sum_\nu T_\nu(X,w)^2=s\sum_j w_j^2,\qquad
 T_j=X_{i(j)} w_j\quad(1\le j\le N),
$$
in number
$$
              D=N+b\sum_i\lceil N_i/b\rceil\le 2N+(b-1)m .          \tag{1}
$$
Call the last $D-N$ outputs the remaining outputs. For each label $i$ take blocks of $b$ slots of that label, padding the last with zeros. Multiply the vector of the other $m-1$ input coordinates with that block by a composition of type $[m-1,b,b]$.

For $[8,8,8]$ use octonion multiplication in the standard integral basis. In quaternion pairs one convention is $(a,b)(c,d)=(ac-\bar d b,da+b\bar c)$. The squared norm is multiplicative by cancellation of the two mixed real parts using cyclic invariance of the real part of a quaternion product. For $[9,16,16]$ write the nine inputs as $(a,u)$ with $u$ an octonion. Let $L_u$ be its left multiplication matrix. Use
$$
          \begin{pmatrix}a I& L_u\\-L_u^t&a I\end{pmatrix}.
$$
Its transpose times itself is $(a^2+\|u\|^2)I$ since $L_u^t L_u=L_u L_u^t=\|u\|^2 I$. The remaining outputs together account exactly for $\sum_j(s-X_{i(j)}^2)w_j^2$.

The leading constant two in (1) is sharp **for this identity with independent slots and $N$ distinct prescribed output coordinates**. Fix a real $X$ with all coordinates nonzero. After subtracting the prescribed squares the residual quadratic form has rank $N$, so requires at least $N$ further scalar linear forms in $w$. This lower bound says nothing about formulas after substituting dependent slots or about arbitrary undecidable systems.

## 2. Counting gates instead of slots

Take an integral polynomial $P(X)$. Compute it starting at the constant one by arbitrary integral linear combinations and $N$ steps of multiplying a previous linear combination by one coordinate of $X$. Such a list always exists, for example with one step for each nonconstant monomial in a chosen prefix tree of the monomials used. More generally it is an arithmetic branching program with individual coordinate multipliers. It is not an arbitrary multiplication circuit charged at unit cost for products of two intermediate polynomials.

Write $Z\in\mathbb Z^D$ for the report variables. With seed $a$ substitute in the composition identity
$$
         w_j=\lambda_{j0}a+\sum_{k<j}\lambda_{jk} Z_k,\qquad
         L=\lambda_0 a+\sum_{k\le N}\lambda_k Z_k .
$$
The coefficients are the linear combinations in the computation and its output. Require no extra variables for $w$. When $Z=T(X,w)$, the first $N$ equations determine all the gate values in order, the remaining equations then determine every other report, and $L=a P(X)$. In particular there is a unique truthful integral table for each seed and $X$. For the height variable $t$ define the cubic
$$
       J=t\sum_j w_j^2-2 Z\cdot T(X,w).
$$
The variable count is unaffected by the sizes of the linear combinations. The identity
$$
           J+\|Z\|^2=\|Z-T(X,w)\|^2+(t-s)\sum_j w_j^2                \tag{2}
$$
holds identically even on false tables.

## 3. A homogeneous pair on a rank-eleven guard

For any computably enumerable $A\subseteq\mathbb N$, take the polynomial $P(n,X)$ on nine signed witnesses used in [the rank-eleven construction](rectangular.md#keeping-all-intermediate-results-in-the-radical), from [Sun, Theorem 1.1(ii)](https://arxiv.org/pdf/2609.01594v3#page=2). Use one fixed monomial list in $X$ and put the coefficients depending on $n$ in the final form $L_n$. Take the first gate to multiply the seed by a coordinate, even if a redundant gate is necessary, counted in $N$. Use seed $a=y$. Put
$$
             Q=yt-s,\qquad F_n=y^3+2y(\|Z\|^2+L_n^2)+2J .
$$

**Theorem 1.** On $F_n=1$ the two conditions $Q\ge0$ and $Q=0$ give identical integral solution sets, in bijection with the witnesses of $P(n,X)=0$. The fixed quadratic has rank eleven, and the total number of variables is
$$
          11+N+8\sum_i\lceil N_i/8\rceil\le 2N+74 .
$$
The only moving term is $2yL_n^2$.

**Proof.** At $y=0$ the cubic is even. Otherwise use
$$
       y F_n=y^4+2\|yZ-T\|^2+2y^2 L_n^2+2Q\sum_j w_j^2 .
$$
At the specified levels $y\ge y^4$ forces $y=1$. Every error vanishes and the first slot is one, forcing $Q=0$. Thus $t=s$, the table is uniquely determined, and $P(n,X)=0$. The converse uses exactly these choices. $\square$

For the fixed-cubic version take ten coordinates $(u,X)$, polynomial $P(u,X)$, and $Q_n=yt-s-(u-ny)^2$. In the identity replace $Q$ on the right by $Q_n+(u-ny)^2$. This forces $u=n$ as well. The count is at most $2N+162$, with a fixed cubic and a rank-twelve guard. These are level and variable-count statements. We do not transfer the geometric assertions about the larger table by substitution.

## 4. A fixed cubic pair with an exact image

Let $p_j$ enumerate the positive primes congruent to three modulo four in increasing order, starting at zero. For any computably enumerable $W$ apply the same signed-witness theorem to $\{p_j^2:j\in W\}$. In the first polynomial argument substitute $u^2$, so for ten coordinates $X=(u,x_1,\ldots,x_9)$ we have
$$
       \exists x\in\mathbb Z^9\quad P(X)=0
               \quad\Longleftrightarrow\quad |u|=p_j
                              \text{ for some }j\in W .              \tag{3}
$$
This avoids any assumption about negative parameters in the signed-witness theorem.

Take seed $a$ independent of $y$. Adjoin one extra column $w_{N+1}=2x_1$ with any label. Let $M_i$ count all labels including this column and use (1) with $N+1$. The last column and all remaining outputs are unused in the linear combinations. Define
$$
 \begin{aligned}
    G &=J+\|Z\|^2+(a-y)^2+L^2,\\
    H &=u\big(y^2+4(s-t)\big).
 \end{aligned}                                                       \tag{4}
$$
Both polynomials have only homogeneous parts of degrees three and two. No external correcting squares occur. The dimension is
$$
       13+(N+1)+16\sum_i\lceil M_i/16\rceil
                        \le 2N+165 .                                \tag{5}
$$
For $h\ne0$ call a **positive** divisor $d\mid h$ admissible when $d\equiv0\bmod4$, or $d\equiv1\bmod4$ and $d>1$.

**Theorem 2.** At a fixed second output $h$, the set of first outputs in (4) is exactly

| Condition | Set |
|---|---|
| $h=0$ or there is an admissible divisor | $\mathbb Z$ |
| Otherwise, $|h|=p_j$ for $j\in W$ | $\mathbb Z_{\ge0}$ |
| Otherwise | $\mathbb Z_{\ge1}$ |

Thus the image is of Turing degree exactly that of $W$, with a many-one reduction to it and at most one oracle question in reverse. Every nonzero integral scalar projection is the entire lattice specified by its coefficient gcd.

**Proof.** Write $\delta=s-t$. At every $h$ use $u=h,y=1,a=0,\delta=0$. At the truthful table $L=0$ and $G=1$. At least sixteen remaining outputs exist. Changing four of them leaves all $w_j,L,T$ unchanged, and adds four arbitrary squares. This gives the whole positive half-line.

For an admissible $d$ take $u=h/d$ and choose $y=0$ or $1$ so $\delta=(d-y^2)/4>0$. For $h=0$ take $u=y=0,\delta=1$. Use the truthful table with $a=0$, so all ordinary gate slots vanish by induction. The extra slot gives
$$
                        G=y^2-4\delta x_1^2 .
$$
Vary $x_1$ and then use the four unused errors to get every integer.

In all other cases $u\ne0$ and $\delta\le0$, since $\delta>0$ would produce an admissible divisor. Identity (2) gives $G\ge0$. If $G=0$ then $a=y$ and $L=0$ on a truthful table. We have $y\ne0$, since otherwise $4\mid h$. A negative $\delta$ would force every $w_j=0$, impossible with the first slot $a=y\ne0$. Thus $\delta=0$ and $y^2\mid h$, forcing $y^2=1$ by the divisor test. Now $L=yP(X)$ and (3) proves necessity. Conversely take $y=a=1$, $u=h$, the given witnesses and the truthful table with $t=s$. This gives zero. Since $p_j$ itself has no admissible divisor, testing $(0,p_j)$ gives the claimed reduction.

For a primitive row $(b,c)$ and target $m$, if $b=0$ use the positive half-line at $h=m/c$. Otherwise choose $h$ solving $ch\equiv m\bmod |b|$ and divisible by $1+4|b|$, possible by coprimality. The line at $h$ is full. Scaling gives the gcd assertion. $\square$

By the [seven-position stencil](Two-Scores.md#8-four-scores-for-the-scalar-residual-problem-and-seven-for-all-degrees), these two outputs up to a factor of 48 use only the number of independent displacement parameters in (5). The ambient score source can be larger. The first cubic has a nonzero term $t a^2$ with positive coefficient from the first gate, while the second cubic top is independent of $t$. Thus their tops are independent and the seven-position lower bound for reference cancellation applies.

### Which signed-witness input is being used?

The counts above use precisely the nine-signed-witness statement (2) in [the rectangular manuscript](rectangular.md#keeping-all-intermediate-results-in-the-radical). That manuscript cites version 3 of Sun. For reproducibility there is a separate bound from the [ten-witness text of Theorem 1.1](https://arxiv.cnoctave.top/pdf/2609.01594#page=2), which gives ten rather than nine signed witnesses. The gate lists need not be the same.

* Take ten active coordinates for Theorem 1, using $b=16$. This gives at most $2N+162$ variables and guard rank twelve.
* Take eleven active coordinates in (3), using $b=32$. A second application of the block matrix in Section 1, with the $[9,16,16]$ matrix in place of $L_u$, gives $[10,32,32]$. The fixed pair now uses at most $14+2(N+1)+31\cdot11=2N+357$ variables.

No inference from undecidability of the verdict problem alone to a representation of an arbitrary computably enumerable set is required. The input used in each case is the polynomial representation theorem with an external parameter.

### Further savings for a dense monomial list

If all monomials of degrees one through $d$ are computed in order and no intermediate linear combinations are used, there is another option. Take the ordinary uncompressed rectangular products with one column for each monomial of degree below $d$, including the seed. Identify every report $X_i w_\alpha$ with the same variable $Z_{\alpha+e_i}$ whenever its index sum is the same. Here $w_0=a$ and $w_\alpha=Z_\alpha$ for $\alpha\ne0$. Keep the multiplicities in the sums of squares. The identity and induction still hold. This gives $\binom{m+d}{d}-1$ reports in Theorem 1, one per nonconstant monomial. For Theorem 2 add one separate ten-entry extra column with no identifications, leaving ten independent errors. The resulting dimension there is $\binom{10+d}{d}+22$. One can choose the smaller construction for the actual list. For a sparse prefix tree the dense bound need not help.

The [checker](check_gate_columns.py) verifies both composition identities, the ordered substitution, the extra column, and the dense identifications. The cost comparison is between constructions on a specified gate list. No minimality for unrestricted arithmetic encodings or finite-fibre claim for Sun's polynomial is intended.
