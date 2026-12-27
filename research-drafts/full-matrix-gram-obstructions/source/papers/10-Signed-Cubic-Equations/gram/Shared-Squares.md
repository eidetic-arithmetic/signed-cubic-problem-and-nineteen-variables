# Shared squares in cubic Gram images

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

*An audit of the common-table theorem, a classification by overlap and a universality theorem*

The [common-table theorem](common-table.md) at [008ce397](https://github.com/Jason1649/Math/commit/008ce397b3fd287634edcf25c6f2aca2378d3b98) survives the identification of one correcting variable in a pair of scores, even across groups. It survives deletion of that variable altogether. Identifying the entire tuple changes the problem. We give a decision boundary for two scores with arbitrary linear height shifts and arbitrary observations, and for any number of such scores observed in full. **There is no effective decision boundary for arbitrary observations of arbitrarily many fully shared scores.** Even with fixed dimensions, one group and height shifts alone, the images realize every computably enumerable Turing degree.

For orientation, here is the complete two-score classification with a common vector and table, arbitrary linear height shifts in one group, and arbitrary integral observations. The number shared counts literal identifications between the two four-square tuples. Each remaining coordinate is private.

| Shared | Effective test for decidability | Image in the decidable case |
|---|---|---|
| 0, 1 or 2 | (1) | Full observed lattice, with fibre density |
| 3 | (1) | Possible congruence restrictions, Section 5 |
| 4 | Collapse identical positions, then (1) | Sections 3 and 5 explain the loss of saturation |

In each row the other case is c.e.-complete. Section 2 treats one shared square with more general shifts. Section 4 explains the limitation on extending this table. Section 6 compresses the underlying pair.

## 1. The pair and the audit

Write $v=(u,e,\ldots)$, $s=v^tv$, and let $Y$ be symmetric integral. We use [the selector construction](shadows.md#the-two-cubics) and [its source](orbit.md#two-fixed-cubics-and-only-one-moving-value). For a fixed complete c.e. set $K$, represent $\{2^n:n\in K\}$ by [OpenAI, *Single-fold Diophantine representations*, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/main.tex#L41-L66). Substitute four squares per natural witness, multiply by the input $u'$ and expand into product gates and a final linear equation. At positive input this preserves solvability and finite fibres. Append $e=0$ and $u'=u(1-e)$. Denote the quadratics by $q_i$, their linearizations by $q_i^*$, and put

$$
 E=\|Y-vv^t\|_F^2+\sum_i q_i^*(v,Y)^2,\qquad
 G=E+z^2-s^2+\|r\|^2,\qquad H=u(1-4(s-z)).
$$

Here $r$ has four entries. The fourth degrees cancel. At $H=2^n$ the factor $1-4(s-z)$ is an odd signed divisor congruent to one modulo four, hence one. Thus $u=2^n,z=s$. At a rejected input $E>0$ for every table. At an accepted input an honest zero lifts with $r=0$. On truthful tables with only $u,e$ possibly nonzero the residual is $e^2+u^2(1-e)^2$. We assume at least four coordinates besides $u$, as provided by the witness construction. We also use this elementary variant. With $u$ fixed and all coordinates other than $e$ bounded, $E(v,vv^t)=O(1+e^2)$, since no source equation contains $e^2$.

### The original alternative

A group $\alpha$ has its own reference $v,Y,z$ and one $H$. Its scores use $(v+a_j,Y+C_j,z+b_j)$ and initially private $r_j$. The stacked shifts range over the integral points of a rational subspace $D$ across all groups. Write $y=(g_{\alpha j},h_\alpha)_\alpha$, $V=\ker_{\mathbb Q} M$ for integral observations $My$. A group is fixed if $h_\alpha(V)=0$. Let $I$ list its score positions with $a_{\alpha j}|_D=0$, over all fixed groups. The test is

$$
 \xi\in V_{\mathbb R},\quad d\in D_{\mathbb R},\quad
 \lambda_\alpha>0,\qquad
 g_{\alpha j}(\xi)>\lambda_\alpha b_{\alpha j}(d)\quad ((\alpha,j)\in I). \tag{1}
$$

Real closed field decision applies. If infeasible, membership is c.e.-complete. Indeed take $p_n$ with all scores zero and all last entries $2^n$. An attained lift of $Mp_n$ at rejection would give $\xi=y-p_n$ and, at each indicated position,

$$
 g_{\alpha j}(\xi)=E(v,Y+C_j)+2s b_j+b_j^2+\|r_j\|^2>2s b_j.
$$

Take $\lambda_\alpha=2s>0$ separately in each fixed group. Acceptance uses zero shifts and zero corrections. Enumeration gives the upper bound. This direction survives *every* homogeneous identification of corrections. Absorbing each multiplier into $d$ is valid for groupwise direct sums, as in [coupled.md](coupled.md#the-general-classification), but can fail across groups.

### Simultaneous divisors

For finitely many $A_i+B_i k$ with integral coefficients and $B_i\ne0$, any modulus $q>0$ and $0<\eta<2$, there are fixed integers $k_0,c$ with $c>0$ and arbitrarily large positive integers $T$ such that

$$
 k=k_0+cT^{10}\equiv0\pmod q,\quad
 A_i+B_i k=u_i(1-4\delta_i),\quad
 \delta_i/T^{10-\eta}\longrightarrow\infty,\quad |u_i|=o(T^\eta).
$$

Choose a sufficiently negative multiple $k_0$ of $q$ so $R_i=-(A_i+B_i k_0)/B_i>0$. Choose pairwise disjoint prime pairs $p_i,l_i$ with $n_i=p_i l_i$ and $10(p_i+l_i-2)/n_i<\eta$. For every prime in $2q$ or any numerator or denominator of the $R_i$, solve $v_p(c)\equiv v_p(R_i)\pmod{n_i}$ simultaneously by CRT, increasing the solution by multiples of $N=\prod n_i$ until $q\mid c$ and each $c/R_i$ is an integral $n_i$-th power with root divisible by four. Use valuation zero elsewhere. Negative valuations of $R_i$ cause no difficulty.

Set $T=t^N$, $x_i=(c/R_i)^{1/n_i}t^{10N/n_i}$. The affine value is $(A_i+B_i k_0)(1-x_i^{n_i})$. For $n=pl$ the divisor $(1-x)\Phi_n(x)$ has complementary factor $\Phi_p(x)\Phi_l(x)$. The divisor is negative for large $x$, is one modulo four and has degree $n-p-l+2$. This gives the asserted estimates, including both signs of slope. For the original exponent eight even $11,13$ suffice since $10(11+13-2)/143<2$. One may require $T$ divisible by any fixed integer by restricting $t$. With an empty list use $k=qT^{10}$.

### Simultaneous strict slack

If (1) holds, for any $y^0\in\mathbb Z^m$, modulus $q$ and polynomial nonzero on $y^0+V$, the following produces $y^0+k\xi$ avoiding its zeros with $q\mid k$. Choose rational solutions by openness, avoiding zero free slopes, vanishing of any non-identically-zero $a_j$, and lines on which the polynomial vanishes identically. These are proper algebraic exceptions. Clear denominators of $\xi,d$ together. Apply the lemma to the moving last entries and use shifts $T^4d$. The polynomial excludes only finitely many $k$. We verify that *each* score has a deficit tending to positive infinity before correction.

In fixed groups take $u=h_\alpha(y^0)$, $e=\lfloor\sqrt{c\lambda_\alpha/2}\,T^3\rfloor$, other coordinates zero, $z=s$ and $Y=vv^t+\lfloor\epsilon T^5\rfloor\mathrm{Id}$. Then $2s=c\lambda_\alpha T^6+O(T^3)$. At $I$ the uncorrected coefficient of $T^{10}$ is

$$
 c\lambda_\alpha b_j+\epsilon^2\left(\|\mathrm{Id}\|_F^2+\sum_i\ell_i(\mathrm{Id})^2\right),
$$

where $\ell_i$ is the table part of $q_i^*$. Indeed the truthful readings are $O(T^3)$ and the table shifts $O(T^4)$. Choose $\epsilon>0$ small by (1). For $a_j\ne0$ the expanded mixed term is at most $-2\epsilon\|a_j\|^2T^{13}+O(T^{12})$ by positivity of $vv^t$. Every positive term is $O(T^{12})$. The desired values are $O(T^{10})$.

In free groups take the lemma's $u,\delta$, $e=\lfloor\sqrt\delta\rfloor$, other coordinates zero, $Y=vv^t,z=s-\delta$. Then $s\sim\delta$, $z=o(\delta)$, and the shifts are $o(\sqrt\delta)$. The displaced table error is $o(\delta)$, and truthful readings of size $O((1+|u|)(1+\sqrt\delta))=o(\delta)$ change by $O(T^4)$. Hence the uncorrected score is $-\delta^2+o(\delta^2)$. This proves strict slack and allows bounded changes of the reference tables in either construction. Four private squares now give the full lattice $M\mathbb Z^m$ and Zariski density in every specified fibre class $y^0+q(V\cap\mathbb Z^m)$.

The final rational-function argument of the original also checks out. With zero shifts the selector $e=1$ gives a simultaneous section over $\mathbb Q(i)$ by using $(g/2,(g-2)/(2i))$ in each private block. Clearing denominators and restricting gives polynomiality. For top score degree $b$, separate monomials of private degree $2b$ by their first coordinates. A coefficient of degree $a$ in last values pulls back to degree $3a$ by independence of the disjoint cubic tops. Thus $2b+3a\le3$, and subtracting linear scores finishes the argument. Two private coordinates per score suffice for this algebraic step.

## 2. One shared square and the sharp seven-position bound

**Theorem 1.** Keep arbitrary $M,D$. In each group mark at most seven positions. Give each marked score just three private squares. One may add any homogeneous linear sharing of additional correcting variables there, including a single common fourth square across groups. Unmarked scores keep four private squares. Both alternatives of (1), including density, are unchanged.

We use four diagonal table entries absent from all $q_i^*$. The selector indices $u,e$ give two. Two further ones can always be obtained in the source construction. For example, implement the expanded monomials starting each product chain with $u'$ and using fresh intermediate variables, multiplying one original factor at a time. No witness coordinate is ever squared in a gate. Alternatively add forced-zero coordinates before forming the pair. For an already fixed gate list the exact requirement here is four such entries, or the substitute below.

**Substitute for the original pair.** Even if the gate order was fixed differently, one can use $Y_{uu},Y_{ee}$ and two unused off-diagonals with norm weights two. Indeed $u,e$ occur only in the selector, so $Y_{u j},Y_{e j}$ for any other $j$ are unused. The form $x^2+y^2+2z^2+2w^2$ represents every nonnegative integer. In a four-square representation two terms have equal parity, and $a^2+b^2=2((a+b)/2)^2+2((a-b)/2)^2$ for those two. Thus no change of the original pair is needed.

**Translation lemma.** For any at most seven integers $N_j$ there is a residue $t$ modulo $512$ such that every $N_j-t$ is certified to be a nonzero three-square value locally at two. Precisely, after removing a power of four its residue is in $\{1,2,3,5,6\}$ modulo eight, as certified by the chosen precision.

Let $c_r$ count the inputs in class $r$ modulo four. Some $r$ satisfies $c_r\le3$ and $c_{r-1}\le1$ (indices cyclic). Otherwise every class of size below two has a successor of size at least four. Pair each such class with that successor, disjointly, to get total at least eight. Choose $t\equiv r\pmod4$ avoiding $N_j-t\equiv7\pmod8$ for the at most one predecessor. Only the $c_r$ divisible differences remain. Write $t=r+4w$ with parity of $w$ now fixed. For each remaining $m=(N_j-r)/4$, exclude

$$
 m-w\equiv7\pmod8,\quad 28\pmod{32},\quad112\pmod{128},\quad 0\pmod{64}.
$$

Of the 64 choices of $w$ modulo 128 of that parity, the first exclusion costs at most 16 and is disjoint in parity from the others, which together cost at most $4+1+2=7$. Three lists cannot exhaust 64 choices. This proves the lemma.

Apply strict slack, setting all extra shared corrections to zero. In each group the four unused reference errors relative to $vv^t$ can be set to zero modulo 512 by bounded changes. Take $512\mid T$, so every displaced table error at those entries agrees modulo 512. Compute the marked deficits $N_j$ and add a bounded representation of the lemma's $0\le t<512$ to those entries. This increases every uncorrected score in the group by $t$ modulo 512 and preserves strict slack asymptotically. Legendre's three-square theorem fills the marked deficits and Lagrange fills the rest. The negative direction was proved in Section 1.

The bound is sharp for uniform full-lattice attainment. Take eight scores with identical arguments, one common fourth square and three private squares each. Observe $g_j-g_1$ for $2\le j\le8$. The test has no fixed group, yet differences $1,\ldots,7$ would force all eight residues among the private sums, including seven. Thus a local obstruction already appears with eight. This is a failure of saturation, not a proof of undecidability.

### Arbitrarily many positions with a common base

There is an exact local test beyond seven if all the marked scores of each group have the same $a_j,C_j$ as maps on $D$. Height shifts remain arbitrary. Write $x_j$ for their extra correction vectors subject to any joint homogeneous rational linear restrictions, and retain three private squares each. In the feasible case of (1), membership of a target $m_0$ is equivalent to the following test.

* Find one integral $y^0$ with $My^0=m_0$ by Smith reduction. If none exists, reject.
* Over $\mathbb Z_2$ take $y$ in the closure of that affine lattice, $d,x$ in the closures of their allowed lattices, and unrestricted scalars $z_\alpha,L_\alpha$ per group. Require each
$$
 g_j(y)-L_\alpha-(z_\alpha+b_j(d))^2-\|x_j\|^2
$$
to be a sum of three squares in $\mathbb Z_2$.

This is effective even without valued-field elimination. Lattice closures are given by integral bases with 2-adic coefficients. Necessity follows by taking the common non-height part for $L_\alpha$. For sufficiency decrease each $L_\alpha$ by $4^k$ for sufficiently large $k$. Every zero becomes locally admissible with finite precision, and nonzero admissible values stay admissible. Indeed the nonzero local criterion is exactly the finite test after dividing out fours, by reduction modulo eight and Legendre applied to positive representatives followed by compactness. Fix a common precision $Q=2^l$ certifying them all. Thus search in parallel for such a certificate and for an insoluble reduction modulo a power of two. If every finite reduction with the private squares is soluble, compactness gives a local solution, so one search terminates.

Choose integral representatives of the lattice parameters to this precision and start the Section 1 construction at that representative of $y$. Add the chosen bounded shift representative to $T^4d$ and keep the chosen extra corrections bounded. Require $Q\mid T,k$. In fixed groups prescribe $s\equiv z_\alpha\pmod Q$, and in free groups prescribe $s\equiv z_\alpha+\delta\pmod Q$. This is possible by adjusting $e$ by $O(Q)$ and three other non-input coordinates by $O(Q)$, using four squares modulo $Q$. Only $u,e$ can grow. Additional bounded coordinates preserve the reading bounds since the only appearance of $u,e$ in the equations is in the selectors. In particular the changed free height is still $o(\delta)$. The common non-height part can now be prescribed modulo $Q$ by the unused entries from Theorem 1, setting their errors relative to the common *displaced* vector and table as required modulo $Q$. These are bounded adjustments. All strict deficits still grow, so Legendre and Lagrange finish. Infeasibility remains complete. We make no general local sufficiency claim for unequal vector or table shifts.

## 3. One entire tuple shared by two scores

Use one group, a common $v,Y,r$, and **height shifts only**, $b=(b_1,b_2)\in B\cap\mathbb Z^2$ for a rational subspace $B$. Set
$$
 w_j=z+b_j,\qquad
 g_j=E-s^2+w_j^2+\|r\|^2,\qquad
 h=u(1-4(s-z)),\qquad
 F(z,b)=g_1-g_2=(b_1-b_2)(2z+b_1+b_2).                         \tag{2}
$$

**Theorem 2.** For every integer observation matrix on these three outputs, first collapse identical positions as described below. Then (1) is an exact decidability test. Infeasibility gives c.e.-completeness. Feasibility gives decidability, with possible missing lattice values. In fact the algorithms below for moving $h$ require only finite congruences and a difference of squares test.

For the proof of the nonduplicate case assume that the two height maps on the shift space are distinct. We first give the full-observation proof in arbitrary length, since it explains why two is exceptional.

### Full observation in any length

**Theorem 3.** Use (2) with $m$ scores and $B\subseteq\mathbb Q^m$. Full membership is decidable exactly when
$$
 \mathbf1-\rho\sigma\in B,\qquad
 \sigma\in\{\pm1\}^m,\quad \rho\in\mathbb Q,\quad |\rho|<1                \tag{3}
$$
for some choices. Otherwise it is c.e.-complete. This is a finite rational linear test.

At the dyadic target with all scores zero, $z=s>0$ and the $w_j$ have a common absolute value. At rejection $E>0$ forces that value below $s$, proving necessity of (3) for false acceptance. Honest lifts prove hardness when (3) fails.

Suppose (3) holds. For equal requested scores and any $h$, use $u=h,z=s$, make $s$ divisible by the denominator of $\rho$, and take $b=s(\rho\sigma-\mathbf1)$. To arrange divisibility, represent $-h^2$ modulo that denominator by four squares, then send $e$ to infinity in its class keeping the others bounded. The base score $E-(1-\rho^2)s^2$ tends to minus infinity on the truthful table. One common four-square correction suffices.

For unequal scores enumerate the finitely many possible $w$ by factoring one nonzero difference $w_i^2-w_j^2$ and testing all remaining squares. For each $w$ solve $w-z\mathbf1\in B$ in integral $z$. If $\mathbf1\in B$, any successful test permits arbitrary $z$, so use $u=h,z=s$ and let $e$ grow with $w$ fixed. If $h=0$, even a single allowed $z$ suffices by taking $u=0$ and again letting $e$ grow. In both cases the common deficit tends to positive infinity. Otherwise $z$ is unique and $h\ne0$. Enumerate signed divisors $u$ of $h$, obtaining $s=z+(1-h/u)/4$. Enumerate vectors of that norm and prescribed first coordinate. The bound $\|Y-vv^t\|_F^2\le g_1+s^2-w_1^2$ leaves finitely many tables, and the common remaining deficit must be nonnegative. This completes the algorithm.

For two positions (3) is equivalent to $B$ containing a strictly positive vector. Indeed normalize such a vector by its arithmetic mean to get $(1+d,1-d)$ with $|d|<1$. This is exactly (1) for full observation. For three positions the line spanned by $(1,2,3)$ passes (1) but fails (3) because its nonzero vectors have three distinct coordinates. Thus sharing can create hardness even with all outputs visible. For two positions $B=\mathbb Q^2$ already misses score difference two modulo four.

### Fixed last value, incomplete observation

First solve $My=m_0$ in integers, rejecting an empty fibre. Row reduction over the rationals is harmless when targets are transformed with the rows. If $h$ is fixed and no score is read, every $h$ occurs. Otherwise, apart from full rank, there is one score equation $A g_1+B' g_2=L$ with coprime integral coefficients, after clearing denominators and dividing content.

If $A+B'=0$, only the difference is required. A zero difference always occurs. For a nonzero difference enumerate $w$ as above. When $h=0$ any compatible $z$ works. When $h\ne0$ enumerate $u\mid h$ with $\delta=(1-h/u)/4$ integral, and ask for an allowed integral $z$ with $z+\delta\ge u^2$. Four other coordinates represent the rest. No score bound is required.

Otherwise orient so $S=A+B'>0$. Feasibility is precisely that $A b_1+B'b_2$ is nonzero as a functional on the shift space. In that case test
$$
 A(z+b_1)^2+B'(z+b_2)^2\equiv L\pmod S                         \tag{4}
$$
over the allowed shift lattice and arbitrary $z$. Necessity is immediate. Lift the residues with $u=h,z=s$ using four squares as above. Take a fixed integral lift $b$ making $2(A b_1+B'b_2)$ sufficiently negative, by adding multiples of $S$ times an allowed direction. On the truthful table the left score combination before correction is
$$
 S E+2s(A b_1+B'b_2)+A b_1^2+B'b_2^2.
$$
The bound on $E/s$ along the chosen progression of $e$ is independent of $b$. Hence this expression tends to minus infinity, and (4) permits exact correction in steps of $S$.

### Moving last value

If the common score direction $(1,1,0)$ is in the kernel, observations impose at most one independent condition on $(g_1-g_2,h)$, since $h$ moves. With no condition accept. Otherwise parametrize the integer solutions of that condition as $(P+Qt,C+ct)$ with $c\ne0$. For a rank-two observation with common score direction outside the kernel, parametrize the whole output line by
$$
 (g_1,g_2,h)=(A_1+a_1t,A_2+a_2t,C+ct),\qquad
 P=A_1-A_2,\quad Q=a_1-a_2,\quad c\ne0 .
$$
The following argument works in both situations, with the individual score bounds omitted when unobserved.

If $Q=0$ test $F(z,b)=P$ by the difference factorization and linear compatibility above, taking $z=b=0$ if $P=0$. Fix such $z,b$. Choose $t_0$ with $u=C+ct_0\ne0$ and vary $t=t_0+4u k$. Then $s=z-ck$ can be any member of an unbounded positive progression. Realize it with $u$ fixed, $e$ growing and all other coordinates bounded, by first solving the norm congruence using four squares and then growing $e$ in class. With $w$ fixed the score before correction is $-s^2+O(s)$ and the targets are $O(s)$.

If $Q\ne0$, the exact test is
$$
 F(z,b)\equiv P\pmod{|Q|}.                                        \tag{5}
$$
Since the positions are distinct, choose a lift of (5) with $b_1-b_2\ne0$, then vary $z$ by multiples of $Q$ to obtain $t_0=(F-P)/Q$ with $u=C+ct_0\ne0$. Hold $u$ fixed. Now change $b$ by multiples of $4uQ$ times a lattice direction with nonzero difference. At the same $z_0$ the resulting $t_1$ satisfies $t_1\equiv t_0\pmod{4u}$. Fix the new $b$ with $|d|=|b_1-b_2|$ so large that
$$
 |R|>4|Q u|,\qquad R=4uQ-2cd.
$$
For $z=z_0+4uQk$ we have $t=t_1+8udk$ and
$$
 s=z+(1-(C+ct)/u)/4=s_1+Rk .
$$
Choose the growing norm progression as before. Then $|w_j|/s\to |4uQ/R|<1$, the targets are $O(s)$ and truthful $E=O(s)$. This gives a common nonnegative deficit, proving sufficiency.

It remains to treat rank one with $A g_1+B'g_2+C'h=L$ and $S=A+B'>0$ after orientation. Test the equation modulo $S$ with $g_j$ replaced by $(z+b_j)^2$ and $h=u(1-4\delta)$ for arbitrary residues $u,z,\delta$ and allowed $b$. These residues can be realized with $s\equiv z+\delta\pmod S$ by bounded non-input coordinates. Keep them and $b$ fixed, choose $\delta$ sufficiently large positive in its class, and grow $u$ in class, setting $z=s-\delta$. On truthful tables $E=O(1+u^2)$ independently of $\delta$. The score combination has term $-2S\delta s+2s(A b_1+B'b_2)$ in addition to $SE$ and bounded terms, and $C'h=O(|u|)$. Thus the value tends to minus infinity and the congruence suffices.

### Identical positions and the precise test

If $b_1=b_2$ identically, **first collapse the duplicate columns** by substituting $g_1=g_2=g$ in $M$. Apply (1) to the resulting one-score problem with the common shift. The original common-table theorem applies verbatim. Throughout Theorem 2 the test is understood after this collapse. It matters: reading $g_1$ and $h+g_1-g_2$ with $B=0$ hides $h$ in the formal three-dimensional kernel but reads the hard pair exactly. For distinct positions the preceding cases prove Theorem 2 with no preprocessing.

## 4. Why the general classification is impossible

**Theorem 4.** Fix the Gram pair once and for all. Even with one group, one common correcting tuple, height shifts alone, and observations ignoring $H$, the observed images realize all c.e. Turing degrees. There are fixed finite dimensions and a fixed shift space for which it is undecidable from the observation matrix whether membership is decidable, even under the promise that it is either decidable or c.e.-complete. In fact the index problem of decidable membership is $\Sigma^0_3$-complete.

We prove an exact image statement. Merely embedding a hard slice would not establish the upper reduction.

### A homogeneous quadratic map with one prescribed exceptional line

Let $W\subseteq\mathbb N$ be c.e., viewed as a subset of the signed integers rejecting negative inputs. By the [Davis–Putnam–Robinson–Matiyasevich theorem](https://mathworld.wolfram.com/Davis-Putnam-Robinson-MatiyasevichTheorem.html) choose integral quadratics $q_i(X)$, $1\le i\le m$, such that $\exists X$ with $X_1=n$ and all $q_i=0$ is equivalent to $n\in W$. Use four squares for natural variables, including a constraint on $X_1$, and product gates. Let $d=\dim X$ and homogenize to $q_i^h(X,t)$ of degree two. We can keep dimensions and monomial supports bounded uniformly by applying this construction once to the universal c.e. relation $(e,n)\mapsto n\in W_e$ and specializing the index $e$. The index is a coefficient, not a free witness.

We construct a homogeneous integral quadratic map with output $(B,J,Q,L)$ where $J$ is a vector of length $a=\max(8m,d+4)$ and $Q$ of length $m$. Its exact image is

| Level | Attained values |
|---|---|
| $B<0$ | none |
| $B=0$ | $J=0,L=0$, arbitrary $Q$ |
| $B=1$ | all except $(J,Q,L)=(0,0,n)$ for $n\notin W$ |
| $B\ge2$ | all |

Take selector variables $t$ and $b_\nu$ with modes $\nu=(i,\epsilon,k)$, $1\le i\le m$, $\epsilon=\pm1$, $1\le k\le a$. Add five variables $f_0,\ldots,f_4$. Put
$$
 B=t^2+\sum_\nu b_\nu^2+2\sum_{j=0}^4 f_j^2.
$$
For each $i$ introduce four-vectors $p_i,n_i$. Begin with
$$
 J=tU,\qquad Q_i=q_i^h(X,t)+\|p_i\|^2-\|n_i\|^2,\qquad L=t X_1 ,
$$
where $U$ concatenates all $p_i,n_i$ and enough fresh entries to reach length $a$.

Add the following terms for **every** mode $\nu=(i,\epsilon,k)$.

1. To $J$ add $b_\nu U_\nu$. Choose four slots containing $k$, and $d$ disjoint slots, by a rule depending only on $k$. Place $n_i$ in the four slots for $\epsilon=+1$ and $p_i$ there for $\epsilon=-1$. Place $X$ in the $d$ slots in the same order for both signs. Fill the remaining slots with fresh variables.
2. To $Q_i$ add $\epsilon b_\nu^2$. To each $Q_j$ with $j\ne i$ and to $L$ add $b_\nu$ times a separate fresh variable.

Finally add $f_0$ times separate fresh variables to every coordinate of $J,Q,L$. All expressions are homogeneous quadratic.

**Verification.** At level zero all selectors vanish. With $X=0$, the norm differences supply arbitrary $Q$. At any level $B\ge2$ set $f_0=1$, $t=0$ or $1$ according to parity, all $b=0$, and realize $(B-2-t^2)/2$ with the other four $f$'s. The final fresh variables give every target.

At level one exactly one ordinary selector is $\pm1$. In a mode with $J=0$ the forced $X$ and the four forced entries vanish. The distinguished $Q_i$ is then $\epsilon(1+\|v\|^2)$ for the free four-vector $v$. Hence every target with $J=0,Q\ne0$ is attained by choosing a nonzero coordinate and its sign. No such mode reaches $J=Q=0$. There $t=\pm1$ forces $U=0$ and the equations are $q_i(tX)=0$, $L=(tX)_1$. This gives exactly $W$.

If $J\ne0$, take $k$ with $J_k\ne0$, any $i$, and set the chosen mode selector to $+1$. With $D$ the squared norm of the four selected entries of $J$, we have $D\ge1$. The value $A=q_i^h(X,0)$ is the same for both signs because the $X$ slots agree. The positive mode reaches every $Q_i\ge A+1-D$, and the negative mode every $Q_i\le A-1+D$. These intervals cover all integers. Every other coordinate is free. This overlap is essential for the reverse reduction.

### Realization by height differences

Let $x$ list all inputs of this quadratic map. Use scores at height shifts $0$, $\pm x_i$ and $\pm(x_i+x_j)$ as needed. The displacement space is the graph of these linear forms, with each $x_i$ present as a coordinate, so taking integral points introduces no denominators. Write $G(l)$ for the score at shift $l$. Then
$$
 D(l)=G(l)+G(-l)-2G(0)=2l^2,\qquad
 D(x_i+x_j)-D(x_i)-D(x_j)=4x_ix_j .
$$
Thus integral rows recover four times each output, independent of all reference variables. It suffices to take one fixed list for the universal relation. Each output row annihilates the common correction. With bounded monomial support one needs only $1+2N+2E_0$ scores for $N$ inputs and $E_0$ distinct mixed monomials. There is also a smaller version using $G(x_i+x_j)-G(x_i)-G(x_j)+G(0)=2x_ix_j$, requiring only $1+2N+E_0$ scores and giving scale two throughout.

Membership first tests divisibility by the common scale and then uses the table above, with at most one query to $W$. The exceptional line gives the reverse many-one reduction. In particular intermediate c.e. degrees occur by Friedberg–Muchnik. For the undecidable promise version take $W_e$ empty until machine $e$ halts and then enumerate a fixed complete set from the beginning. The membership index problem in general is at least as hard as the classical $\Sigma^0_3$-complete index set [Miller, Proposition 40.4](https://people.math.wisc.edu/~awmille1/old/m773-07/cmpthy.pdf#page=105) $\mathrm{REC}=\{e:W_e\text{ is recursive}\}$. For the upper bound ask for an index enumerating a complement. Disjointness is $\Pi^0_1$ and covering every output is $\Pi^0_2$, uniformly since the image is c.e. This proves the exact complexity.

The result concerns the unrestricted **number of observed linear combinations**, already in some fixed finite dimensions. It does not make every shared image hard. It explains why no effective extension of (1) can partition the entire class into decidable and undecidable cases. The construction cancels the cubic part and uses many output equations. It gives no undecidability result for one signed cubic.

## 5. The two intermediate overlaps

**Theorem 5.** In the two-score height model of Section 3, share exactly $j$ of the four correcting coordinates, $0\le j\le3$, with the others private. For every observation matrix, (1) on the original two positions is the exact decidability criterion. For $j\le2$ feasibility gives full lattice attainment with the density assertion. For $j=3$ there can be congruence obstructions. Only at $j=4$ should identical positions be collapsed as in Theorem 2.

### Two private squares per score

**Short difference lemma.** Every $D\ge1$ admits
$$
 D=a^2+b^2-c^2-d^2,\qquad c^2+d^2=O(\sqrt D)
$$
with an absolute constant. Choose a power of three $m$ between $D^{1/4}$ and $3D^{1/4}$. We can take $a=\sqrt D+O(1)$ so $a^2-D$ is a square modulo $m$. For $D\equiv0,2\pmod3$ choose $a\equiv1,0\pmod3$ respectively, giving a unit square by simple-root lifting. For $D\equiv1\pmod3$ take $a^2\equiv D+9\pmod{27}$, possible by the same lifting. Then $(a^2-D)/9$ is a unit square in $\mathbb Z_3$. In all cases the selected class has modulus at most 27. Pick $d=O(m)$ with $d^2\equiv a^2-D\pmod m$ and parity making $R=D-a^2+d^2$ odd. Then $R=O(\sqrt D)$, and
$$
 b=(R/m+m)/2,\qquad c=(R/m-m)/2
$$
are integral of size $O(D^{1/4})$. This proves the claim.

In fact one can delete both shared coordinates. The unused table entries of Section 2 supply a common four-square correction at no additional variable cost. Set their errors to zero initially. For height shifts only, take truthful reference tables in the strict-slack proof. In fixed groups both deficits exceed a positive constant times $T^{10}$ and are $O(T^{10})$. In moving groups both are asymptotic to $\delta^2$. Apply the lemma to their absolute difference, reversing positions if needed and using zeros for equality. The smaller deficit more than covers the smaller private sum. Fill the identical remainder by the unused entries. This proof works simultaneously for any number of groups of two with arbitrary coupled height shifts. It also allows other groups with only ordinary four-private-square positions. The common adjustment is made separately in each pair group.

### One private square per score

Here we return to exactly two scores in one group. Call the private variables $x_1,x_2$. The common three squares and the unused table entries supply any nonnegative common correction. On truthful tables one may simply use the three squares and the error at $Y_{uu}$. Infeasibility in (1) still proves hardness. We give the algorithms under feasibility.

**Fixed $h$, one additional equation.** For $S>0$ in (4) insert $x_j^2$ beside $w_j^2$, test the congruence and hold $x_j$ fixed in the lift. For a pure difference $P$ test whether $P-F(z,b)\not\equiv2\pmod4$ for some allowed residues. These are exactly the differences of two integral squares, since odd numbers and multiples of four factor with equal-parity factors. Lift $z=s$ in class with $u=h$, then choose the private squares. No size condition is needed.

**Full observation.** Here the shift space contains a strictly positive integral vector $(p,q)$. If $P=g_1-g_2\not\equiv2\pmod4$, use fixed private values realizing $P$ and take $w_1=-w_2$ by the normalized positive vector in Theorem 3. The spare common correction suffices. If $P\equiv2\pmod4$ and all allowed shifts have equal parity between their two entries, $F$ is a multiple of four, so reject. Otherwise choose $(p,q)$ strictly positive with opposite parity by adding an even multiple of a positive vector to an opposite-parity one.

Set $u=h,z=s,b=(p,q)t$ and impose $2s+(p+q)t=1$, so $F=(p-q)t$. Take a large fixed odd integer $m$ coprime to $p-q$ and prescribe odd $t$ with $(p-q)t\equiv P\pmod m$. This specifies an integral class of $s$ modulo $(p+q)m$. Grow $e$ in class as before with $s$ in this progression, keeping the other coordinates bounded. Then
$$
 x_1+x_2=m,\qquad x_1-x_2=(P-(p-q)t)/m
$$
give integral values since both right sides are odd. We have $|w_j|/s\to\theta=|p-q|/(p+q)<1$ and $|x_j|/s\to\theta/m$. Choose $m$ so $\theta^2(1+m^{-2})<1$. The common deficit tends to infinity, proving attainment.

**Moving $h$.** For rank one with nonzero score sum use the final congruence of Section 3 with $x_j^2$ added beside $w_j^2$, fixing the chosen private residues as integers throughout the lift. For the remaining cases parametrize difference and last value by $(P+Qt,C+ct)$ as there. The exact test is
$$
 P+Qt-F(z,b)\not\equiv2\pmod4
$$
for some allowed residues. For $Q=0$ fix $z,b,x_1,x_2$ and use the growing norm progression of Section 3. For $Q\ne0$ fix $z,b$ and choose $t_0$ in the good class with $u=C+ct_0\ne0$. Factor $P+Qt_0-F=lm$ with $l,m$ of the same parity, allowing zero. Replace $l$ by $l'=l+8uQj$ of arbitrarily large absolute value. With $m$ fixed this changes $t_0$ to $t_1=t_0+8ujm$, preserving $h\equiv u\pmod{4u}$. Now set
$$
 x_1-x_2=l',\quad x_1+x_2=m+8uQk,\quad
 t=t_1+8ul'k,\quad s=s_1-2cl'k,
$$
where $s_1=z+(1-(C+ct_1)/u)/4$. Realize a growing norm in this progression. Both $|x_i|/s$ tend to $|2uQ/(cl')|<1$ for large enough fixed $|l'|$. Since the heights are fixed and the targets are $O(s)$, the common correction completes the lift. This includes identical height positions because the private squares still distinguish them.

For example, with no shifts and only the difference observed, the image for $j=3$ omits exactly $2\bmod4$, whereas for $j=4$ it is just zero. For $j=4$, reading $g_1,h+g_1-g_2$ with no shifts even changes decidability relative to $j=3$.

## 6. Fewer variables in the cubic pair

The preceding results eliminate external correction variables. The larger saving is in the table itself. We give a source-sensitive bound without assuming an explicit size for a single-fold universal polynomial.

**Theorem 6.** Let $n$ be the number of scalar coordinates of the quadratic source including $u,e$, and let $m$ count distinct required off-diagonal products among the other $d=n-2$ coordinates. The fixed pair can be built with no external corrections and at most
$$
 n+1+2n-1+
 \left\lceil d/k\right\rceil\left(k(k+1)/2+2^{k-1}-1\right)
 +d^2/(2k)+km                                                       \tag{6}
$$
variables for any $1\le k\le d$. It has the dyadic finite-fibre property, the half-plane, progression and density conclusions and the rational cancellation property of [shadows.md](shadows.md). For sparse product circuits with $m=O(n)$ this is $O(n^2/\log n)$ instead of a full quadratic table. One can always take the smaller of this construction and the original symmetric table without the four external variables. With a rank-$r_0$ homogeneous linearized source system, a further reduction by $r_0$ is available for the hard dyadic test alone.

**Preprocessing.** One may use just three signed variables per natural witness before expansion. The polynomial $x^2+y^2+z(z+1)$ takes exactly the nonnegative integers with finite fibres. Represent $4w+1$ by three squares using Legendre, observe that precisely one entry is odd, and divide out the factors of two. This substitution has zero constant term. Product chains starting with $u'$ keep the number of distinct required products linear in the number of coordinates, since each product gate adds one variable. The count in (6) is in terms of the resulting source, not the number of variables in an unexpanded high-degree polynomial.

**A table adapted to the products.** We construct integral quadratics $F_l(v)$ with positive weights $c_l\in\{1,2\}$ satisfying
$$
 \sum_l c_l F_l(v)^2=s(v)^2 .
$$
Every diagonal and required product occurs individually. Retain the $2n-1$ entries touching $u,e$, with off-diagonal weight two, and partition the remaining coordinates into consecutive blocks of size $k$ (last possibly shorter). Keep all products within each block. For each block $A$ and the entire suffix of later blocks, remove from the suffix every column incident to a required product with $A$. Keep its products with *all* of $A$ separately. This costs at most $km$ entries in total. For the remaining rectangular part use the following integral composition.

On the exterior algebra of $\mathbb R^{k-1}$ in the orthonormal wedge basis of size $b=2^{k-1}$ let $J_i$ be exterior multiplication by basis vector $i$ minus its adjoint. These signed permutation matrices satisfy $J_i^t=-J_i$ and $J_iJ_j+J_jJ_i=-2\delta_{ij}I$, by the wedge and contraction relations. Consequently
$$
 \left\|\left(x_1 I+\sum_{i=1}^{k-1} x_{i+1}J_i\right)y\right\|^2
   =\|x\|^2\|y\|^2 .
$$
Use the block as $x$, padding by zeros. Group the remaining suffix into chunks of size $b$ with zero padding. Take the $b$ output bilinears with weight two per chunk. This is the elementary real Clifford composition, with integral coefficients. Complex sum-of-squares formulas would not justify the needed positivity.

The suffix lengths sum to at most $d^2/(2k)$, since every block with a nonempty suffix has size $k$ and the disjoint rectangles occupy at most $d^2/2$ pairs. Padding adds at most $b-1$ entries per block. This proves the table bound in (6). Take $k$ near $\tfrac12\log_2 d$, with $k\ge1$. The diagonal, product and padding terms are then lower order for sparse sources.

**The cubic and its image.** Use one integer $Y_l$ per report and replace the first score by
$$
 G_c=\sum_l c_l(Y_l^2-2Y_l F_l(v))+z^2+\sum_i q_i^*(v,Y)^2 .
$$
The linearizations use the retained individual products. The identity gives $G_c=\sum c_l(Y_l-F_l(v))^2+\sum(q_i^*)^2+z^2-s^2$. At the dyadic tests $H$ forces $z=s$ and then $G_c=0$ forces all reports to be truthful. The unused $uu,ee,uj,ej$ entries have weights $1,1,2,2$ as in Section 2. On the selector $e=1$ they provide every nonnegative increment. Thus for every $u,\delta$ one attains
$$
 h=u(1-4\delta),\qquad g\ge 1+\delta^2-2\delta(u^2+1).
$$
In particular take $\delta=0$ for the half-plane. On a progression $(g+at,h+bt)$ with $b\ne0$, take $\delta=|b|$ and solve $1-4\delta\mid h+bt$ on one class. The quadratic endpoint gives both tails there. Taking instead $\delta=(p+1)/4$ for finitely many primes $p\equiv3\pmod4$ avoiding $b$, the upper density of exceptions on either tail is at most $\prod_p(1-1/p)$, arbitrarily small by Dirichlet's reciprocal-prime theorem. For a polynomial section over $\mathbb Q(i)$ use $uu,ee$ errors $g/2,(g-2)/(2i)$ at $u=h,e=1,\delta=0$. The cubic tops restrict to $-2u^2Y_{uu},-4u^3$ and are algebraically independent. The section and the top-degree test give exactly the original rational cancellation conclusion.

The two-score height constructions also work with this compressed table. For the arbitrary-displacement strict-slack proof with private corrections replace the diagonal increment by the same increment on the retained diagonal entries. In a fixed group the reference vector is supported on $u,e$, so $\sum c_l F_l(v)F_l(v')=(v^t v')^2$ exactly. This is the positivity actually needed there. In free groups quadratic continuity gives the same error estimate. No global nonnegative kernel assumption on the compressed forms is required.

**Eliminating reports for the hard slice.** For the dyadic decision alone impose $q_i^*(v,Y)=0$ identically by parametrizing its saturated integer kernel in $(v,Y)$ via Smith form. Use the resulting linear substitutions in both cubics, leaving $z$ independent. The parameterization is bijective on this lattice, so finite tested fibres and the precise yes instances persist and the count drops by its rational rank $r_0$. If a specialization lowers the degree, the degree bound is still three. This elimination does not preserve the selector argument for the half-plane. Neither it nor (6) supplies an absolute numerical minimum.

## 7. Scope and verification

The later [entrywise sharing result](entries.md#a-decision-and-the-change-of-one-slot) addresses one scalar observation with arbitrary affine square arguments, independently partitioned table entries and constant table offsets. [Directions](directions.md#seven-directions-and-eight) counts linear table variations for that scalar question. [Density](density.md#a-quantitative-obstruction-on-the-whole-level) concerns selection from trace fibres. These developments, checked through [6aa21e90](https://github.com/Jason1649/Math/commit/6aa21e90ae7e908995a07fdf54ae97f4353cd6d6), do not supply the simultaneous equations used in Section 4. None is needed for our proofs.

The [source checkpoint](https://github.com/Jason1649/Math/commit/008ce397b3fd287634edcf25c6f2aca2378d3b98) and the later main comparison through [864288c0](https://github.com/Jason1649/Math/commit/864288c09f4566962846d7e6a16bb45377f0e467) were checked before the extension. The original [common-table](check_common_table.py), [coupled](check_coupled.py), [independent](check_independent.py) and [pair](check_shadows.py) checks were rerun. These test sample sources and finite arithmetic. The [new checker](check_shared_squares.py) tests the local covering argument, short differences, selectors, the moving-height lift and the compressed identity. The mathematical assertions rely on the proofs above.

The open small cases include arbitrary unequal vector and table shifts for two fully shared scores and the sharp minimum number of scores or independent observations needed for universality. Theorem 4 rules out a general effective classifier even in the height-only model. It leaves meaningful restricted classifications, including the complete two-score overlap table, and says nothing decisive about a single unrestricted cubic equation.
