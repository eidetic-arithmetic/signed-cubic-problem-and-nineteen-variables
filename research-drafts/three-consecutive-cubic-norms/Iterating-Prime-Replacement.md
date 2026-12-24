# Iterating prime replacement at shift two

23 December 2026 · [Handoff, V.C and X](A-Taxonomy-of-Approaches-to-Three-Cubic-Norms.md) · [Thread](README.md)

## 1. The state that survives

Use [Three Consecutive Cubic Norms](Three-Consecutive-Cubic-Norms.tex) §§25–28, with $M=108$, $X<t\le 2X$, $t\equiv3\bmod M$, positions $t-i$ for $i=0,1,2$, inert primes outside $M$ in the pure cubic field, and $H=H_4\asymp X/\log X$ in the notation of §25. The fixed factors $3,2,1$ make no difference to these tests. Let $C$ count strict successes. We work along a hypothetical sequence $C=o(H)$. This also follows from failure on the same scale of the original local lower bound. The converse implication is unnecessary.

Put $L=\log X$, $h=L^{-B}$ for fixed $B>0$, and $z=X^{2/5}$. The initial states have exactly one inert factor with multiplicity across the triple, above $X^{.319}$. Subsequent states have **all** inert factors above $z$, with at least one present. At any subsequent state select any inert factor $p$ at any position $i$. Write $t-i=ap$ without dividing out the fixed factor. Replace it by
$$
t'=aq+i,\qquad q\equiv p\pmod M
$$
with $q$ completely split in the same logarithmic interval as $p$, keeping both $aq+i-j$ for $j\ne i$ free of inert factors through $z$. We use the §28 intervals, partitioning separately below and above $z$ with log lengths in $[h,2h]$, up to $X^{1-\eta}$. Discard vertices with a mark above that ceiling. At a subsequent state the cofactor may still have an inert divisor. It has at most one, above $z$. Thus a second move at that same position clears it. No third consecutive move there is possible.

**Theorem.** For every fixed positive integer $k$, one can choose a fixed $\eta>0$ so that $\gg H$ initial states admit depth $k$ trees of legal failed histories. At every internal node **every** choice of inert mark has at least
$$
c h p/L^{5/3}
$$
distinct children in the tree for an absolute $c>0$ with $M$ fixed. All nodes remain in the progression and height window. Different branches may describe the same integer. The constants in the branching and reverse bounds below are independent of $\eta$ for $0<\eta<1/4$ once $X$ is sufficiently large depending on it.

### Proof

The supply is §§25–26, in particular $2C+S(.319)\ge .0005 H$. The singleton of [Arithmetic Records](Arithmetic-Records.tex) §6 alone would allow further large factors. The §28 lower bound as stated concerns a genuinely unique exception. Its proof gives the following extension.

For fixed $i,J,b=p\bmod M$, $P=\inf J$, put $W=hP/L^{5/3}$. Take any subset of cofactors with $aJ+i\subset(X,2X]$, $ab+i\equiv3\bmod M$, free of inert primes through $z$. Count split columns with the two neighbours passing through $z$ and inert columns with both passing through $X^{1/4}$. Denote these row counts by $N_s,N_r$. Uniformly for each such subset $A$,
$$
\sum_A N_s\ge c_1 W|A|-O_D(XL^{-D}),\qquad
\sum_A N_r\le c_2 W|A|+O_D(XL^{-D}).
$$
Indeed in the §28 bilinear proof the cofactor coefficients are bounded indicators, the small conductor saving is on the prime variable, and the two lengths still exceed fixed powers. Bounded product multiplicity follows by counting prime divisors above $X^{.319}$. The cofactor is a unit at every sieve prime used on either side. The split column is also a unit there and the inert column exceeds its own cutoff. The same two distinct nonzero roots therefore cost $2/(r-1)$ at sieve prime $r$. The §28 lower margin at parameter $5/4$ and upper estimate at the smaller cutoff apply unchanged. The main constants are uniform since $.319L\le\log P\le L$ up to endpoint rounding, and the sieve level loss can be fixed inside the strict margin (or decreased for smaller $\eta$). Only the remainder threshold needs the length exponents. This is the only use of the cofactor hypotheses in that argument.

Delete rows with $N_s<c_1W/2$ or $N_r>2c_2W$. Applying the two estimates to each offending subset shows that the deleted inert incidences total $O_D(XL^{-D})$ per box. Sum over $O(L^{B+1})$ boxes and fixed classes. Rows cut by the height endpoints cost $o(H)$ by the §28 strip bound, since all sources pass through $X^{1/4}$. For any set $F$ of forbidden children the number of remaining sources having **some** mark with at least half its split choices in $F$ is at most $K|F|$. Indeed charge at most $2c_2W$ sources per such row to at least $c_1W/4$ children there. Each child specifies at most nine rows by choosing a position and a split prime divisor above $X^{.319}$, which recover $a,J,b$. One may take $K=72c_2/c_1$. This counts incidences even when many histories merge.

The terminal tail costs $O(\eta^{2/3}H)+o_\eta(H)$ also for subsequent states. At a position containing $p>X^{1-\eta}$ the cofactor is at most $2X^\eta<z$ and hence clean. Both other positions pass through $X^{1/4}$. These are exactly the upper-bound conditions in the small-cofactor argument cited in §26. For clarity, fix $a\le 2X^\eta$ and sieve the variable $p$ in its interval of length $X/a$ for primality and the two neighbouring conditions through $X^{1/20}$. Outside $M$ the roots cost one at ordinary primes and three at inert primes since $a$ is clean. The upper sieve at level $X^{1/2}$ gives $\ll X/(aL^{5/3})+X^{1/2+o(1)}$ by the prime products of §28. The clean harmonic sum is $\ll(1+\eta L)^{2/3}$ by the Euler product. This proves the asserted uniform tail cost.

Start with the clean and terminal vertices forbidden, then at each backward step add defective sources and those losing half their choices for any mark. At depth $k$ this costs at most $O((1+K)^k\eta^{2/3}H)+o_{k,\eta}(H)$, using the initial source type only at the last backward step. Choose $\eta$ small after $k$. The supply survives and the retained rows give the claimed branching. ∎

## 2. Where collisions become compulsory

Fix one surviving root $t$. Select one available mark at each internal node, possibly as a function of the history, and choose uniformly among its retained children. Write $T_j$ for the successive parameters and $p_j,q_j,i_j$ for move $j$, starting at $j=1$. Set $u_j=\log p_j/L$.

**Two moves.** For fixed endpoints $x,y$ of a two-move segment, group histories by the first denominator $p\mid x-i$ and last numerator $s\mid y-j$ and their positions. There are $O(1)$ groups. Put $a=(x-i)/p$, $b=(y-j)/s$. The middle integer $m$ satisfies
$$
m=aq+i=br+j,\qquad aq-br=j-i.
$$
Here $q$ is split and $r$ inert. If $i\ne j$, then $(a,b)\mid |j-i|$ and the middle points are spaced by $[a,b]\ge ab/2$. They lie within $O(hX)$ of $x$. Thus there are
$$
O(1+hps/X)
$$
histories per group, since $m$ recovers both missing primes. In particular when $hps=o(X)$ there is at most one. A return $x=y$ in this range is impossible since $x$ itself satisfies both congruences and cannot be the middle point. If $i=j$, the identity $aq=br$ forces $r\mid a$ and $q\mid b$ by disjoint prime classes. There are only boundedly many choices and a return would require derivative one.

Each history in a group, conditional on its starting history, has probability $\ll L^{10/3}/(h^2ps)$ since $r\asymp s$. Consequently
$$
\max_y\Pr(T_2=y\mid T_0=t)\le X^{-.719+o(1)}.
$$
For any two subsequent moves the exponent is $.8$ since both marks exceed $z$. These bounds hold conditional on any fixed prefix. In particular the two-step image of a root has size at least $X^{.719-o(1)}$. The unweighted path count alone would not give this estimate when the branching exponents vary.

**Three or more moves.** Let $D=\prod_{j=1}^k q_j/p_j$. No cancellation is possible, even with repeated primes. Given $D$ there are at most $3^k(k!)^2$ ordered labelled histories from a fixed root, since unique factorization recovers both multisets and the affine maps then determine every intermediate integer. The probability of one history is at most
$$
X^{-\sum_j u_j+o(1)}\le X^{-d_k+o(1)},\qquad d_k=.319+.4(k-1).
$$
For any fixed $\delta>0$, the probability of landing at an endpoint reached by fewer than $X^{d_k-1-\delta}$ different derivatives is $O_k(X^{-\delta+o(1)})$: sum the preceding bound over at most $2X$ endpoints and the indicated derivatives. In particular **at depth three almost every sampled history ends in a fibre with at least $X^{.119-\delta}$ different derivatives**. The conclusion concerns the law on paths. It need not hold for uniformly sampled integers in the interval.

In entropy terms, with natural logarithms, the same proof gives
$$
H(D\mid T_k,T_0=t)\ \ge\
(\mathbb E\sum_j u_j-1)L-O_{k,B}(\log L).
$$
Indeed the chain rule adds the conditional log branch counts, recording the derivative loses at most $\log(3^k(k!)^2)$, and recording the endpoint can consume at most $\log(2X)$. This constraint retains the actual scales in any failure model.

## 3. The exact relations left to estimate

Write $P=\prod p_j$, $Q=\prod q_j$ and
$$
R=\sum_j i_j(p_j-q_j)\prod_{\ell<j}p_\ell\prod_{\ell>j}q_\ell.
$$
Composition gives $P T_k=Q t+R$. Thus two distinct derivatives meeting at the same endpoint obey
$$
(QP'-Q'P)t=R'P-RP'.
$$
There is a further restriction invisible in this equation alone. For any two specified endpoint positions $i,j$ (first and last moves), the initial cofactor $a=(t-i)/p_1$ and final cofactor $b=(T_k-j)/q_k$ are fixed once the exterior primes are chosen. At depth three with middle centre $\ell$ the inner equation is
$$
q_2(aq_1+i-\ell)=p_2(bp_3+j-\ell).
$$
It includes the exact offsets, and all four inner labels must still obey the row and prime tests. The exterior choices are bounded in number. Hence at typical sampled endpoints one such equation, with fixed $a,b,i,j,\ell$, must carry $\gg X^{.119-\delta}$ solutions with distinct derivatives. This conclusion can be sharpened by retaining prime sizes.

Indeed partition all three denominator exponents into intervals of width $1/L$. For each endpoint and each box with lower corners $v_1,v_2,v_3$, discard groups (including exterior choices and middle centre) with fewer than
$$
X^{v_1+v_2+v_3-1}/L^{3B+10}
$$
derivatives. Their total probability is $O_B(L^{-2})$: each history costs at most $O_B(L^{3B+5}X^{-\sum v_j})$, there are $O(L^3)$ boxes, bounded exterior choices per endpoint and $O(X)$ endpoints. This is a necessary lower bound at the observed scales, even for branching rules chosen after seeing the tree.

The fixed-word uniqueness in the handoff is therefore compatible with a large number of histories. Any contradiction by this route must control varying labels. There is also a useful warning about the last equation. If the final failure condition is dropped, the same counting argument works whenever the first two levels can branch into a third move. Thus a bare count of its integer solutions cannot distinguish a successful last step. A useful upper bound must see the remaining inert factors of the common endpoint or show that branching stopped earlier. The fixed-depth argument supplies neither a depth uniform in $X$ nor the matching lower bound.
