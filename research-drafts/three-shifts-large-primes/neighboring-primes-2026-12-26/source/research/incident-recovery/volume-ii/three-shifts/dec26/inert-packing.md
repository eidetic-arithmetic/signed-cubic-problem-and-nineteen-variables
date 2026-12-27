# How far past the two arithmetic levels can the missing atom remain hidden?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The centered arithmetic sum](joint-remainder.md) · [The one-site law and sharp distance](inert-localization.md) · [Checker](check_inert_packing.py) · [Packing](inert-packing-lower.txt) · [Cover](inert-packing-upper.txt)

Here the two budgets are coupled as in the arithmetic. A total sublist weight up to $r$ is allowed on the three sites, or up to $r/2$ on two sites with the third site completely unrestricted. The latter is a **combined** budget, different from the two separate budgets in [the localization theorem](inert-localization.md#the-exact-minimum-at-small-budgets-and-a-uniform-gap-above-it).

At $r=1.15$ one can erase every clean triple, keep every complete pair law, preserve **all** these inert readings, and move the least amount of probability compatible with the pair laws. At $r=1.19$ this least amount no longer suffices, by a uniform factor. The decisive variables for that transition are just the **three smallest inert weights**. The reduction to them is exact at minimum distance. We give two finite certificates for the continuous list problem.

## Two budgets and a distance

Use [the normalized law (1)](inert-localization.md#the-experiment-and-the-theorem) for the inert list, $\nu=\nu_\delta$, $p=p_\delta$, and let $\pi$ be any coupling on three lists. Require that every pair has law $\nu^{\otimes2}$ and the empty triple has probability zero. In addition require agreement with $\nu^{\otimes3}$ for both kinds of tests below, for all bounded measurable tables, with $|B|_w$ the sum of the entries of a sublist. Include empty sublists.

* Sum a table $f(B_0,B_1,B_2)$ over $B_i\subseteq A_i$ with $\sum_i|B_i|_w\le r$.
* For any permutation $i,j,k$, sum $g(A_i,B_j,B_k)$ over $B_j\subseteq A_j,B_k\subseteq A_k$ with $|B_j|_w+|B_k|_w\le r/2$.

The tests include signed subtuple sums, arbitrary internal coefficients, and products when the cost of the union is within budget. The order of entries in a list can be fixed by sorting. The sublists here see the selected values, without their ranks in the ambient list.

**Theorem.** With total variation the supremum over events, every admissible $\pi$ satisfies
$$
                  \|\pi-\nu^{\otimes3}\|_{\rm TV}\ge4p^3.
$$

* At $r=1.15$ equality is possible for every $0<\delta\le .0115$. There is a single construction consistent under conditioning on joint avoidance through any intermediate cutoff up to $.0115$.
* At $r=1.19$ the distance is at least $(4+c)p^3$ for some absolute $c>0$ for every sufficiently small $\delta$.

Thus the supremum of budgets $r$ allowing the minimum for all sufficiently small cutoffs lies in $[1.15,1.19]$. This concerns a particular obstruction. Above the transition couplings with larger distance may still exist.

## The minimum is a packing problem

Write $O$ for the empty list, $D$ for the space of nonempty lists and $\sigma(A)=\min A$ on $D$. Let
$$
              \mu_\delta=\sigma_*(\nu|_D)/p .
$$
This is a finite measure, generally not a probability. A packing is a probability on three sizes $x_i\in(\delta,1)$, each of whose pair projections is dominated as a measure by $\mu_\delta\otimes\mu_\delta$, supported on
$$
               x_i+x_j>r/2\quad(i\ne j),\qquad
                        x_0+x_1+x_2>r.                              \tag{1}
$$

**Lemma.** Attainment of $4p^3$ is equivalent to existence of a packing.

**Proof.** Write $\Delta=\pi-\nu^{\otimes3}$. As in [the eight-cell argument](inert-localization.md#the-exact-minimum-at-small-budgets-and-a-uniform-gap-above-it), the cells of the $O,D$ partition have changes $(-1)^{k+1}p^3$ for $k$ nonempty lists. At equality the sign is constant on each cell, and $R=p^{-3}\Delta|_{D^3}$ is a probability. Pair preservation determines every remaining restriction. In full,
$$
         \Delta=p^3\int\bigotimes_{i=0}^2
                         (\delta_{A_i}-\delta_O)\,dR(A).             \tag{2}
$$
On $O_iD_jD_k$ positivity is precisely $R_{jk}\le p^{-2}\nu|_D\otimes\nu|_D$.

Use the second budget with $\mathbf1_D$ at the full site and a count of pairs of singleton entries with sum at most $r/2$ at the others. Only $D^3$ contributes to the change. The count has zero integral against $R$ and is nonnegative, so no two minima can sum to at most $r/2$. The corresponding three-singleton test gives the other inequality in (1). Push forward by the minima to obtain a packing.

Conversely lift a packing to $R$ by drawing lists independently from their conditional laws given the minima. The two-coordinate bounds lift by the same kernels. Equation (2) defines a positive perturbed law since the only possible decreases are the loss at the empty triple and the three controlled decreases on $O_iD_jD_k$. Its variation is exactly $4p^3$, and all pairs are preserved. In the tensor difference, every term of a first-budget table must read a nonempty sublist at all three sites to survive, impossible by (1). For a second-budget table it must read nonempty sublists at both short sites, also impossible. This proves the lemma. ∎

The support constraints are strict, including for singular couplings. In particular pairwise absolute continuity alone is no reason to discard a boundary on the sum of all three coordinates.

## A positive certificate at 1.15

For $x\ge\delta$ the open tail of $\mu_\delta$ is
$$
               \mu_\delta((x,1))=Z(x)-1,\qquad Z(x)=1/p_x,           \tag{3}
$$
by conditioning in the one-site law. Use 50 bins with lower endpoints $i\cdot.0115$ for $1\le i\le50$, each open on the left and closed on the right, with the last one extending to one. Ignore the smaller sizes. Denote their masses by $w_i$. These masses are independent of $\delta\le.0115$.

In [the lower certificate](inert-packing-lower.txt) each line gives $i\le j\le k$ and a positive integer $a_{ijk}$. The 480 integers sum to $S=1006509570265$. Choose the triple with probability $a_{ijk}/S$, permute uniformly in all six orders and draw sizes independently from the normalized bin restrictions of $\mu_\delta$. All supported triples satisfy $i+j\ge50$ and $i+j+k\ge100$. The open lower endpoints give (1).

For each ordered pair of bins $u,v$ the integer check is
$$
   \sum_{i\le j\le k}a_{ijk}
      \#\{\tau\in S_3:(i,j,k)_{\tau(1),\tau(2)}=(u,v)\}
                       \le 6 S w_u w_v.                             \tag{4}
$$
Here the notation means the entries at the two indicated positions. The checker verifies all 1,178 nonzero left sides using lower bounds for the bin masses. This proves domination of the pair measures and the first conclusion. In (2) all the changes are inside joint survival through $.0115$. The normalized bin restrictions and the lifted conditional laws stay the same at every smaller cutoff by (1) of [the localization theorem's setup](inert-localization.md#the-experiment-and-the-theorem). The prefactor $p^3$ changes by exactly the conditional normalization. This proves the consistency claim.


## A covering certificate at 1.19

Use 40 bins. The first 39 have upper endpoints $i\cdot.014875$, starting the first bin at $\delta<.014875$. The last bin extends to one. For purposes of testing (1) one may cap all three sizes at $.595$. Indeed with one capped entry and the other two unchanged, their sum is still above $.595$. With two capped entries the third is strictly positive. Every pair using a capped entry also has sum above $.595$. Thus for a feasible triple the ordered bin indices $i\le j\le k$ must satisfy
$$
                 i+j>40,\qquad i+j+k>80.                            \tag{5}
$$
Write $w_i$ for the new bin masses. Use the symmetric weights $y_{ij}$ in [the upper certificate](inert-packing-upper.txt), given in billionths and zero on unspecified pairs. All are nonnegative and $y_{1j}=0$. There are two checks,
$$
 \begin{split}
           y_{ij}+y_{ik}+y_{jk}&\ge1\quad\text{on (5)},\\
                      3\sum_{i,j}w_iw_j y_{ij}&\le .987535.          \tag{6}
 \end{split}
$$
The second sum uses ordered pairs. It needs no bound on $w_1$. The checker treats all 2,128 triples in (5) and uses upper bounds for the bin masses in the second line. Integrating against a packing gives a contradiction, since its three pair projections satisfy the capacity bounds.

### Why the gap is uniform

For an arbitrary admissible law the same (2) holds, with $R$ signed of mass one. Let $M$ be its negative mass. Wrong-sign mass on $D^3$ alone raises the variation by $p^3 M$ over the minimum. For every nonnegative pair reading $y$, positivity on the corresponding $ODD$ cell gives
$$
             \int y\,dR^+ \le \int y\,d(\mu_\delta\otimes\mu_\delta)
                                      +\|y\|_\infty M
$$
when $y$ is evaluated at the two minima.

For bins $i$ use nonnegative observables $F_i$ of budget $i\cdot.014875$ for $i<40$. For $i>1$ count the entries in the bin. For bin one use [the bounded Chebyshev observable (10)](inert-localization.md#the-exact-minimum-at-small-budgets-and-a-uniform-gap-above-it) at cutoff $.014875$. All these observables vanish at $O$, are bounded by an absolute constant $K\ge1$, and are at least one when the minimum is in the bin. No $F_{40}$ is needed. If (5) fails via $i+j\le40$, the second budget gives $\int F_i F_j\,dR=0$ using the indicator of $D$ on the third site. Here $i,j<40$. If $i+j>40$ but $i+j+k\le80$, then $k<40$ and the first budget gives $\int F_i F_j F_k\,dR=0$. These statements apply to each ordering and to linear combinations of sublist tables, including the polynomials in the first bin. Thus $R^+$ gives mass at most $K^3 M$ to each failing ordered bin triple. On all other triples use (6). In total
$$
             1+M\le .987535+(3\|y\|_\infty+40^3K^3)M .
$$
This forces a positive absolute lower bound for $M$, proving the second conclusion. ∎

## Certifying the integrals

For completeness [the checker](check_inert_packing.py) only needs integer arithmetic. In (1) of [the one-site law](inert-localization.md#the-experiment-and-the-theorem), remove the normalization. For $x\ge1/2$ at most one entry is present, giving
$$
                 Z(x)=1+(1-x)^{2/3}
                             \sum_{j\ge0}\frac{(1-x)^j}{3j+2}.
$$
This follows by expanding $1/t$ in powers of $1-t$ in the singleton integral. For $0<x\le1/2$, peel off the minimum $x$ and scale the remaining entries by $1-x$. Then
$$
                -Z'(x)=\frac{Z(x/(1-x))}{3x(1-x)^{1/3}}.            \tag{7}
$$
The same identity holds with $Z=1$ beyond one when necessary. The factorial in the law cancels the possible choices of minimum, leaving exactly the factorial on the remaining entries. The right side of (7) decreases on $(0,1/2]$, since $Z$ decreases and $x^{-1}(1-x)^{-1/3}$ decreases there.

Use grid spacing $1/80000$ down to $.01$ and scale $10^{18}$, rounding outward. All required endpoints are on the grid. On the upper half use the first 64 terms and bound the tail in the series by $2(1-x)^{64}$. On the lower half use the two endpoint rectangles in (7), rounding the argument of $Z$ up for the lower bound and down for the upper bound. These grid values are already available since $x/(1-x)>x$ by more than one mesh throughout this part. Roots are bracketed by consecutive scaled integers verified by cubing. Differences of opposite bounds in (3) enclose each bin mass. The final inequalities use integer products only. Neither a solver's feasibility tolerance nor a floating-point evaluation of a sieve constant enters either certificate.

## Arithmetic scope

The levels $1,.5$ of the centered reduction are strictly inside the first regime. Even if every inert sublist table at the enlarged levels $1.15,.575$ agreed with the product law, those identities and the entire pair laws alone would still permit disappearance of the atom with the least possible total change. For example, discarding the extra smooth boxes in [the arithmetic theorem](joint-remainder.md#removing-the-boxes-in-2) cannot by itself distinguish this law. The construction does not preserve arbitrary readings of allowed-prime divisors on the short sites. It does not realize the simultaneous congruences of three consecutive integers. The upper certificate excludes minimum-distance countermodels at its budget and gives no upper bound on the distance of the arithmetic law from independence.
