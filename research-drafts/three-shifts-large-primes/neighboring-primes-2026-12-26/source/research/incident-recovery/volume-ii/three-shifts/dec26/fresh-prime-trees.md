# Changing the anchor and keeping all new large primes distinct

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[One-anchor cubes](spacing-cubes.md) · [Path maps](free-paths.md) · [Finite checks](check_fresh_prime_trees.py)

Use $L=\log X$, $\ell=\log L$. Let $\mathcal S$ be any population of at least $c_0 X/L$ rows $X<t\le2X$, $t\equiv3\bmod108$, with no inert prime of $\mathbb Q(\sqrt[3]2)$ above three through $X^\delta$ dividing any $w_i=t-i$, $i=0,1,2$. Here $c_0,\delta>0$ are fixed. Give the rows any coloring with at most $L^C$ colors for fixed $C\ge0$.

## A tree of actual rows

**Theorem.** Fix $0<\theta\le1$ and $0<\varepsilon<\Phi(\theta)$, where
$$
       \Phi(\theta)=\max\{\theta/2,\min(\theta,1/3)\}.
$$
There are constants $B>\beta>1$ and $c>0$ such that for each of at least $(1-\varepsilon)|\mathcal S|$ choices of initial row there is a rooted tree with these properties.

* All vertices are distinct rows of $\mathcal S$ of the initial color. Every path from the root to a leaf has length between $cL/\ell$ and $c^{-1} L/\ell$.
* At each nonleaf one may choose any anchor $i$ different from the preceding anchor, with all three choices at the root. There are at least $L^2$ children at each allowed anchor. For each such move,
$$
          t-i=mp,\qquad t'-i=mq,
          \qquad L^\beta\le p,q\le 2L^B,                              \tag{1}
$$
  where $p,q$ are different allowed primes. In particular the entire prime-power part above $X^\theta$ at that anchor is inherited.
* Mark all three sites at the root. At each further vertex mark the two sites **other than** the anchor of its incoming edge. Every prime above $X^\theta$ occurs in at most one marked integer in the whole tree.
* Even if one prescribes in advance any infinite sequence of anchors without consecutive repetitions and uses just the branches following that sequence down to their leaves, there are at least $X^{\Phi(\theta)-\varepsilon}$ leaves.

For $\theta\le1/3$ the exponent reaches $\theta-\varepsilon$. Taking $\theta=\delta\le1/3$, if the color requires an inert divisor at a fixed site, every marked occurrence of that site must supply a fresh inert prime. The hypothesis on the population and the conclusion of this theorem are compatible with such a requirement.

## Preparing many one-prime changes

Choose $\gamma$ with $\Phi(\theta)-\varepsilon/3<\gamma<\Phi(\theta)$. Use either $2\gamma<\theta$ or the two inequalities $\gamma<\theta$, $3\gamma<1$, according to the term attaining the maximum. Take $\beta>C+12$ so large that
$$
 \frac{(C+10)\gamma}{\beta}<\frac{\varepsilon}{3},
 \qquad
 \frac{(C+10)\gamma}{\beta}<\min(\theta-\gamma,1-3\gamma)                \tag{2}
$$
where only the first inequality is needed in the case $2\gamma<\theta$.

Write $G$ for the allowed primes above three. Except for at most $(\varepsilon/3)|\mathcal S|$ rows, each site has a $G$ divisor in $[L^\beta,L^B]$ for some sufficiently large fixed $B$. Indeed the exceptions at one site have size
$$
                    \ll_\delta \frac X L (\beta/B)^{2/3}.
$$
Sieve the three inert roots through a sufficiently small fixed power of $X$ below $X^\delta$, and in addition one root at that site at the indicated $G$ primes. The [block upper sieve](divisor-separation.md#a-weighted-count-in-a-pair-of-dyadic-intervals) and the reciprocal density $2/3$ give the estimate with a constant independent of the fixed $\beta,B$ as $X$ grows. Discard also all rows with a repeated prime in that range, costing $O(X L^{-\beta})$ by summing over squares.

At each site of each remaining row designate one such prime deterministically. Partition by color and by the three dyadic intervals $[P_i,2P_i)$ of the designations, starting at $L^\beta$ and doubling. Thus $L^\beta\le P_i\le L^B$. There are $O_B(L^C\ell^3)$ cells. Discard cells of size below $X/L^{C+2}$, losing $o(X/L)$ rows.

In one remaining cell group the rows at each site by the cofactor $m=(t-i)/p$ of the designation. Repeatedly remove any nonempty group of current size below $P_i/L^{C+4}$ at any site. Each site has at most $2X/P_i$ possible cofactors, and an emptied group cannot recur. Thus the loss is at most $6X/L^{C+4}$ per cell. All groups left have the asserted minimum size.

## Encoding a path with the inserted primes

Put $K=\lceil\gamma L/(\beta\ell)\rceil+1$. Color the available primes anew by pairs $(h,i)$, $1\le h\le K$, $0\le i\le2$. This auxiliary coloring, separate from the row colors, can be chosen so each remaining cofactor group has at least $P_i/L^{C+6}$ choices of its designated prime in each needed color. Indeed the choices in a group are distinct. Assign independent uniform colors and apply the binomial lower tail bound followed by a union bound over $O(K X)$ tests. Each mean is at least $P_i/(3K L^{C+4})\gg L^{\beta-C-5}$.

For an anchor word $\sigma=(i_1,\ldots,i_k)$ write $H_\sigma=\prod_{h=1}^k P_{i_h}$, including $H_\varnothing=1$. From a node reached by this word continue if $H_\sigma\le X^\gamma/L^B$. Use all anchors except the last one. At step $h=k+1$ choose a new designated prime $q_h$ in color $(h,i_h)$ in the group of the current cofactor at $i_h$. Denote the current designation there by $p_h$. Each choice yields (1). All words used have length at most $K$, and the leaves satisfy
$$
                X^\gamma/L^B < H_\sigma \le X^\gamma.                 \tag{3}
$$

Require all deleted and inserted primes along a path to be distinct, and at each new row forbid every earlier prime and the just deleted $p_h$ on all three sites. The latest $q_h$ can occur only at the anchor. To see that the choices persist, at the next step the anchor changes, so its $p_h$ is new and none of the earlier primes divides the current $m$. Also $p_h\nmid m$ by the square deletion. For each forbidden prime $r$, the new numbers $m q_h+i_h-j$ exclude at most three classes of $q_h$ modulo $r$. This costs $O(K(1+P_{i_h}/L^\beta))$ candidates in all. Keep exactly
$$
                         b_i=\lfloor P_i/L^{C+7}\rfloor               \tag{4}
$$
children at each permitted anchor. Initially we build a tree of paths, to be pruned for large-prime collisions below.

The affine map from a starting integer $t$ to the current integer is
$$
          T(t)=\frac{A t+F}{D},\qquad
          A=\prod_h q_h,\quad D=\prod_h p_h,\quad (A,D)=1.
$$
At the root $(A,F,D)=(1,0,1)$. A step at $i$ changes these to
$$
                  (q A,\ q F+(p-q)i D,\ pD).                        \tag{5}
$$
Consequently $\max(A,|F|,D)\le (1+4K)2^K H_\sigma=X^{o(1)}H_\sigma$ by expanding the recursion. The integer $A$ specifies the entire path from a given root. Indeed its primes recover the inserted names, their order and anchors by the auxiliary colors. Each deleted prime is the deterministic designation of the current row.

Different paths cannot give the same actual row for large $X$. If they did, cross multiplication would give an affine identity at $t>X$ with integer coefficients of size $X^{2\gamma+o(1)}<X$. Both coefficients would vanish, and equality of the reduced slopes recovers the same $A$.

For a marked occurrence at site $j$ the rational preimage of that site is
$$
                         \frac{jD-F}{A}.                              \tag{6}
$$
This is in lowest terms. For every $q_h\mid A$, the final marked integer $T(t)-j$ is a unit at $q_h$ by the path exclusions and the rule for marking the last step. Hence $jD-F$ is a unit there. At the root the denominator is one. Thus different marked occurrences have different preimages, since the denominator recovers the path and distinct sites on it have distinct preimages.

## Averaging over the initial row

Suppose a prime $r>X^\theta$ divides two different marked integers, on paths of types $\sigma,\sigma'$ and at sites $j,j'$. The two preimages in (6) coincide modulo $r$, so
$$
             r\mid \Delta=A'(jD-F)-A(j'D'-F'),\qquad
             0<|\Delta|\le X^{o(1)}H_\sigma H_{\sigma'}.               \tag{7}
$$
If $2\gamma<\theta$ this is impossible. Otherwise we use $\gamma<\theta$ and $3\gamma<1$.

Fix types and sites and put $H=H_\sigma$, $H'=H_{\sigma'}$, ordering them so $H\ge H'$. Count the colliding pairs over all roots in the cell. For an upper bound allow all choices of the inserted and deleted primes in the specified intervals subject to distinctness within each path and $\Delta\ne0$. There are at most $X^{o(1)}HH'$ choices of the inserted names. Given these and the deleted names, (7) gives $O_\theta(1)$ choices for $r$. Integrality of the two final rows requires
$$
                A t+F\equiv0\bmod D,\qquad
                A' t+F'\equiv0\bmod D'.
$$
These conditions together specify at most one class modulo $[D,D']$. Since $r$ exceeds all path primes, the first marked hit fixes a further class modulo $r$, giving
$$
                  O\left(\frac{X}{X^\theta [D,D']}+1\right)
$$
possible starting integers.

There are at most $X^{o(1)}HH'$ choices of the deleted names for the rounding term. For the main term we have
$$
          \sum_{\text{deleted names}}\frac{1}{[D,D']}
                                \le X^{2\gamma/\beta+o(1)}.
$$
Indeed partition the at most $2K$ positions by equality of the names. There are at most $(2K)^{2K}=X^{2\gamma/\beta+o(1)}$ partitions. For any admissible partition each distinct prime enters the lcm once. Dropping distinctness between classes then costs at most $2^{2K}=X^{o(1)}$ by reciprocal sums in the prescribed dyads.

Thus the count of colliding pairs summed over roots and divided by $X$ is bounded by
$$
 X^{2\gamma/\beta+o(1)}\frac{H H'}{X^\theta}
           + X^{o(1)}\frac{(H H')^2}{X}.                              \tag{8}
$$
This estimate holds for any choices of the provisional trees satisfying the preceding rules. The deterministically designated primes and the path sequence identify at most one path per root.

## Pruning without losing a level

Charge each collision to the node of larger $H$, breaking ties arbitrarily. The root is never charged since its three sites are pairwise coprime. Give each node of type $\sigma$ weight
$$
           W_\sigma=\prod_{i\text{ along }\sigma}\frac{2}{b_i}
                 \le H_\sigma^{-1} X^{(C+7)\gamma/\beta+o(1)}
$$
with factors repeated by occurrence. Sum the weights of the charged nodes using (8). There are only $X^{o(1)}$ type and site pairs since $K=O(L/\ell)$. The sum over all roots divided by $X$ is bounded by
$$
 X^{(C+9)\gamma/\beta+o(1)}
      \big(X^{\gamma-\theta}+X^{3\gamma-1}\big).
$$
This saves a fixed power by (2). The estimate is uniform in every cell. Thus over all the cells only $o(X/L)$ roots can have total charged weight at least one.

For the other roots remove the charged nodes, then recursively remove any nonleaf that would retain fewer than $b_i/2$ children for some permitted anchor $i$. This cannot remove the root. Indeed a removed node has weight at most the total weight of charged nodes in its subtree, by induction from its children. In the induction step the lost children in the offending direction already have at least the weight of the parent. Retain the component of the root. In the case $2\gamma<\theta$ the same assertions hold directly without deletions.

Since $P_i\ge L^\beta$ and $\beta>C+12$, all permitted branch counts exceed $L^2$. Equations (3) and (4) give the stated depth and, for any fixed schedule, at least
$$
         \prod_{i\text{ along }\sigma}\frac{b_i}2
         \ \ge\ H_\sigma X^{-(C+7)\gamma/\beta-o(1)}
         \ >\ X^{\Phi(\theta)-\varepsilon}
$$
leaves. The stopping type $\sigma$ is determined by the schedule and cell. Summing the earlier exceptional sets proves the theorem.

## All three lists at the leaves

The trees may be chosen with the following additional conclusion. For every prescribed schedule, at least $X^{\Phi(\theta)-\varepsilon}$ leaves have **mutually disjoint** sets of primes above $X^\theta$ across all three sites. Indeed apply the theorem with $\varepsilon/2$ and keep one leaf per terminal parent for this schedule, losing a factor at most $2L^B$. At a kept leaf the inherited list came from a marked site at its parent since successive anchors differ. The resulting three lists come from distinct marked occurrences across the selected leaves. In particular any set of at most $X^{\Phi(\theta)-2\varepsilon}$ large primes, even chosen after seeing the entire tree, can rule out at most that many of these leaves by touching any site.

For a probabilistic consequence, give each prime above $X^\theta$ one independent uniform random number in $[0,1]$, shared by all its occurrences. At site $i$ inspect primes above a separate cutoff $Z_i\ge X^\theta$, and conceal an inert prime in that range if its number is at most $u_i$. For each selected leaf $v$ let $k_i(v)$ be the number of distinct inert primes above $Z_i$ on site $i$. Choose the populations, colors, trees and selected leaves before assigning the random numbers. For any fixed $\xi>0$, with probability $1-o(1)$ **simultaneously** for all the retained roots, all schedules, all three cutoffs and all $(u_0,u_1,u_2)\in[0,1]^3$ the number of selected leaves with every such inert prime concealed is
$$
 (1+o(1))\,M(u),\qquad
 M(u)=\sum_{v\ \mathrm{selected}}\prod_{i=0}^2 u_i^{k_i(v)},
                    \qquad M(u)\ge X^\xi .
$$
Use $0^0=1$. The estimate with the same proof holds if one also restricts to any specified triple of counts $k_i$. For cutoffs chosen beforehand a color can record those counts.

Indeed for each selection the indicators are independent across its leaves with the displayed expectation. On a grid of mesh at most $X^{-2}$ in each variable use the binomial tail bound for independent indicators of unequal means, with relative tolerance $X^{-\xi/4}$ wherever the mean is at least $X^\xi/2$. The failure probability per test is at most $2\exp(-c X^{\xi/2})$. There are at most $O(X)$ roots, $3^{O(L/\ell)}$ relevant finite schedules per root, $O(X^3)$ distinct triples of cutoff tests since all site values are at most $2X$, $O_\theta(1)$ count triples and $O(X^6)$ grid triples using the regular grid with $\lceil X^2\rceil$ subdivisions. Monotonicity gives the full assertion since each count is at most $2/\theta$ and rounding the thresholds changes the mean by $O_\theta(X^{-1})$.

This statement concerns independently randomized concealment. When all $u_i=0$, the mean in the formula is itself the count of leaves with no inert prime above the corresponding cutoffs. The tree argument supplies no lower bound for that mean.
