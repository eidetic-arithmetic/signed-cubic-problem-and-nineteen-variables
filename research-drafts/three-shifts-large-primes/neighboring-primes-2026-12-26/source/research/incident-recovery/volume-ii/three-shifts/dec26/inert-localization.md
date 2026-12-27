# How little probability must move to erase the clean triple?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The complete-list construction](inert-hiding.md) · [The half-weight lemma](../Weighted-labels.md#hiding-a-bad-label-on-one-list) · [Three signed columns](moments-obstruction.md) · [The arithmetic sum](joint-remainder.md#the-exact-atom) · [Exact checks](check_inert_localization.py)

There is a law on the **unconditioned** one-site inert lists, with all pair laws correct, which erases the clean triple at the cost of moving only a constant times its own mass. It preserves arbitrary sublist tests through any fixed weight below a half on two sites, even against the entire remaining site. All the changes can be made inside one fixed, much sparser joint sieve. The same change works consistently at every smaller cutoff.

The point in passing from [the earlier labeled-list construction](inert-hiding.md) is exactness at the atom. We dispense with conditioning on the visible weights having nearly full sum. We preserve fewer kinds of readings, since the short sublists in this result are of **inert** entries. We can now localize the loss in probability and let the test threshold approach a half.

## The experiment and the theorem

Fix a lower exponent $0<\delta<1$. Use the one-site *probability* law $\nu_\delta$ of the inert list above $\delta$ after avoidance through $\delta$, in units of $\log X$ in the limit $X\to\infty$. This is [the single-site calculation](inert-projection.md#the-one-site-conditional-expectation) after normalization. For a symmetric integrand on a list $A$ of length $n$, write its law as
$$
 \nu_\delta(dA)=p_\delta\frac{\mathbf1_{\sum t_j<1}}{n!}
              (1-\sum t_j)^{-1/3}\prod_{j=1}^n
                    \frac{\mathbf1_{t_j>\delta}\,dt_j}{3t_j}.        \tag{1}
$$
The empty list has mass $p_\delta\sim e^{\gamma/3}\delta^{1/3}/\Gamma(2/3)$. In particular for $\delta\le h$, conditioning on no entry through $h$ gives exactly $\nu_h$, with survival probability $p_\delta/p_h$.

A short observable of budget $b$ is any finite linear combination of
$$
           A\longmapsto \sum_{B\subseteq A,\ \sum B\le b} f(B)       \tag{2}
$$
for bounded measurable $f$, with sublists taken by index and $\sum B$ denoting total weight. This includes arbitrary coefficient functions of all the selected sizes, and products of such tests with total budget at most $b$ by taking the union. Tests on the full list can be arbitrary bounded measurable functions, with bounds allowed to depend on $\delta$.

**Theorem.** Fix $0<b<1/2$. There is $h=h(b)>0$ such that simultaneously for every $0<\delta\le h$ there is a probability measure $\pi_\delta$ of density in $[0,9/4]$ relative to $\nu_\delta^{\otimes 3}$ satisfying the following statements.

1. The three lists are never all empty. Every pair of entire lists has its exact independent law.
2. One arbitrary entire list against two short observables of budget $b$ **each** has its independent mean. Joint coefficient tables on the entire list and both selected sublists are allowed. All three lists can carry short tests with combined budget at most $2b$.
3. The density is identically one unless **all three** lists have no entry through $h$. On this last event the perturbed conditional law is always $\pi_h$. Conditioning $\pi_\delta$ on joint avoidance through $\delta'\in[\delta,h]$ gives exactly $\pi_{\delta'}$, with the independent survival probability.
4. In total variation,
$$
         p_\delta^3\ \le\ \|\pi_\delta-\nu_\delta^{\otimes3}\|_{\rm TV}
                      \ \le\ (p_\delta/p_h)^3.                     \tag{3}
$$
In particular for fixed $b$ the order $\delta$ is optimal.

If $b=1/2-d$ with $d>0$ sufficiently small, one may take $h=d/\log(1/d)$. For example $d=\delta^\theta$ with any fixed $0<\theta<1$ is permissible for small $\delta$. The total variation then tends to zero while the guaranteed combined budget tends to one. No endpoint assertion at $b=1/2$ is made.

## Repairing one site

We construct $U$ on $\nu_h$ with
$$
       -2\le U\le1,\qquad U(\varnothing)=1,\qquad
              \int U(A)F(A)\,\nu_h(dA)=0                           \tag{4}
$$
for every test (2). The last assertion includes centering by taking the empty sublist.

We can increase $b$ if necessary, so take $b=1/2-d$, $d$ small and $h=d/\log(1/d)$. First enlarge the probability space to the limiting list of **all** primes above $h$ after the one-site inert sieve. Given their weights the labels are independent and inert with probability $1/3$, by [the fixed-cut factorial moment calculation](inert-hiding.md#the-labels-at-a-single-site). The inert sublist has law (1). Let $W$ be the sum of all visible weights.

If $W\le 2b$, put $V=0$. Otherwise, if the largest entry exceeds $b$, use $V=1$ on a good largest label and $V=-2$ on a bad one, resolving ties by order. In every other case normalize the weights to sum one and apply the [half-weight lemma](../Weighted-labels.md#hiding-a-bad-label-on-one-list) for $V$. In all cases $V\in[-2,1]$. Given the weights, any set of labels of weight at most $b$ leaves $V$ of mean zero. Indeed the largest label in the second case is unread, and in the last case $b/W<1/2$.

Project $V$ onto just the inert list by conditional expectation and call the result $V_0(A)$. Against any (2) the mean is zero. In fact condition on all sizes and expand (2) over index sets, requiring just the indicated labels to be inert. But
$$
            V_0(\varnothing)=1-\epsilon,\qquad
       \epsilon=\Pr(W\le2b\mid A=\varnothing).
$$
We need the missing $\epsilon$ exactly, even when it is very small.

For later uniformity, $\epsilon=O_M(d^M)$ for every fixed $M$. In [the omitted-mass proof](inert-hiding.md#small-omitted-mass) take $\lambda=2d$ and $q=\lfloor d/(2h)\rfloor$. At fixed $d$ the contribution of repeated powers below $h$ vanishes in the height limit. If the distinct omitted weights sum to at least $d$, the ordered products of $q$ distinct such weights sum to at least $(d/2)^q$. Their expected sum is $O(h^q)$ by the single-root upper sieve, with a uniform constant since the imposed primes have product at most $X^{d/2}$. Thus
$$
              \epsilon\ll p_h^{-1}(2h/d)^q=O_M(d^M).
$$
The estimate also covers the boundary by the absolute continuity of the positive-length size laws and by including the empty visible list among the exceptions.


Take the interval $J=(1/2-d,1/2-d/2)$ and let $E$ consist of the lists with exactly one inert entry, lying in $J$. Formula (1) gives $\nu_h(E)\gg d p_h$. **Every** short test (2) has exactly the same value on $E$ as at the empty list. We claim
$$
                     V_0(\{s\})\ge -2+c d
                          \qquad\text{for almost every }s\in J       \tag{5}
$$
with absolute $c>0$. Indeed given this singleton inert list, the expected number of additional allowed entries with size $t\in(1/2,1/2+d/4)$ is
$$
          \int_{1/2}^{1/2+d/4}
             \left(\frac{1-s}{1-s-t}\right)^{1/3}\frac{2\,dt}{3t}
                                  \gg d .
$$
For this identity mark one allowed prime in the clean cofactor in (1). Its reciprocal density is $2\,dt/(3t)$, and the clean cofactor mean supplies the ratio shown. Equivalently this is the factorial moment calculation used for the label law with one specified inert entry and one allowed mark, and no further inert entries. We have $s+t<1-d/4$, so there is no boundary term. At most one such mark can occur. With that mark $W>2b$ and the largest visible entry is allowed, giving $V=1$. Elsewhere $V\ge-2$, proving (5).

Now set
$$
 U(A)= V_0(A)+\epsilon
       \left(\mathbf1_{A=\varnothing}
              -\frac{p_h}{\nu_h(E)}\mathbf1_E(A)\right).             \tag{6}
$$
The correction integrates to zero against every (2). The downward change on $E$ is $O(\epsilon/d)$, smaller than the slack in (5). The value at the empty list is exactly one. This proves (4). The availability of a slightly larger *allowed* prime when the inert entry is just below a half is what provides room to make this correction.

## A consistent change of law

At the cutoff $h$ put $C=\mathbf1_{A=\varnothing}$, $e=p_h/(1-p_h)$, $Y_0=(C-p_h)/(1-p_h)$ and $c_0=3/(8-4e)$. Use independent sites and the density
$$
 D=1+(3c_0-1)U_0U_1U_2
   -c_0\sum_{i=0}^2 Y_0(A_i)\prod_{j\ne i} U_j,\qquad U_i=U(A_i).   \tag{7}
$$
This is the [three-variable density (2)](inert-hiding.md#a-three-variable-density), here applied to the repaired functions in (6). For small $d$, $p_h\le2/9$. On a clean site $(U,Y_0)=(1,1)$ and otherwise $(U,Y_0)\in[-2,1]\times\{-e\}$. The endpoint verification of that density gives $0\le D\le9/4$. On the empty triple $D=0$. Every nonconstant term has a centered factor at each site and at least two factors $U$. This gives the pair laws and the two short tests by (4). Joint tables follow by applying the vanishing of the one-site signed sublist measures and Fubini. For a combined budget $2b$ there cannot be two sublists each exceeding $b$, so partition according to the two short sites.

At every smaller cutoff $\delta$ use density one outside the event $G_h$ that all three lists have no entry through $h$, and (7) on $G_h$. By (1) the product law conditional on $G_h$ is exactly $\nu_h^{\otimes3}$. The change has zero integral there, and its integrals against every specified test vanish there as well. Thus the density defines the required probability and preserves the stated observations. For $\delta\le\delta'\le h$ the entire change lies on $G_{\delta'}$, where the reference conditional law is $\nu_{\delta'}^{\otimes3}$. This proves consistency. Finally $\Pr(G_h)=(p_\delta/p_h)^3$, giving the upper bound in (3). Losing the empty triple gives the lower bound. ∎

One can lift this law to all splitting labels and sizes by drawing at each site independently from its original conditional law given its inert list. All complete pair distributions remain correct. The unrestricted site in assertion 2 can then use its entire labeled partition. The two short tests still read inert sublists.

## Consequence for a relative comparison

The law agrees with independence on every sublist reading allowed above, including all the [three-cut signed tests](inert-projection.md#the-observables) when $a_3<b<1/2$. The discrepancy for **any** bounded test, even one using all three lists at once, is $O_b(p_\delta^3)$ as $\delta\downarrow0$. Yet the normalized discrepancy of the empty triple is $-1$. Moreover the first-hit survival probabilities at all cutoffs between $\delta$ and $h$ remain unchanged, and the same is true with any of the preserved readings inserted. This follows by applying the proof to the indicators of joint survival, which are identically one on the support of the change.

Thus even perfect information about these short inert readings at every earlier stage can be compatible with a loss concentrated inside a later sieve. For the arithmetic problem the ordered prime names, the relations between the three integers, and the labels of allowed primes can all give information outside these hypotheses. In particular this example does **not** preserve arbitrary observations of transposition primes on two sites or give a parameter sequence defeating the integer lower bound.

## The exact minimum at small budgets and a uniform gap above it

There is a sharper statement about the constant in (3). Use total variation as the supremum of the absolute difference on events. Fix $b\in(0,1/2)$ and take $\delta<b$. Put $p=p_\delta$, and partition the one-site space into $O$ (empty), $H$ (nonempty but no entry through $b$), and $L$ (at least one entry through $b$). Write
$$
             m=\nu_\delta(H)/p=1/p_b-1,\qquad
             l=\nu_\delta(L)/p=1/p-1/p_b .
$$
Here $p_b$ is the exactly normalized empty probability from (1), not its small-cutoff asymptotic.

**Theorem 2.** Among laws satisfying assertions 1 and 2 the distance from the product law is at least $4p^3$. For all sufficiently small $\delta$ it can equal $4p^3$ if and only if
$$
                             3m^2\ge1.                              \tag{8}
$$
If $3m^2<1$, the lower bound is $(4+c_b)p^3$ for some $c_b>0$ independent of $\delta$. In particular the minimum is attained at $b=1/4$ and there is a uniform gap from four at $b=.49$. The attaining laws in the first case can even be made consistent as in assertion 3.

**Proof.** Write $D=H\cup L$ here for the nonempty lists and $\Delta=\pi-\nu_\delta^{\otimes3}$. The eight cells according to $O,D$ have signed changes of absolute value $p^3$ each, with sign $(-1)^{k+1}$ on cells having $k$ nonempty sites. This follows successively from the lost triple and the zero pair projections. Thus the distance is at least $4p^3$. More precisely it equals $4p^3$ plus the sum of the masses with the wrong sign inside all eight cells.

Put $R=p^{-3}\Delta|_{D^3}$, a signed measure of mass one, and write $M=R^-(D^3)$ for its negative mass. Pair preservation implies that the change on $O_iD_jD_k$ is $-p^3R_{jk}$, with $R_{jk}$ the corresponding two-coordinate projection of $R$. Positivity gives
$$
                R_{jk}\le p^{-2}\nu_\delta|_D\otimes\nu_\delta|_D.   \tag{9}
$$
In particular $R^+(H_j H_k)\le m^2+M$. Here and below a two-index event leaves the third coordinate free.

We need a short observable $F$ satisfying
$$
                   \mathbf1_L\le F\le K_b\mathbf1_L                 \tag{10}
$$
with $K_b$ independent of $\delta$. Merely counting light entries gives the equality criterion, but its maximum grows as $\delta$ decreases. Here is a bounded replacement.

For the dyadic bins $(b2^{-j-1},b2^{-j}]$ let $N_j$ count the entries in the bin. Take $M_j=\lceil 2^{j+1}/b\rceil$, so $N_j\le M_j$. For large $j$ put $k_j=\lceil 2\sqrt{M_j}\rceil$ and form the polynomial
$$
 q_j(n)=
 \frac{T_{k_j}((M_j+1-2n)/(M_j-1))}
      {T_{k_j}((M_j+1)/(M_j-1))}
$$
with $T_k$ the Chebyshev polynomial of the first kind. It is one at zero and has absolute value at most $1/2$ on $[1,M_j]$. Indeed the numerator there is bounded by one and the denominator equals $\cosh(2 k_j\operatorname{arctanh}(1/\sqrt{M_j}))\ge\cosh 4$. Choose $J$ depending only on $b$ so that $\sum_{j\ge J} k_j b2^{-j}\le b$. This is possible by geometric decay. Now take
$$
          F=\sum_{j<J}N_j+2\left(1-\prod_{j\ge J}q_j(N_j)\right).
$$
Only bins meeting $(\delta,b]$ are required. This gives (10), for example with $K_b=4+2^J/b$. The product is a short observable by expanding each polynomial in the binomial basis. Every selected sublist in the product has weight at most the displayed sum. The separate first summand selects only one entry. This proves (10).

Use assertion 2 with the indicator of $D$ on the unrestricted site and $F$ on both others. Since $F(O)=0$,
$$
        \int F(A_j)F(A_k)\,dR=0,\qquad
        R^+(L_j L_k)\le K_b^2 M.
$$
Every triple in $D^3$ has a pair in $H$ or a pair in $L$. Consequently
$$
         1+M\le 3m^2+(3+3K_b^2)M,\qquad
         M\ge\frac{1-3m^2}{2+3K_b^2}.
$$
The wrong-sign mass on $D^3$ alone is $p^3 M$, proving the gap.

Conversely suppose (8) holds. At a sufficiently small **fixed** cutoff $h<b$ use the same notation with $\delta=h$, so $3ml\ge1$. Take $R$ to be the law putting independent draws from the normalized restrictions to $H,H,L$ in random order. Every pair satisfies (9) since its three possible types $HH,HL,LH$ have probabilities $1/3$ each. With $\delta_A$ denoting a point mass, set
$$
 \Delta=p^3\int \bigotimes_{i=0}^2(\delta_{A_i}-\delta_{\varnothing})\,dR(A).
$$
Only the empty triple and the three cells with two nonempty sites have negative changes. The former becomes zero and (9) protects the latter. Pair projections are unchanged. For each draw at least two sites are in $H$, where all short readings equal their value on the empty list. Thus one of the two short factors always integrates to zero in the tensor difference, proving assertion 2. The signs are constant on the eight cells, giving exact distance $4p_h^3$. Localize this change inside $G_h$ as before to get distance $4p_\delta^3$ at all smaller cutoffs. The attaining law also has density at most $9/4$ for $l\ge1$. Its only positive increments in density are $2/(3m)$ on $OOH$, $1/(3l)$ on $OOL$, and $1/(3m^2l)$ on $HHL$ up to permutations. Each is below $5/4$ by (8).

Finally at $b=1/4$ the one-entry contribution alone gives
$$
 m\ge \tfrac13\bigl(\log 4+(1-b)/3+(1-b^2)/9\bigr)>1/\sqrt3
$$
by retaining the first three terms in $(1-t)^{-1/3}$. At $b=.49$ at most two entries are possible. Bounding $1/t\le 1+(1-t)/b$ on the one-entry integral and $1/(tu)\le b^{-2}$ in the two-entry triangle gives
$$
 m\le \tfrac12(1-b)^{2/3}+\tfrac1{5b}(1-b)^{5/3}
                      +\tfrac1{20b^2}(1-2b)^{5/3}<1/2.
$$
The last term integrates the remaining mass to exponent $-1/3$ over the triangle with legs $1-2b$. This proves the examples. ∎

The criterion is monotone in $b$ by (1). The change in behavior comes from the availability of a pair of lists that look empty to every short inert reading. At the minimum all corrections on the three-nonempty cell must have the same sign. Two light hits then have zero joint mass under that correction, forcing two of the lists to look empty. Beyond the threshold the change must involve cancellations **inside** at least one cell.
