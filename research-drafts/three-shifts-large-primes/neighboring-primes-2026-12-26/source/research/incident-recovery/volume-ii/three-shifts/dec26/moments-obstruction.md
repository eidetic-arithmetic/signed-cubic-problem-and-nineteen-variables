# A coupling preserving the signed moments at the available levels

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

Normalize the positive one-site measure of the inert list in [the projection calculation](inert-projection.md#the-one-site-conditional-expectation) to total mass one at sufficiently small fixed $\delta$. Write $p$ for its normalized empty-list mass. Only ratios to that mass enter the construction. Give a monomial in the three actual signed polynomials $P_1,P_2,P_3$ cost $\sum_j a_j e_j$ for exponents $e_j$.

**Theorem.** There exists a positive coupling of three copies of this law with zero mass at the triple of empty lists. Every pair has exactly the product law. The following means are identical to their values under the independent product law.

* Products of monomials on the three sites with total cost at most $1.16$.
* An arbitrary bounded function of one entire list against two monomials on the others with combined cost at most $.664$.

This includes all the signed tests before projection and their higher powers within those cost limits. The obstruction concerns these columns and costs. It does not address all short divisor prescriptions with arbitrary coefficients, or identify a limit of the arithmetic laws.

## Six cells

Put $a=a_1,b=a_2$. Write $x,y$ for the unnormalized numerators of $P_1,P_2$. The following disjoint cells have probability at least $p m_i/100$. Each row lists the entire list. In the two-entry rows either order is allowed.

| $i$ | list | $m_i$ | $x$ | $y$ |
|---|---|---:|---:|---:|
|0| empty |100|1|1|
|1| one entry in $(b,1)$ |56|1|1|
|2| one entry in $(a,b)$ |24|1|0|
|3| two entries below $a$ with sum in $(a,b)$ |8|−1|0|
|4| $0<u<.49b$, $b-u<v<b$ |6|0|−1|
|5| one entry below $a$ |50|0|0|

To check the bounds divide by $p$. The single-entry density is $(1-t)^{-1/3}/(3t)$. On row 1 substitute $z=(1-t)^{1/3}$ and integrate $\sum_{j=0}^{19}z^{3j+1}$ up to $.873$. On row 2 use $(1-t)^{-1/3}\ge1+t/3$ and $\log(b/a)\ge2(u+u^3/3)$ with $u=(b-a)/(b+a)$. Row 5 follows by divergence as $\delta\downarrow0$.

For row 3 scale by $a$ and integrate the first coordinate $t$ from $.01$ to $.99$, the second from $1-t$ to $.999$. The sum is below $b/a$. Dropping the factor from the remaining cofactor gives a lower bound
$$
 \frac1{18}\left(\sum_{j=1}^{30}\frac{.99^j-.01^j}{j^2}-\frac5{999}\right)
$$
by expanding $-\log(1-t)$ and using $\log 99<5$. For row 4, the two orders cancel the factorial. The limiting lower bound is $\frac19\sum_{j=1}^3 .49^j/j^2$ by the same expansion after scaling by $b$, with the first coordinate running from zero to $.49$. All four rational bounds are strict, so the fixed lower cutoff is harmless for sufficiently small $\delta$.

## The correction

Let $\nu$ denote the one-site law and $\nu_i$ its conditional probability on cell $i$. Use the symmetric integer array $c_{ijk}$ specified in [the exact check](check_moments_obstruction.py), listed in lexicographic order on $i\le j\le k$. Take the law
$$
 \nu^{\otimes3}+\frac{p^3}{182040}\sum_{i,j,k=0}^5 c_{ijk}\nu_i\otimes\nu_j\otimes\nu_k.
$$
The check verifies $c_{000}=-182040$, $10^6 c_{ijk}\ge-182040m_i m_j m_k$, and $\sum_k c_{ijk}=0$. These imply the claimed zero, positivity on every cell product and preservation of all pair marginals. In particular the mass is one.

Put $z=x^2$ entrywise. The same integer check verifies
$$
 \sum_{j,k}c_{ijk}x_j w_k=0\quad(w=x,y,z),\qquad
 \sum_{i,j,k}c_{ijk}u_i v_j w_k=0\quad(u,v,w\in\{y,z\}).
$$
Give $P_1,P_2,P_3$ integer degrees $1,2,3$. As $7\min(a_1,a_2/2,a_3/3)>.664\cdot7/4>1.16$, the allowed total degrees are at most six and three respectively. Two positive degrees summing to at most three are $1,1$ or $1,2$, covered by the first identity for every fixed cell at the remaining site. Among three positive degrees summing to at most six, the two smallest sum to at most three unless all equal two, covered by the second identity. Any zero degree uses a pair marginal. This proves the theorem. ∎

## Why the discrepancy survives on a vanishing set

The total variation distance from the product law is at most
$$
             \frac{p^3}{2\cdot182040}\sum_{i,j,k}|c_{ijk}|
                          \ll p^3\asymp\delta .
$$
It is also at least $p^3$, by the mass lost at the empty triple. Thus even agreement to order $\delta$ in total variation on all three lists, together with all the exact equalities in the theorem, can lose the atom.

For clarity, under the independent law the actual columns $P_j$ have means $1+o_{\delta\downarrow0}(1)$. This can also be read off directly from the list measure. Mark a sublist of total size $u\le a_j$. The remaining integral is
$$
    \int_{[0,1-u)}(1-u-v)^{-\alpha}\,J_\delta(dv)
     =r_\delta^{-1}\bigl(1+O(e^{-c/\delta})\bigr).
$$
Indeed scale the remaining masses by $1-u$. By the [one-site calculation (7)](inert-projection.md#the-one-site-conditional-expectation) the result is $(1-u)^{-\alpha}/r_{\delta/(1-u)}$ times the limiting one-site sieve mass relative to its Euler product at cutoff exponent $\delta/(1-u)$. That mass is $1+O(e^{-c/\delta})$ by the fundamental lemma, uniformly since $1-u\ge1-a_3>1/2$. The prefactor equals $1/r_\delta$. Integrating against the marked signed measure $M_\delta|_{[0,a_j]}$ gives the stated means after normalization, since the absolute mass and inverse normalizer cost at most fixed powers of $1/\delta$. The same calculation at $u=0$ gives $p\sim r_\delta$.

It follows by independence, then by the preserved tests above, that (4) of [the projection note](inert-projection.md#the-observables) holds up to $o_{\delta\downarrow0}(1)$ for this coupling. Its clean triple is absent. The very same positive inequality forces the largest change under projection to be at least
$$
                  .05/146.699642-o_{\delta\downarrow0}(1).
$$
Thus information about the internal divisions of an inert mass, beyond these signed moments, is essential to that argument.
