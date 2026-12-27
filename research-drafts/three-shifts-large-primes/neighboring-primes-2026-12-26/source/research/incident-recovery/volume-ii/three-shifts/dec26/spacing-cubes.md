# Multiplicative cubes of one color in every sparse row population

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Random spacings](planted-spacings.md#a-common-random-spacing-for-three-anchors) · [Finite checks](check_spacing_cubes.py)

Use the rows $\mathcal S$ of the [spacing theorem](planted-spacings.md), with $|\mathcal S|\ge c_0 X/\log X$. Write $L=\log X$, $\ell=\log L$, $w_i=t-i$. Give the rows any coloring with at most $L^C$ colors, where $C\ge1$ may depend on $X$. The color can use the complete factorizations of the three integers.

## Many opposite corners

**Theorem.** Fix $0<\alpha\le1$ and $0<\varepsilon<\alpha^2/3$. There are constants $a>0$ and $s\in(\alpha-\varepsilon,\alpha)$ such that for $1\le C\le a\ell/4$, putting
$$
       r=\lfloor\log_2(a\ell/C)\rfloor,\qquad
       Y_*=\exp(4\ell L^s)=X^{o(1)}
$$
all but $o(|\mathcal S|)$ of the initial rows $t$ have the following property at each anchor $i$. There are at least
$$
                  \exp((\alpha^2/3-\varepsilon)\ell^2)                 \tag{1}
$$
**distinct opposite rows** in cubes
$$
           t_A=i+w_i\prod_{b\in A}\frac{v_b}{u_b},
                      \qquad A\subset\{1,\ldots,r\}.                  \tag{2}
$$
For each such cube, $t_\varnothing=t$, the opposite row is $t_{\{1,\ldots,r\}}$, and the following hold.

* All $2^r\asymp(\log\log X)/C$ corners are distinct, in $\mathcal S$, and of the original color.
* The $2r$ integers $u_b,v_b$ are pairwise coprime and greater than one. All are squarefree products of allowed primes between $L^5$ and $\exp(L^s)$. The product of the $u_b$ divides $w_i$. The prime powers of $w_i$ above $\exp(L^s)$ are fixed at every corner.
* For this anchor the cubes can be chosen together so that any prime above $Y_*$ divides **at most one** of the integers $t_A-j$, $j\ne i$, over all distinct corners in their union. No such prime divides both an anchored integer and any of these other integers.

For fixed $C$ this gives order $\log\log X$ corners. At $C=a\ell/4$ the four corners can instead be made to agree on any preassigned $\lfloor a\ell^2/(4\log2)\rfloor$ binary readings of a row.

If one restricts to a population with an inert divisor at a specified nonanchored site in every row, every distinct corner needs a different prime there since $Y_*<X^\delta$ eventually. The theorem asserts the existence of cubes within the supplied population. Its conclusion allows all these inert divisors to be present.

## Indexing the alternatives

Use [the random spacing](planted-spacings.md#choosing-the-prime-factors) with mesh chosen so that
$$
     c=\sum_{j=1}^m\lambda_j\gamma_j>\alpha^2/3-\varepsilon/4,
       \qquad s>\alpha-\varepsilon.
$$
Here the pools have upper limits $\exp(L^{s_j})$, $\gamma_j=\alpha-s_j>0$, $\lambda_j=\tfrac23(s_j-s_{j-1})>0$, and $N_j=\lfloor L^{\gamma_j}/(2m)\rfloor$. Choose the same independent spacing $d$ for all anchors. At one anchor $x=d w_i$ the [high probability estimates](planted-spacings.md#a-count-of-possible-observed-integers) give the following data.

* The pool primes of $x$ are simple, with sets $P_j$ of sizes $N_j+k_j$ and $k_j=(\lambda_j+o(1))\ell$.
* The possible rows with this same $x$ are a family $\mathcal F$ of density at least $L^{-4}$ inside
$$
          \mathcal B=\prod_j\binom{P_j}{k_j},
        \qquad \log |\mathcal B|=(c+o(1))\ell^2.
$$
The sets in one tuple are the primes left in the low row. Conditional on $x$ the tuple is uniform in $\mathcal F$.

Explicitly, all integers at the anchored site in this family have the form $M q$ with the same $M$, where $q$ is the product of the primes in the chosen tuple. These products are distinct and $q\le\exp(2\ell L^s)$ for large $X$. For two different pairs $(q,j),(q',j')$ with $j,j'\ne i$, any common prime of $M q+i-j$ and $M q'+i-j'$ divides
$$
                  q'(i-j)-q(i-j').
$$
This is nonzero since $q,q'$ are odd, the nonzero offsets are in $\{\pm1,\pm2\}$, and equal offsets would require equal products for vanishing. Its absolute value is below $Y_*$. A prime above $Y_*$ at the anchor divides $M$, so cannot occur on the other sites. This proves the assertion about the union once the cubes are constructed inside a single $\mathcal F$.

## Doubling one coordinate at a time

We prove the following deterministic claim with $A_0=C+6$. Every family $E\subset\mathcal B$ of density at least $L^{-A_0}$ has a member belonging to at least (1) different opposite-corner choices with all corners in $E$. Here different coordinates of a cube must change disjoint sets of prime factors.

Let $\gamma_*=\min_j\gamma_j$, $\lambda_*=\min_j\lambda_j$. Fix $b_*>0$ with $b_*\gamma_*/4>10$, put $b_0=\lceil b_* C\rceil$, and take $a>0$ so small that
$$
          2 (b_*+1)a<\lambda_*/4,\qquad 8a<\varepsilon/4.
$$
In each pool assign $k_{jh}=b_0 2^h$ low primes to coordinate $h<r$ and the remaining low primes to coordinate $r$. Thus $k_{jh}\ge b_0 2^h$ throughout. Partition $P_j$ uniformly into $r$ labeled parts $P_{jh}$ of sizes differing by at most one. Write
$$
           \mathcal B_\Pi=\prod_{h=1}^r \mathcal B_h,\qquad
           \mathcal B_h=\prod_j\binom{P_{jh}}{k_{jh}}.
$$
Unions in each pool identify this product with a subfamily of $\mathcal B$. By permutation symmetry, choosing a random partition then a uniform member gives the uniform law on $\mathcal B$. Fix a partition on which the density of $E$ is at least $L^{-A_0}$. Uniformly in the partition,
$$
 \log|\mathcal B_\Pi|=\sum_{j,h} k_{jh}\log N_j+O(\ell\log\ell)
                      =(c+o(1))\ell^2.                               \tag{3}
$$
Indeed each part has size comparable to $N_j/r$, each $k_{jh}=O(\ell)$ and $r=O(\log\ell)$.

A pair of independent choices on coordinate $h$ is good if they share at most half their names in every pool of that coordinate. The failure probability is at most
$$
 \sum_j 2^{k_{jh}}
        \left(\frac{k_{jh}}{|P_{jh}|}\right)^{k_{jh}/2}
                     \le L^{-(A_0+2)2^h}.                             \tag{4}
$$
The first bound follows by fixing a subset of at least half the old names and testing its containment in the new sample. The second uses $\log |P_{jh}|\ge(\gamma_*-o(1))\ell$ and the choice of $b_0$.

For $0\le h\le r$ take two independent uniform choices in each of the first $h$ coordinates and one in each remaining coordinate, all independent. Let $p_h$ be the probability that all $2^h$ corners belong to $E$ and the first $h$ pairs are good. For the transition to $h$ condition on all choices except at coordinate $h$. The two copies of the preceding test are independent given those data. By Cauchy and (4),
$$
 p_h\ge p_{h-1}^2-L^{-(A_0+2)2^h},\qquad
 p_h\ge 2^{1-2^h}L^{-A_0 2^h}.                                      \tag{5}
$$
The last inequality follows by induction, starting with $p_0\ge L^{-A_0}$. The growing sizes of the coordinates pay for the increasingly rare events in (5).

By averaging the first corner, some member of $E$ has at least $p_r|\mathcal B_\Pi|$ choices for its opposite. Each opposite determines all intermediate tuples. By (3), (5) and $2^r\le a\ell/C$ this number exceeds (1), since $(A_0+1)/C\le8$. On each coordinate cancel the common primes from the two products. The resulting denominator and numerator are both greater than one by goodness. Different coordinates use disjoint names, giving (2) and distinctness by unique factorization. This proves the claim.

## Returning to a typical row

In each color take the members of $\mathcal F$ with fewer than (1) possible opposite rows in same-color cubes inside that fiber. This exceptional family has density below $L^{-A_0}$ in $\mathcal B$. Otherwise the claim applied to the exceptional family itself contradicts its definition. After summing over the colors and dividing by the fiber density at least $L^{-4}$, the conditional probability of exception is at most $L^{C+4-A_0}=L^{-2}$. Sum over the three anchors. With probability $1-o(1)$ over the pair $(t,d)$ all three constructions work. Therefore for all but $o(|\mathcal S|)$ of the original rows at least one spacing gives the assertion at every anchor.
