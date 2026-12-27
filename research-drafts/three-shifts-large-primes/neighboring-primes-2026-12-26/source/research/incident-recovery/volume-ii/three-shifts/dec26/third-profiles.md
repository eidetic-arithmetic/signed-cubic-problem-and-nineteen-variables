# The third factorization given both small factorizations

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The centered graph and its parameters](third-centers.md#centering-an-arbitrary-test) · [Finite residue checks](check_third_profiles.py)

Take $t$ uniformly from $X<t\le 2X$, $t\equiv3\bmod108$, with $w=t-i$, $v=t-j=w+k$ both completely clean and $u=t-l=w+c$ clean through $Z$. Use the constants of the [third-sieve theorem](third-centers.md#two-clean-sites-with-a-larger-third-sieve),
$$
 L=\log X,\quad z=\sqrt{\log L},\quad B=L^D,\quad
 Y=X^{\exp(-Cz)},\qquad B\le Z\le Y .
$$
Let $\mathcal P_{\le y}(n)$ record every prime power in $n$ through primes $p\le y$, i.e. the vector of the $p$-adic valuations at these primes. Use $\mathcal P_{(B,Y]}$ similarly.

## The conditional law

**Theorem.** Choose $1\le m\le e^z$ distinct integers $c_1=c,c_2,\ldots,c_m$ of absolute value at most $L^2$, none equal to $0,k$. Write $u_r=w+c_r$. Reveal
$$
   A=\left(\mathcal P_{\le Y}(w),\mathcal P_{\le Y}(v),
                  (\mathcal P_{\le B}(u_r))_{r\le m}\right).
$$
For $T=(\mathcal P_{(B,Y]}(u_r))_{r\le m}$ one has uniformly
$$
   \mathbb E_A\, d_{\mathrm{TV}}\big(\mathcal L(T\mid A),\ \mu_Z\big)=o(1).
                                                                    \tag{1}
$$
The law $\mu_Z$ puts zero at $r=1$ for inert $p\le Z$. At every other coordinate it uses an independent geometric variable with probabilities $(1-1/p)p^{-j}$ for $j\ge0$. In particular the conditional test may be chosen after seeing $A$. One can take just $m=1$ or include a whole window of offsets.

Moreover, the law of $A$ itself changes by $o(1)$ in total variation when the test on $u$ is raised from $B$ to any such $Z$. Neither conclusion specifies the distribution above $Y$.

The graph has to accommodate the variables in $A$ in the edge test. Some of the tested primes label the walk itself. These primes need care since the dilation is divided out at a different set of primes on each step.

## The stronger centered estimate

First truncate all primes $p>B$ to hit indicators. Let $A',T'$ denote the corresponding records. Write $\nu$ for the law of independent hits of probabilities $1/p$ at all coordinates of $T'$, including the inert ones. In $A'$ also truncate the valuations $p\le B$ at the first exponent $j_p$ with $p^{j_p}\ge L^{D+100}$.

Use the coins, groups, $F,G$ and unrestricted interval sum of [the centered estimate](third-centers.md#centering-an-arbitrary-test). For every $|h|\le1$,
$$
 \sum_{X<t\le2X}\Omega(w,v)F(w)G(v)
       \left(h(A',T')-\int h(A',t')\,d\nu(t')\right)
                         \ll XL^{-4}.                                \tag{2}
$$
All small tests, including any required cutoff at $B$, may be put in $h$. We explain the changes in the proof of that estimate.

As in [the raw graph](third-centers.md#the-graph-and-the-omitted-products), a step goes from $n$ to $n'=n+kD_0$, with $D_0$ the shared product, or in the reverse direction. Use the same edge multiplier (4) except that $\rho_B H_0$ is replaced by half the difference in (2). Read $A',T'$ on the original source, original target and the $m$ centers $n+c_r D_0$, with the following conventions.

* At $p\le B$ read the valuations at those positions directly. All group primes are greater than $B$ eventually, so $D_0$ is a unit.
* At $p>B$ dividing $D_0$ set **all** readings on this edge to zero.
* At all other primes read the hits directly.

When stripping $D_0$ this agrees with the desired difference unless some shared label also divides $wv\prod_r u_r$. The collision bound in [the stripping calculation](third-centers.md#returning-to-the-original-shifts) now uses $O((m+2)L)$ in place of $O(L)$ for the number of distinct prime divisors. The error is still smaller than every inverse log power.

Strengthen goodness of a list by requiring that no three distinct omitted products are equal modulo **any** prime $p\in(B,Y]$ outside the list. The proof of the bad-list bound still works. Indeed the possible prime $p$ is found from the nonzero difference of two products before the last label is chosen. On the event in question all factors of the third product other than this last label are units at $p$. Thus the last label is restricted to one class. The estimate for that class and the count of triples of selections are unchanged.

## Charges in both directions

In a walk of length $N$ write $h_j$ for the vertex offsets from the root, $0\le j\le N$, and $b_{jr}$ for the $r$th center offset of edge $j$, $1\le j\le N$. In the direction of travel the center is at displacement $c_rD_0$ or $(c_r-k)D_0$ from the current vertex. Define a forward charge on the edge if any of these occurs.

1. A center offset equals any earlier center offset or any vertex offset already visited.
2. A center offset is congruent to two earlier center offsets distinct as integers at some $p\in(B,Y]$ **outside the current list**.
3. A center offset is congruent to a visited vertex offset modulo some $p$ in the list at that visit, with $p$ **outside the current list**.

Use the same rules in reverse order for reverse charges. All offsets have absolute value at most $(4N+2L^2)H_*<X$. For rule 1 each target determines $D_0$ exactly. For rule 2 each pair of earlier distinct offsets supplies $O(L)$ possible primes. Rule 3 has at most $(N+1)Ms$ choices of a visit and a slot. At each specified modulus the required congruence determines the omitted product modulo $p$ because $p$ is outside the current list and $c_r,c_r-k$ are units there. Goodness leaves at most two choices. Thus in either direction the fraction of omission choices causing a charge given the past is
$$
          \ll (m^3N^2 L +m(N+1)Ms)/M^s\le L^{-1900}.
$$
By the absolute row bound as in [the walk estimate](third-centers.md#averaging-the-root), the total independent group mass of walks with at least $N/8$ charges in one direction is at most
$$
                    2^{N+1} C_2^{sN} L^{-1900N/8}.
$$
For the backward bound first reverse the walk using the identical joint list coefficients and translation invariance of the group residues. The orientations of the edge centers stay attached to the original edges. One can drop the return restriction when bounding the positive masses in either direction.

On all other walks retain the set $J$ of edges uncharged in **both** directions, so $|J|\ge 3N/4$. Work on a compatible path, and let $Q$ be the product of all labels ever active.

* Every retained center offset is distinct as an integer from every vertex offset and from every other center offset. Centers on the same edge are distinct since the $c_r$ are distinct.
* For $p\in(B,Y]$ not dividing $Q$, at most two retained centers occupy a given residue. Two on the same edge are impossible since $D_0$ is a unit and $0<|c_r-c_{r'}|<p$. Otherwise the third occurrence would give a forward charge.
* For $p\mid Q$, every retained center reading at $p$ is zero. If $p\mid D_0$, this is the convention above. If $p$ is in the current list and omitted then the current vertex is zero modulo $p$ while the displacement to the center is a unit. The same argument applies if $p$ is in the opposite list. If $p$ is in neither endpoint list, a hit requires meeting a vertex where $p$ is active, giving rule 3 in one direction.

The exclusion of current-list primes in rule 2 matters for the counting argument. Its use in the second bullet is only at primes outside the whole walk.

## Centering with the endpoints still visible

Use [the root averaging proof](third-centers.md#averaging-the-root) with all primes through $Y$. At primes dividing $Q$ the records are deterministic. Elsewhere record a hit if any vertex or center is zero modulo $p$, giving the actual residue of the root modulo $p^{j_p}$ on such a hit for $p\le B$, and modulo $p$ otherwise. There are $O(mN)$ tested positions. The sum of independent hit probabilities is $O(mN\log L)$. The same expansion by differences from a blank value, now through degree $d=\lceil C_3mN\log L\rceil$, works because
$$
    d\log Y\ll L e^{-z}\log L=o(L).
$$
Indeed the small moduli $p^{j_p}$ are bounded by $L^{2D+100}<Y$ eventually. Even allowing all their residues on a hit, the summed rounding errors are at most $P^{-1}\exp(O(d\log Y))$ on a dyad $[P,2P)$. The error sum after restoring the list coefficients and deterministic damping is unchanged. The no-other-group-hit lower bound used for that sum is needed only at the vertices where the damping occurs.

To bound the main term retain the factors from active primes and include all other damping in the bounded test. Apply the [residue expansion](third-centers.md#residues-at-the-centers-of-a-walk) to the $m|J|$ retained center coordinates, using **all** vertex hits and all other center hits as outside coordinates. At a prime $p>B$ outside $Q$ the same signed measures apply. The singleton bound uses the number $O(mN)$ of outside coordinates instead of $N$. The $r\ge2$ bound uses at most two retained coordinates in a residue class as before. For $\lambda=L^{800}$ the total is
$$
  \sum_{B<p\le Y,\ p\nmid Q}\ \sum_{S\ne\varnothing}\lambda^{|S|}d_p(S)
                           \ll \lambda^2(mN)^2(1+L)/B=o(1)
$$
since every relevant offset difference is nonzero. At $p\mid Q$ the retained coordinates are zero. Expand their masses as $\delta_0=P_i-p^{-1}e_i$ in the notation of the residue expansion. The product of the extra absolute costs is at most
$$
              \prod_{p\mid Q}(1+2\lambda/p)^{mN}=1+o(1)
$$
since there are at most $(N+1)Ms$ such primes, all above $B$.

For a retained edge, if none of its $m$ center coordinates occurs in a nonempty selection at any prime above $B$, the measure supplies precisely the independent hit law $\nu$ there, independent of the outside records. Its entire test then integrates to zero for **every** value of its $A'$. The vertex hits in $A'$ and in the damping remain among the outside records, and the center hits through $B$ are left untouched. Thus we gain $\lambda^{-|J|}$ from these expansions, a gain per edge even for a joint test of $m$ centers. Summing with the deterministic damping only costs $L^{o(N)}$ by the no-other-group-hit argument above. This and the estimate for many charges give (6) of the graph proof. Its endpoint calculation, with the modified stripping already explained, proves (2).

## Conditioning after a rare event

Use (2) with the full clean tests on $w,v$ and the progression. In $h$ include avoidance through $B$ on $u_1$ and absence of inert hits in $(B,Z]$ there. Write $\mathcal L_Z$ for the law in the theorem and $\nu_Z$ for the indicator version of $\mu_Z$. Under $\nu$ the latter absence has probability $V(Z)/V(B)$, leaving $\nu_Z$ upon conditioning. Use [coin removal (7)](third-centers.md#the-sharp-cutoff-and-the-joint-laws) at $Z$ and $B$, multiplying the second error by $V(Z)/V(B)$. The [two asymptotics](third-centers.md#two-clean-sites-with-a-larger-third-sieve) for the masses have precisely this ratio up to $1+o(1)$. Consequently, by uniformity over bounded tests of the joint record,
$$
        d_{\mathrm{TV}}\big(\mathcal L_Z(A',T'),\
                          \mathcal L_B(A')\otimes\nu_Z\big)=o(1).
$$

Remove the truncations. On the integers the probability cost even after conditioning is
$$
       \ll L(m+2)\left(\frac{B}{L^{D+100}}+
                          \sum_{p>B}\frac1{p^2}\right)=o(1).
$$
Indeed the population has size $\gg X/L$, each shift is positive and at most $3X$ and one counts multiples. The probability of a second occurrence in the independent law is at most $m\sum_{p>B}1/p^2$. Thus
$$
        d_{\mathrm{TV}}\big(\mathcal L_Z(A,T),\
                          \mathcal L_B(A)\otimes\mu_Z\big)=o(1).
$$
Projection gives the assertion about $A$. Replace $\mathcal L_B(A)$ in the product by $\mathcal L_Z(A)$ at this same cost. The distance to the resulting product is exactly the expectation in (1), proving the theorem. ∎
