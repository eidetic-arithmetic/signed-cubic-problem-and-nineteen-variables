# A four-cycle test with disjoint large prime factors

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Two clean sites with a third sieve](third-centers.md#two-clean-sites-with-a-larger-third-sieve) · [The obstruction for a common dilation](third-length.md#how-many-positions-can-reach-one-target) · [Finite checks](check_prime_rectangles.py)

Divide the first and last shifts by **different** marked primes. In the resulting graph the two endpoint variables can be removed by a trace of length four. There is no growing walk length. The marks have different sizes for a reason. For fixed columns of a rectangle, the two rows can be counted on independent progressions of power length. This gives an upper bound for the absolute sum at precisely the scale required for the signed sum. The test below asks for cancellation on that scale.

## The criterion

Write $L=\log X$, let $I$ denote the inert primes outside six in $\mathbb Q(\sqrt[3]2)$, and use
$$
 \rho_R(v)=\mathbf1_{r\nmid v\ (r\in I,\ r\le R)},\qquad
 \rho=\rho_\infty,\qquad V(R)=\prod_{r\in I,\ r\le R}(1-1/r).
$$
Take $Y=X^{\exp(-C\sqrt{\log L})}$ with $C$ as in the [third sieve](third-centers.md#two-clean-sites-with-a-larger-third-sieve). Put $Z=X^\zeta$ for any fixed $0<\zeta<10^{-5}$. Let
$$
 H(u)=\rho(u)-\lambda\rho_Y(u),\qquad
 \lambda=\frac{e^{\gamma/3}}{\Gamma(2/3)}\frac{V(X)}{V(Y)} .
$$
Here $\gamma$ is Euler's constant. For powers of two $P,Q$ in
$$
 X^{.30}\le P\le X^{.31},\qquad X^{.67}\le Q\le X^{.68},
$$
consider the following ordered rectangles. At each corner $(i,j)\in\{1,2\}^2$ require
$$
 t_{ij}=m_i p_{ij}+2=n_j q_{ij},\qquad u_{ij}=t_{ij}-1,\qquad
 X<t_{ij}\le2X,\quad t_{ij}\equiv3\pmod{108}.                       \tag{1}
$$
The $p_{ij}\in[P,2P)$ and $q_{ij}\in[Q,2Q)$ are primes congruent to two modulo three, hence transpositions. All $m_i,n_j$ are positive integers avoiding $I$ through $Z$.

Use only rectangles satisfying the following additional restrictions.

* The rows have different $m_i$ and the columns have different $n_j$. The eight prime marks are distinct.
* A prime above $Y$ dividing a center $u_{ij}$ divides no other center, no $m_i$ or $n_j$ and none of the eight marks.

Denote the resulting set by $\mathcal R_{P,Q}$, and set
$$
 T_{P,Q}=\sum_{\mathcal R_{P,Q}}\prod_{i,j}H(u_{ij}),\qquad
 B_{P,Q}=P^2Q^2 L^{-32/3}.
$$

**Theorem.** Uniformly over these dyads,
$$
 \sum_{\mathcal R_{P,Q}}\prod_{i,j}|H(u_{ij})|\ll_\zeta B_{P,Q}.    \tag{2}
$$
If the number of clean triples $t,t-1,t-2$ in the original interval and progression is $o(X/L)$ along a sequence, then for every sufficiently large $X$ in that sequence,
$$
                T_{P,Q}\gg B_{P,Q}\quad
                \text{on }\gg L^2\text{ pairs }(P,Q).              \tag{3}
$$
Consequently $\sum_{P,Q}|T_{P,Q}|/B_{P,Q}=o(L^2)$ would suffice for the unrestricted lower bound.

Each retained rectangle is uniquely determined by its eight primes. Indeed the four linear equations in $m_1,m_2,n_1,n_2$ have determinant up to sign
$$
        p_{11}p_{22}q_{12}q_{21}-p_{12}p_{21}q_{11}q_{22},
$$
nonzero by distinctness. Thus (3) is a fixed-order signed sum over actual prime names. The only cubic labels needed at the row and column variables are through an arbitrarily small fixed power. All larger cubic tests occur inside the four separate center functions.

## The large trace under failure

Use the graph of (1) before either extra restriction, with a single corner giving an edge between $m$ and $n$. Write $M=X/P$, $N=X/Q$. The variables have sizes $m\asymp M,n\asymp N$ on fixed enlarged dyads. There is at most one edge for a given $m,n$. Indeed $m,n$ are odd and coprime since their gcd divides two. Hence $p$ is fixed modulo $n$, and $n>2P$ eventually. Each row has $O(P)$ edges because $q>\sqrt{2X}$, and each column has $O(Q)$ edges because $t-2$ has boundedly many prime factors above $X^{.30}$. There are $O(X)$ edges.

Let $A$ be the real matrix with entry $H(u)$ on each edge, zero elsewhere. Take the vectors $f(m)=\rho(m)$ and $g(n)=\rho(n)$ on the two enlarged dyads. Each mark is allowed, so
$$
 f^{\mathsf T} A g
   =\sum_{t,p,q}\rho(t-2)\rho(t)H(t-1),                            \tag{4}
$$
where $t,p,q$ obey the one-corner conditions. The small sieves of the graph are redundant here.

Summed over $P,Q$, the part in (4) containing $\rho_Y$, **before** multiplication by $\lambda$, is
$$
                            \gg X V(X)^2 V(Y).
$$
This follows from the [pair count and the independent labeled partitions](third-centers.md#two-clean-sites-with-a-larger-third-sieve) with $w=t-2,v=t$. Each limiting partition has positive probability of a transposition mass in any fixed open subinterval strictly inside the indicated exponent range. This follows already by taking a size-biased first part. Interior intervals ensure the corresponding dyads are included.

For each dyad pair the count is
$$
                  \ll L^{-2} X V(X)^2 V(Y).
$$
Indeed fix the two primes. The divisibilities give a progression modulo $108pq$ of length $\gg X^{.01}$ up to a constant. Sieve the two endpoints against inert primes through $Z$ and the center through $Y$, at level $X^{.002}$. All the roots are distinct and neither mark divides the sieve modulus. The upper sieve gives $O(XV(X)^2 V(Y)/(pq))$ by $V(Z)\asymp_\zeta V(X)$ and Mertens. Sum the reciprocal primes over the two dyads. Thus $\gg L^2$ dyad pairs have count of this order.

The part containing $\rho(t-1)$ in (4), summed over all dyad pairs, is $o(X/L)$ under failure, by bounded multiplicity. On $\gg L^2$ pairs the negative term therefore dominates, giving
$$
                |f^{\mathsf T} A g|\gg X/L^3 .
$$
The one-site upper sieve gives $\|f\|^2\ll M L^{-1/3}$ and $\|g\|^2\ll N L^{-1/3}$. Hence
$$
 \|A\|_{\rm op}\gg\sqrt{PQ}\,L^{-8/3},\qquad
 \operatorname{tr}((A A^{\mathsf T})^2)\ge\|A\|_{\rm op}^4
                                          \gg B_{P,Q}.              \tag{5}
$$
The trace is exactly the ordered rectangle sum without the two extra restrictions. Terms with a repeated row or column cost $O(X(P+Q))=o(B_{P,Q})$ by the degree bounds and $P^2Q\ge X^{1.27}$. We show next that the other deletions also cost $o(B_{P,Q})$.

## Independent progressions for the two rows

For distinct columns put $g_0=(n_1,n_2)$, $d=[n_1,n_2]$. In one row denote the two small primes by $a,b$. They are distinct since an equal pair would give the same $t$ and thus the same prime divisor $q>\sqrt{2X}$ and the same column. The row satisfies
$$
 a\equiv b\pmod{g_0},\qquad
 m\equiv-2/a\pmod{n_1},\qquad m\equiv-2/b\pmod{n_2}.              \tag{6}
$$
A common divisor of a mark and its column would divide two, and both are odd. In particular $g_0\le P$. For compatible choices the row variable is fixed modulo $d$. The crucial inequalities are
$$
     d\asymp N^2/g_0,\qquad M/d\gg X^{.03},\qquad P<N/10 .
$$
For each column pair one can choose each $(a,b)$ in $O(P^2/g_0)$ ways even without primality, then $m$ in $O(M/d)$ ways. The two corresponding $q$'s are determined. The bound for two rows, summed over $O(N^2)$ column pairs, is
$$
        \ll N^2\left(\frac{P^2}{g_0}\frac{M g_0}{N^2}\right)^2
                = P^2 Q^2.                                         \tag{7}
$$
In the middle expression the factors of $g_0$ cancel separately for every column pair. The cost of $g_0>X^{.05}$ saves a power since the number of such column pairs is $O(N^2 X^{-.05})$ by summing over common divisors.

In the remaining range, every deletion below saves more than any power of $L$ relative to (7). We give the details with no primality saving.

* A repeated small mark between rows fixes one of $a,b$ in the second row, saving a factor $O(1/P)$. Equal large marks within one row are impossible since $q$ would divide $2(a-b)$. Equality between rows fixes the second $m$, saving $O(d/M)$.
* If a center in a row has a prime $r>Y$ in common with $d$, that prime cannot divide its own column $n_j$. It divides the other column and is coprime to $g_0$. For the first center this forces $b\equiv2a\pmod r$, by (6). For the second interchange $a,b$. For each of the $O(L)$ prime possibilities in $d$, a second congruence on one mark costs a factor $O(1/r+g_0/P)$ in its count. Delete these rows.
* A prime $r>Y$ common to the two centers in one row divides $a-b$. A prime common to a center and a small mark is specified by that mark. After fixing all small marks there are $O(L)$ possibilities in either case. Each is coprime to $d$ by the previous deletion. Hitting a center fixes $m$ modulo $r$ or is impossible. This costs $O(1/r+d/M)$ relative to the progression bound. A center is coprime to its own $m$. It cannot share a large mark from the same row, since the other corner's $q$ would have to divide $2a-b$ or $2b-a$, nonzero and smaller than $q$ in absolute value.
* For a common prime above $Y$ of a center in one row and a center, row variable or large mark in the other, fix that other row first. Again there are $O(L)$ possible primes and the same progression saving.

As $Y$ exceeds every fixed power of $L$, the total is $o(B_{P,Q})$ for bounded weights. This proves (3).

## Absolute bound at the trace scale

It suffices to consider $g_0\le X^{.05}$ and the same nonrepeated rows and columns. Put $J(v)=\prod_{r\mid v,\ r>5}(1+50/r)$ over primes. For each fixed column pair and fixed small marks $a,b$, sum the absolute weights in one row. We claim the upper bound
$$
 \ll_\zeta \frac M d\, L^{-3}
       J(n_1)J(n_2) J((a-b)(2a-b)(a-2b)).                           \tag{8}
$$
On its progression of step $d$, impose both primality tests on the affine forms $q_j$ by sieving through $Z$. Impose the small inert exclusions on $m$. At either center use
$$
                     |H(u)|\le\rho_Z(u)+\lambda\rho_Y(u).
$$
Expand the two upper bounds. Outside $2,3,5$ and the primes dividing
$$
                 n_1 n_2 a b (a-b)(2a-b)(a-2b)
$$
the roots of the five possible tests are distinct. In the $m$ coordinate they are $-2/a,-2/b,0,-1/a,-1/b$. All marks $a,b$ exceed the sieve cutoff. Omit the tests at exceptional primes, costing at most $J$ of the indicated factors up to an absolute constant, since $(1-5/r)^{-1}\le1+50/r$ for $r>5$. The upper sieve of level $X^{.002}$ on a progression of length $O(M/d)$, enlarged to the whole row range, now gives (8). Indeed the two prime tests cost $O_\zeta(L^{-2})$, the row $V(Z)$, and each center $O(V(Z)+\lambda V(Y))\ll_\zeta L^{-1/3}$. The level errors, with fixed divisor-power coefficients, are absorbed by $M/d\gg X^{.03}$.

For the small marks in one row we use
$$
 \sum_{\substack{a,b\in[P,2P)\ \text{prime},\ a\ne b\\a\equiv b\ (g_0)}}
       J((a-b)(2a-b)(a-2b))
       \ll \frac{P^2 J(g_0)}{\varphi(g_0)L^2}.                      \tag{9}
$$
Fix $a$. Extract factors at the primes of $g_0$, then expand $J$ on squarefree divisors $e$ coprime to $6g_0$. The part with $e>X^{.02}$ costs $X^{-.02+o(1)}$ per pair by the divisor bound. For smaller $e$ there are at most $3^{\omega(e)}$ unit classes for $b\bmod e$, since $a>e$. Brun–Titchmarsh at modulus $e g_0\le X^{.07}$ costs $O(P/(\varphi(e g_0)L))$ per class. Sum by convergence of $\sum_e150^{\omega(e)}/(e\varphi(e))$, then use $O(P/L)$ choices for $a$. This gives (9).

Multiply (8) and (9) for each of the two rows and use $d=n_1 n_2/g_0$. All remaining factors $J(g_0)$ and $g_0/\varphi(g_0)$ are bounded by fixed powers of $J(n_1)J(n_2)$ times an absolute constant. For each fixed $A>0$ we have
$$
              \sum_{n\asymp N}\rho_Z(n)J(n)^A\ll_{A,\zeta} N L^{-1/3}.
$$
Indeed expand the product over squarefree $e\mid n$ with coefficients at most $C_A^{\omega(e)}/e$. For $e\le\sqrt N$ sieve $n/e$ through $Z$, and for larger $e$ use the convergent tail with denominator $e^2$. Summing the columns now costs
$$
 \ll_\zeta N^2 L^{-2/3}
      \left(\frac{M P^2}{N^2} L^{-5}\right)^2
            =O_\zeta(B_{P,Q}),
$$
as asserted in (2). ∎

The progression count controls the absolute weights including the two prime tests in each row. It does not show cancellation between the complete and truncated center tests with those primes required. The missing estimate is a signed one even after all repeated large prime factors of the centers have been removed.
