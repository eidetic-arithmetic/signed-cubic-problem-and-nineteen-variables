# A sign test supported entirely on rows failing strict avoidance

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Quadratic characters](path-characters.md#quadratic-cancellation) · [Earlier split signs on a sifted population](path-split-signs.md#the-population-and-the-sign) · [Odd cycles](odd-prime-cycles.md) · [Checks](check_negative_signs.py)

There is an unweighted count on all the original rows, using a single quadratic character of logarithmic conductor, for which an upper bound below $1/4$ by $c/\log X$ is **equivalent** to the strict lower bound. Every row counted by the new test has at least one inert prime. Five auxiliary progressions of length three give the test. They use just nine translates of the original integer. The five signs satisfy an exact identity coming from two different partitions into progressions.

The arithmetic step is a switch in the character argument at *small* inert hits. It permits a sharp unsifted law even for a row failing avoidance only at the very smallest primes. The switch also gives a sign representation for arbitrary fixed correlations of the clean indicator, to any logarithmic precision. This part requires neither the progression identity nor any hypothesis on the strict count.

## The switch

Use real $Z$ large, $L=\log Z$, $Z\le X\le 2Z$, and
$$
              X<t\le2X,\qquad t\equiv3\bmod108 .
$$
Use the uniform probability on these $N$ rows. Let $I$ be the inert primes outside six of $\mathbb Q(\sqrt[3]2)$, $\rho_Y$ avoidance through $Y$ and $\rho$ complete avoidance. Set
$$
        C_X=\sum_t \rho(t)\rho(t-1)\rho(t-2).
$$
Take $Y=L^{40}$ and any prime $L^{32}\le q\le2L^{32}$. For $m$ positive put
$$
 P_Y(m)=\prod_{\substack{p\mid m\\p>Y}}p,\qquad
 A_Y(m)=\prod_{\substack{p\mid m\\p>Y,\ p\notin I}}p,\qquad
 f_q(m)=\left(\frac{P_Y(m)}q\right)
         \left(\frac{A_Y(m)}q\right)^{\rho_Y(m)} .                 \tag{1}
$$
These are products over distinct primes, and $f_q$ takes values in $\{1,-1\}$. When a small inert prime hits, the reading uses only the ordinary large prime factors. Otherwise one also uses the allowed ones. In particular a clean integer gives $+1$. Only a vanishing proportion of integers on each fixed translate need any large-prime splitting information at all, by the one-site upper sieve through $Y$.

**Sign law.** For all but a proportion $O(L^{-4}\log L)$ of the indicated primes $q$, simultaneously for all $Z\le X\le 2Z$ and all subsets $J$ of the nine shifts
$$
              0,\ -1,\ -2,\ 10,\ 1,\ -8,\ 4,\ -4,\ -12 ,
$$
one has
$$
          \mathbb E_t\prod_{h\in J} f_q(t+h)
              =\mathbb E_t\prod_{h\in J}\rho(t+h)+O(L^{-3}).       \tag{2}
$$
Thus the law on nine signs is within $O(L^{-3})$ in total variation of the following simple law. Pick a uniform row. Keep the $+1$ on every clean shift and toss independent fair signs on the rest. In particular the probability of a negative product on the three consecutive integers alone is
$$
                        \frac12-\frac{C_X}{2N}+O(L^{-3}).          \tag{3}
$$

## Five other progressions

Write $U_i$ for the product of $f_q$ on the three entries of row $i$ of this table.

| $i$ | first | second | third | difference in absolute value |
|---|---|---|---|---|
| 0 | $t$ | $t-1$ | $t-2$ | 1 |
| 1 | $t+10$ | $t+1$ | $t-8$ | 9 |
| 2 | $t+4$ | $t-4$ | $t-12$ | 8 |
| 3 | $t$ | $t-4$ | $t-8$ | 4 |
| 4 | $t+4$ | $t+1$ | $t-2$ | 3 |
| 5 | $t+10$ | $t-1$ | $t-12$ | 11 |

Both halves partition the same nine integers, so
$$
                        U_0 U_1 U_2=U_3 U_4 U_5.                   \tag{4}
$$
In particular every row with $U_3 U_4=1$ and $U_1 U_2 U_5=-1$ fails strict avoidance. The condition uses only the five auxiliary progressions.

**Theorem.** For every good modulus in (2), uniformly on the same height interval,
$$
 \begin{aligned}
  \mathbb E_t U_3U_4&\ll L^{-2},\qquad
  \mathbb E_t U_1U_2U_5\ll L^{-5/3},\\
  \Pr_t(U_3U_4=1,\ U_1U_2U_5=-1)
       &=\frac14-\frac{C_X}{4N}+O(L^{-5/3}).                       \tag{5}
 \end{aligned}
$$
The last formula also holds with the two specified signs reversed. Hence $C_X\gg X/\log X$ is equivalent to an upper bound $1/4-c/L$ for either specified event with a fixed $c>0$ for all sufficiently large heights, on a fixed positive proportion of the indicated moduli. One may instead use the probability averaged over all those moduli, since the discarded proportion is $o(L^{-5/3})$.

**Proof.** In the first product the two rows are disjoint, leaving six different shifts. In the second product each of rows $1,2$ shares a different entry with row $5$ and they share none with each other. Squaring a sign gives one, leaving five shifts. For any $j$ different shifts in the table the chance of complete avoidance on all of them is $O(L^{-j/3})$. Indeed at inert primes above $23$ the $j$ excluded classes on the progression are distinct. Use the upper sieve, for instance at level $Z^{1/3}$ with primes through $Z^{1/1000}$, and fixed-field Mertens. This proves the first two estimates by (2). Multiply the two factors $(1+U_3U_4)/2$ and $(1-U_1U_2U_5)/2$. By (4) their cross term is $-U_0/4$. Now apply (2) also to this term, giving (5). Reversing both signs changes just the two smaller terms. $\square$

There is a fuller version. Let $c_i$ be the probability that all three integers in row $i$ of the table are clean, so $c_0=C_X/N$. For every $\tau\in\{1,-1\}^6$ with product $+1$,
$$
           \Pr_t(U=\tau)
             =\frac1{32}\left(1+\sum_{i=0}^5\tau_i c_i\right)
                               +O(L^{-4/3}).                       \tag{6}
$$
Indeed regard the six rows as vertices and their common entries as edges. Each vertex on one side meets each vertex on the other side once, giving the complete bipartite graph on two triples. For a set of vertices with $a,b$ on the two sides, the product of their signs reads the $3(a+b)-2ab$ crossing edges. Except for the empty and full sets and the singletons and their complements, there are at least four crossing edges. Apply (2) and the upper sieve as before, then expand the six sign indicators. This gives (6). The event in (5) cancels the five unwanted first-order terms of (6).

### The affine identities

The two partitions are available at every original integer, without losing a residue class. To construct the table use $h=6$, $(u_0,u_1,u_2)=(0,-5,-2)$ and, for $a\ne b$ in $\{0,1,2\}$,
$$
      d_{ab}=h+u_b-u_a,\qquad x_{ab}(t)=\frac{t-2u_a}{d_{ab}}.
$$
The three entries are $d_{ab}(x_{ab}-i)$ for $i=0,1,2$. Their subtracted constants are $2u_a,h+u_a+u_b,2h+2u_b$ respectively. Use $(a,b)=(0,1),(1,2),(2,0)$ for the first partition and $(0,2),(2,1),(1,0)$ for the other.

At a common entry of index $i$ the two rational coordinates are related by the homothety
$$
           x_{cd}=i+\frac{d_{ab}}{d_{cd}}(x_{ab}-i).
$$
Around **every** closed walk these homotheties have product of slopes one and translation zero, since the identity holds for the indeterminate $t$. Each $d_{ab}$ has only prime factors $2,3,11$, all allowed. The common entries being tested are integers. There is no assertion that the auxiliary rational coordinates $x_{ab}$ are themselves integers. This is what allows all original $t$ in (5), without imposing divisibility by every denominator.

## Proof of the sign law

For each $m$ define a squarefree label $D(m)$, with all primes above $Y$, by taking $P_Y(m)$ when $\rho_Y(m)=0$, and $P_Y(m)/A_Y(m)$ otherwise. Then $f_q(m)=(D(m)/q)$ in Legendre notation. We have
$$
         \mathbf1_{D(m)=1}=\rho(m)
$$
except possibly when $m$ has all its prime factors at most $Y$. This exception is small even compared to every inverse log power. For $s=1-1/80$, the count through $5Z$ is at most
$$
   (5Z)^s\prod_{p\le Y}(1-p^{-s})^{-1}
       \le (5Z)^s\exp(O(Y^{1/80}))\ll Z^{1-1/160}.
$$
The product estimate follows by comparison with the sum over all integers through $Y$. The switch in (1) is used here. Taking just the inert part above $Y$ would also give the label one to every integer with all its inert factors small, irrespective of the sizes of its other primes.

For fixed $J$ write $d(t)=\prod_{h\in J}D(t+h)$. The large primes on distinct translates are disjoint, so $d(t)$ is squarefree. For two independent rows $t,t'$ the probability that any of their translates share a prime above $Y$ is $O(1/Y)$ by summing the squares of the single-residue bounds $O(1/p+1/Z)$ up to $5Z$. Outside this exceptional event, $d(t)d(t')$ is a nonsquare whenever $d(t)>1$ and $d(t')>1$.

For any positive nonsquare $d\le(5Z)^{18}$ use the [quadratic cancellation estimate](path-characters.md#quadratic-cancellation) from [OpenAI, Corollary 1.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L85-L119). Explicitly, the quadratic character of the varying prime is nonprincipal by reciprocity. The prime sum under Dirichlet GRH gives
$$
       \left|\mathbb E_q\left(\frac d q\right)\right|
                \ll L^{-16}\log^2(2d L^{32})\log L
                \ll L^{-14}\log L .
$$
Expanding over two rows consequently gives
$$
     \mathbb E_q\left|\mathbb E_t\mathbf1_{d(t)>1}
                        \left(\frac{d(t)}q\right)\right|^2
                       \ll L^{-14}\log L .
$$
Thus for fixed $X,J$ the exceptional proportion at threshold $L^{-3}$ is $O(L^{-8}\log L)$. Use all the finitely many $J$ and a grid of mesh $\le Z/L^4$ and size $O(L^4)$ on $[Z,2Z]$. Both row averages vary by $O(L^{-4})$ from the nearest grid point because the sign and cutoff are fixed on this interval of heights. This gives (2) with the stated exceptional proportion. Fourier inversion on a fixed sign cube gives the total variation assertion. $\square$

## More shifts and other weights

For any fixed $k,A,B>0$ the proof gives error $O(L^{-A})$ simultaneously for all sets of at most $k$ integer shifts of modulus $\le L^B$ and a preassigned list of at most $L^B$ bounded row weights of modulus at most one, independent of $q$ and fixed as $X$ varies inside $[Z,2Z]$. The weights multiply both products in (2). Take a prime modulus in $[L^E,2L^E]$, $Y=L^{E+2}$, with $E>10(1+A+B)(k+2)$. The exceptional proportion is $O(L^{-2})$ or smaller. Indeed Rankin's estimate uses $s=1-1/(2(E+2))$, the second moment is $O(L^{2-E/2}\log L)$, and a mesh of $O(L^{A+1})$ points and all the tests cost $O_{k}(L^{A+1+B(k+1)})$ after Markov at threshold $L^{-A}$. If only the three original readings are needed, the construction (1) and formula (3) already apply without the other progressions.

The unproved estimate in (5) is a *joint* upper bound. Both comparisons separately have the fair sign law to precision $o(1/L)$ unconditionally. Their product is exactly the original three-site sign. A fair independent pair of signs has the same marginal estimates and makes both probabilities $1/4$. Thus the marginal estimates alone do not supply the required gap.
