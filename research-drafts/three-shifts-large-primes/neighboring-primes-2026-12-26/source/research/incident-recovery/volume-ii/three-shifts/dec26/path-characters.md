# One quadratic character on every reading of a growing path

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [The alternating paths and their signed moment](free-paths.md#the-moment) · [Opposite twists on a single row](row-projection.md) · [Checks](check_path_characters.py)

There is a cancellation estimate for the growing moment with a quadratic twist. It isolates the term still needed for the three-shift problem. Take a single prime $q$ near $\exp(\sqrt{\log X})$. For almost every such $q$, the signs $(p/q)$ on the individual primes $p>Z$ at **all the tested sites together** behave as independent fair signs, even given the counts and types of those prime factors. One may fix a bounded weight of the actual path before choosing $q$. All the sites use the same character.

In particular, put a sign $(p/q)$ at each inert prime in the moment. The total contribution of terms with even one inert prime left after expanding the centerings is exponentially small in $\sqrt{\log X}$ for almost every $q$. The remaining term is exactly the original signed moment at zero. The estimate holds for the full path law and the law with the [deletions](free-paths.md#which-changes-can-repeat-a-prime). We can even make a **single choice of a completely multiplicative sign for all sufficiently large heights**, using one small quadratic character per interval of prime sizes.

## The joint sign law

Use the population $\mathcal P$, the single range (5) and the path of the [first theorem](free-paths.md#the-moment), with $s=\lfloor L^{1/4}\rfloor$, $L=\log X$ and $1\le r\le s$. The population has size $\asymp X/L$ regardless of whether the triple lower bound holds, by [the one-row input](free-paths.md#the-one-row-input). Let $Z=X^\zeta$ as there. The readings are the two $n_A$ at the ends and all $2r$ values of $n_C$.

Allow any of the $C$ readings to use an independent uniform row in the same exact small profile $\mathbf m$ as its path row, conditionally independently for each such reading. A fixed coarsening of the profile is also permitted. These draws will account for the means in [formula (2)](free-paths.md#the-moment). The choice of which readings to replace may be fixed or randomized independently of the path.

List the primes above $Z$ in each reading in increasing order, with multiplicity. Let $T$ record the lengths of all these lists and the types $I,S,T_{\rm tr}$ (inert, split, transposition) at all their entries. One can include any further records with at most $\exp(O(s))$ possibilities. Let $w$ be any complex weight of modulus at most one on the entire experiment, fixed before the character is chosen. In particular it may include the indicator of the retained paths. Use *unnormalized* weights throughout.

Set $P=\exp(s^2)$ and take $q$ uniformly from the primes in $[P,2P]$. We have $2P<Z$ for large $X$. Write $\chi_q(p)=(p/q)$ and let $\boldsymbol\chi_q$ be the vector of these signs on the lists. For the realized record $T$, write $k(T)$ for the total list length, at most $(2r+2)\lceil 2/\zeta\rceil$. The distance below is the sum of absolute masses, with no factor of $1/2$.

**Theorem 1.** For all but a proportion $\le e^{-s^2/10}$ of the primes $q$,
$$
 \sum_{t}\ \sum_{\epsilon\in\{\pm1\}^{k(t)}}
 \left|\mathbb E[w\,\mathbf1_{T=t}\mathbf1_{\boldsymbol\chi_q=\epsilon}]
                 -2^{-k(t)}\mathbb E[w\,\mathbf1_{T=t}]\right|
                                   \le e^{-s^2/10}.                  \tag{1}
$$
Here $t$ runs over records. The same good primes work for any preassigned $\exp(O(s))$ choices of lengths, weights and experiments, after discarding a proportion still at most $e^{-s^2/10}$. The weight and the records may use the prime names. The bound on the number of possible records matters. Reporting the actual names would determine the signs once $q$ is known.

### Removing overlaps

For any fixed $D>0$, except on probability $O_D(e^{-D s^2})$, all the listed prime occurrences are distinct. The same holds for two independent copies put together.

First consider a path without the additional draws. A square of a prime above $Z$ at a specified reading costs $O(L/Z)$ by counting multiples of prime squares, since the path is stationary. At each step use [the conditional residue estimate (9)](free-paths.md#which-changes-can-repeat-a-prime) with $T_0=\exp((D+2)s^2)$, discarding the small fibers at cost $O(L^2/T_0)$ per step. This estimate needs only the fiber count. For a prime $p>Z$ already encountered, a new nonpivot hit costs
$$
             O\big(T_0(Z^{-1}+X^{-a})\big).
$$
There are $O_\zeta(s)$ such primes at each step, and $aL\gg L^{3/4}$. Any persistence at the pivot ends at the next change of pivot. No tested pair uses a pivot across its step. The first row of an independent path hits a specified prime $p>Z$ with probability $O(L/p+L/X)$ by counting multiples. The same successive estimate therefore works for two paths.

For the extra draws, call an exact profile of product $d=\prod m_i$ small in population if its number of rows is below $X^{1-\eta}/d$, where $0<\eta<\min(\zeta,1-\kappa)/3$. The probability of such profiles on the original population is $O(X^{-\eta}L^4)$, since the sum of $1/d$ over profiles with $d\le X^\kappa$ is at most $(1+\log X)^3$. Outside this set, a conditional row has a specified hit $p>Z$ at a given site with probability
$$
                  \ll X^\eta(1/p+X^{\kappa-1}).
$$
Indeed the profile divisibilities fix a class modulo $d$ and $p$ is coprime to it. To draw given a coarsening, first draw the exact profile according to its conditional law. Unconditionally each extra row is uniform on $\mathcal P$, so small profiles and squares have the same cost for these rows as before. After fixing both paths expose the extra rows successively, checking against every prime already exposed. This proves the assertion. No conditioning on passing a path deletion is needed.

### Quadratic cancellation

For any nonsquare positive integer $d$ with $\log d=O_\zeta(sL)$ made of primes above $Z$,
$$
                  \left|\mathbb E_q\left(\frac d q\right)\right|
                     \ll P^{-1/2}\log^2(2dP)\log P
                     =\exp((-1/2+o(1))s^2).                       \tag{2}
$$
Indeed the symbol on odd primes in the interval is a nonprincipal quadratic Dirichlet character of conductor at most $4d$, by quadratic reciprocity. Apply the prime number theorem under Dirichlet GRH from [OpenAI, *The extended Riemann hypothesis for Dedekind zeta functions*, Corollary 1.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L85-L119). The usual explicit formula bound for the sum against $\Lambda$ through $y$ is $O(\sqrt y\log^2(2dy))$. Removing powers and partial summation suffice.

For a record $t$ and any nonempty set $U$ of its positions, let
$$
              B_{t,U}(q)=\mathbb E[w\,\mathbf1_{T=t}
                                         \prod_{j\in U}\chi_q(p_j)] .
$$
Expand $\mathbb E_q |B_{t,U}|^2$ using two independent experiments. Off the overlap exception the product of all selected primes in the two copies is a nonsquare. Its logarithm is $O_\zeta(sL)$ by the size of the readings. Thus (2) gives
$$
                    \mathbb E_q |B_{t,U}(q)|^2
                                   \le e^{(-1/2+o(1))s^2}.
$$
The square of the left side of (1) has the same upper bound in expectation. Indeed Fourier inversion on the sign cube bounds that left side by $\sum_{t,U\ne\varnothing}|B_{t,U}|$, with only $\exp(O_\zeta(s))$ terms. Markov and a union bound prove Theorem 1. $\square$

## The signed moment with a common twist

For a completely multiplicative sign $\xi$, write
$$
 D(n)=\prod_{p\in I}p^{v_p(n)},\qquad
 U_{\xi,z}(n)=\xi(D(n))z^{\Omega_I(n)},\qquad |z|\le1 .
$$
In [the path formulas (2) and (3)](free-paths.md#the-moment) replace each $z^{D_i(t)}$ by $U_{\xi,z}(n_i(t))$, **including inside the profile means**. Denote the result by $M_r(\xi,z)$ and keep $M_r(0)$ for the original value at zero. In this notation $\chi_q$ may be assigned value one at $q$, which is below the sieve. The path law itself is unchanged.

**Corollary.** For all but a proportion $\le e^{-s^2/10}$ of $q$ as in Theorem 1, simultaneously for $1\le r\le s$,
$$
                   \sup_{|z|\le1}|M_r(\chi_q,z)-M_r(0)|
                                  \le e^{-s^2/10}.                  \tag{3}
$$
This holds both for full and retained moments. The common sign can also be multiplied by any fixed completely multiplicative phase on the inert parts.

**Proof.** Expand every centered reading by tossing a fair coin. A head uses the actual reading and a tail uses an additional draw with a minus sign. The factor $1/2$ in each centering gives exactly this expectation. The two end readings do not need coins. Apply (1), including the coin outcomes in the record and any additional phases in $w$. For independent fair signs, a product with a selected inert occurrence has mean zero, even with the prescribed powers of $z,\bar z$. With no inert occurrence it gives exactly the integrand at zero. This proves (3) with no loss for the supremum. $\square$

## A fixed multiplicative sign at every height

Here we take the full path moment with the exact profile centering (2). The fields of signs need not be chosen anew as the height changes.

**Theorem 2.** There is a completely multiplicative function $\xi$ with values in $\{-1,1\}$ and an absolute $c>0$ such that for every sufficiently large real $X$,
$$
      \max_{1\le r\le s}\ \sup_{|z|\le1}
              |M_r(\xi,z)-M_r(0)|\le \exp(-c\sqrt{\zeta L}).        \tag{4}
$$
On each block $e^{2^j}<p\le e^{2^{j+1}}$ of sufficiently large inert primes use
$$
             \xi(p)=(p/q_j),\qquad
      e^{2^{j/2}}\le q_j\le 2e^{2^{j/2}},\qquad q_j\ \text{prime}.
$$
Set $\xi=1$ at all other primes. Independent uniform choices of the $q_j$ in these ranges work almost surely, with the starting height allowed to depend on the choices.

**Proof.** In the coin expansion above, partition the nonempty terms by the last block $j$ with an inert occurrence. Fix all earlier signs. The block-$j$ contribution uses only these and the new $q_j$. Its possible heights satisfy
$$
                  2^j-\log 2\le L\le 2^{j+1}/\zeta.
$$
At a fixed such height and length the same two-copy proof, now taking the product over just the nonempty last block, bounds the expected square of the supremum in $z$ of this contribution by
$$
                         \exp((-1/2+o(1))2^{j/2}).                  \tag{5}
$$
One can take the supremum by grouping terms by the two powers of $z,\bar z$ before applying Cauchy, at cost $O_\zeta((1+s)^4)$. The logarithm of the tested integer is still $O_\zeta(sL)$, and the exceptional probability for overlaps has an arbitrary constant in its exponent. All bounds are uniform in the earlier signs.

We detail the discretization in $X$ because the characters will be fixed. On each dyadic interval $Y\le X\le 2Y$ of the indicated heights, split further where $s$ changes and fix $r\le s$. The total variation in $X$, in the sum-of-absolute-masses norm, of the probability law of the coin experiment **including the actual integers at every draw** is $(\log Y)^{O(1)}$. This assertion concerns the full law, before testing any signs.

To see it, first take the uniform row and its uniformly chosen departing factor at either pivot. For a fixed row all changes in membership or in its list of divisors occur at a window boundary, a change of profile, a crossing of the bound on $\prod m_i$, or a divisor entering or leaving the band. There are $O(\log Y+\sum_i\tau(n_i))$ such changes for this row, since the profile changes only when the increasing cutoff passes a prime divisor and between changes the product bound is monotone. Summed over the possible rows this is $O(Y\log Y)$ by the divisor sum. Count a boundary value separately if needed. Each change costs a bounded amount in the unnormalized row law with the departing factor, since that law has mass one per eligible row. Normalization costs $O(\log Y/Y)$ by the population lower bound. The law of a uniform row tagged by its profile has the same estimate.

For completeness, if a probability law $\mu(x,h)$ is followed by another independent draw of $x'$ conditional on $h$, the new joint law changes by at most $3\|\mu-\nu\|_1$ when $\mu$ is replaced by $\nu$. Change the first law and then its conditional kernel. The second cost is at most $2\|\mu-\nu\|_1$ by adding and subtracting the marginal times the other conditional distribution. Empty cells can use arbitrary probability kernels. Applying this first with the cofactor tag and then separately with the profile tag proves the variation bound for each one-step joint law, including additional draws. For a whole path telescope the conditional kernels in temporal order, using the first law on the past. At every step the parent row is uniform by stationarity. Hence the variation cost is at most the variation of the initial law plus twice the sum of the one-step joint variations. The number of steps and coins is $O(s)$, proving the assertion.

Put $H=2^{j/2}$. Along the heights in question take a net in total variation of mesh $e^{-H/16}$, separately for each length and each interval with fixed $s$. There are only $O_\zeta(2^j)$ dyadic intervals, so all nets together have size at most $\exp((1/16+o(1))H)$. This follows by taking a new representative whenever the accumulated variation crosses the mesh, including both sides of larger jumps. The last-block test on the recorded integers has modulus at most one and has no further dependence on $X$. Apply (5) and Markov at threshold $e^{-H/16}$ on the net. Except with probability $\le e^{-H/4}$ for all large $j$, the contribution is bounded everywhere by $2e^{-H/16}$. This bound holds conditional on every earlier choice. The exceptional probabilities are summable, and Borel–Cantelli applies. Summing over the bounded number, depending on $\zeta$, of possible last blocks at any height gives (4). $\square$

In particular the bound $|M_s(\xi,1)|^{1/(2s)}=o(1)$ for one such fixed sign would give the strict lower bound. Conversely, under failure even this full moment at one fixed sign has $2s$-th root bounded below. The error in (4) is negligible on that scale. What remains in the quadratic comparison is the signed contribution where **every selected entry** in the expansion is clean. This argument does not bound that contribution.
