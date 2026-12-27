# Absolute control of balanced band moments beyond order k

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

Use the notation of [the band test](band-survival.md#the-two-intervals) and [the mixed moments](band-mixed.md#absolute-variation-with-one-heavily-marked-site). Write $r=\sum r_i$.

**Theorem.** For $k=2$ or $k\ge4$, let $0\le r_i\le k$ and
$$
                      r\le k+\lfloor k/500\rfloor.
$$
For sufficiently small fixed $\delta>0$ depending on $k$,
$$
 \sum_{p\le Y,\ p\in I}|B_{\mathbf r}(p-)-B_{\mathbf r}(p)|
              \ll_k \exp(-c_k/\delta)+o_X(1),                       \tag{1}
$$
where $c_k>0$ is independent of $\delta$. For $k=3$ the same proof covers $r\le3$ except $(1,1,1)$.

[Checks of the exponents and reciprocal phases](check_band_differencing.py) accompany the proof. The new range includes $(167,167,167)$ with $k=500$. Its 501 prescribed primes have product above $X^{1.001}$ for sufficiently small $\delta$. The proof uses the small prime factors in the *modulus* after Cauchy removes the primality conditions on one variable. No prime distribution estimate is used in this part.

By [the earlier mixed estimate](band-mixed.md#absolute-variation-with-one-heavily-marked-site), it suffices to assume
$$
             k\le r\le1.002k,\qquad r_j+r_l\ge k/2,               \tag{2}
$$
where $i$ has the largest index and $j,l$ are the other sites. Consequently every $r_s<k$. The product of the three one-site moments already has total variation of the required size by [the one-site argument](band-survival.md#absolute-bounds-for-all-lower-moments). We prove (1) for the joint normalized moment alone in (2).

## The reciprocal sum

Expand $\prod_s\binom{R_s}{r_s}$ into assignments of distinct band primes. Write $a_0$ for their product at site $i$ and $b_0$ for their combined product at $j,l$. Work on dyads $a_0\asymp A$, $b_0\asymp B$. For each $b_0$ retain the assignment $\nu$ of its prime factors to the two sites. There are $O_k(1)$ assignments per integer. For $a_0$ the assignment is unique. For large $X$, assuming $\delta$ small,
$$
 A\ge X^{.33},\qquad X^{.49}\le B\le X^{.669},\qquad AB\ll X^{r/k}.       \tag{3}
$$
These follow from $r_i\ge r/3$, $k/2\le r_j+r_l\le 2r/3$ and the band endpoints.

Let $d\le X^{.00001}$ be squarefree and supported on inert primes through $Y$. Put $d_0=108d$. Fix any class of $t$ modulo $d_0$ and use its translate for $t-i$. Together with the assigned classes $t-i\equiv j-i$ or $l-i$ at primes of $b_0$, this gives a class $u_{b_0,\nu}$ modulo $d_0b_0$. Its residue at every prime of $b_0$ is nonzero. Write $e_m(x)=\exp(2\pi ix/m)$ and $e=e_1$. For $0<|h|\le X^{.0021}$ consider
$$
 \sum_{(a_0,b_0)=1,\,\nu}
     \alpha_{a_0}\beta_{b_0,\nu}
       e_{d_0 b_0}(h u_{b_0,\nu}\overline{a_0}),                   \tag{4}
$$
where weights are bounded by one, supported on the indicated dyads and assignments. The bar denotes the inverse. All $a_0,b_0$ are coprime to $d_0$. We prove a bound $O_k(AB X^{-\gamma_k})$ with
$$
 \gamma_k=.0026\quad(k\ge500),\qquad
 \gamma_k=1/(10^5 k)\quad(4\le k<500)
$$
in the second case restricting $|h|\le X^{1/(2k)}$. We treat $k=2$ separately below. At $k=3$ the only assignment in (2) is $(1,1,1)$, excluded from the statement.

Cauchy in $a_0$ costs a factor $O(A)$ in the square and allows the second moment to run over all integers of its dyad coprime to $d_0$. Expanding gives pairs of assignments with underlying integers $b_0,b'_0$. Pairs with $(b_0,b'_0)>X^{.06}$ number $O_k(B^2 X^{-.06})$ by summing the square of the multiple count. For every remaining pair the inner sum is
$$
      \sum_{x\in J,\ (x,Q)=1}e_Q(c\bar x),
      \qquad Q=d_0[b_0,b'_0]\le X^{1.34},                         \tag{5}
$$
on an interval of length at most $2A$. The coefficient $c$ is a unit at every band prime dividing just one of $b_0,b'_0$ and not dividing $h$. Indeed clearing denominators in the difference of (4) leaves exactly one nonzero term at such a prime. The product of these primes is at least
$$
          b_0 b'_0 / ((b_0,b'_0)^2 |h|) > X^{.84}
$$
for large $X$, by (3).

## Differencing the reciprocal phase

For clarity we give the elementary form of modulus differencing used here. Factor $Q=q_0q_1\cdots q_m$ into pairwise coprime integers. The integrand of (5), extended by zero at nonunits, is a product of functions $f_s$ of period $q_s$ and modulus at most one by CRT. Let $H$ be a positive integer such that $Hq_s\le A$ for $s\ge1$. For any interval $J$ of length at most $2A$ and any $q$-periodic $|f|\le1$, $|g|\le1$, we have
$$
 \left|A^{-1}\sum_{x\in J} f(x)g(x)\right|^2
 \ll H^{-1}+H^{-1}\sum_{h'=1}^H
       \left|A^{-1}\sum_{x\in J\cap(J-h'q)}g(x+h'q)\overline{g(x)}\right|
                                                                    \tag{6}
$$
if $Hq\le A$. To see this, average $H$ translates of the sum by multiples of $q$ with the interval indicator inside, pull out $f$, then use Cauchy over a set of length $O(A)$ and expand. Thus no boundary error proportional to $Hq/A$ is needed.

Apply (6) successively to the remaining periodic factors of periods $q_1,\ldots,q_m$, using Cauchy on each previous average. The $2^m$-th power of the modulus in (5) divided by $A^{2^m}$ is at most a constant depending on $m$ times
$$
 H^{-1}+\mathbb E_{1\le h_s\le H}
     \left| A^{-1}\sum_{x\in J_{\mathbf h}}
           \prod_{\epsilon\in\{0,1\}^m}
             \mathcal C^{|\epsilon|} f_0(x+\epsilon\cdot\mathbf v)\right|,       \tag{7}
$$
where $v_s=h_s q_s$, $\mathcal C$ denotes conjugation, and $J_{\mathbf h}$ is an interval of length at most $2A$. A global conjugation is immaterial.

Choose $q_0$ squarefree from the band primes of (5) at which $c$ is a unit. At a prime $q\mid q_0$ for which the $2^m$ shifts are distinct modulo $q$, every complete additive Fourier coefficient of the product in (7), with unnormalized summation, is $O_m(\sqrt q)$. Indeed its phase is a sum of reciprocals with distinct simple poles and nonzero residues, plus a linear term. The Weil bound for additive character sums of rational functions applies, since the simple poles exclude an Artin–Schreier difference. At all other primes use the trivial bound. For $E$ the product of these exceptional primes, CRT and completion of the interval yield
$$
       \ll_m C_m^{\omega(q_0)}(1+A/q_0)\sqrt{q_0 E}\log(2q_0)        \tag{8}
$$
for the unnormalized inner sum in (7). This follows by splitting off full periods and using the $O(q_0\log(2q_0))$ bound for the sum of the absolute unnormalized interval Fourier coefficients on the last period. Here $\omega(q_0)=O_k(1)$.

For $k\ge500$ choose $q_0$ by multiplying eligible primes until
$$
 X^{.52}\le q_0\le X^{.522}.
$$
Each band prime is at most $X^{.002}$. Put the remaining prime powers of $Q$ into three groups, each time using the currently smallest product. Each prime power is at most $X^{.002}$ including those in $d_0$. Each resulting group is at most $X^{.82/3+.002}\le X^{.276}$, by considering its size just before its last addition. Set $m=3$ and $H=\lfloor X^{.05}\rfloor$, so (6) applies by (3).

If $E\ge X^{.043}$ then some divisor $e$ of $q_0$ between $X^{.043}$ and $X^{.045}$ consists entirely of exceptional primes. For each prime $q\mid e$ one of the at most 28 pairs of shifts must coincide modulo $q$. Each equality is a nontrivial linear congruence in the three $h_s$, as every $q_s$ is a unit there. It admits $q^2$ triples modulo $q$. By CRT at most $28^{\omega(e)}e^2$ triples modulo $e$ qualify. Since $e\le H$, the fraction of such triples in our box is $O_k(1/e)$. Summing over the $O_k(1)$ divisors costs $O_k(X^{-.043})$ in (7). Otherwise (8) divided by $A$ costs at most
$$
       O_k\big((X^{(.522+.043)/2-.33}+X^{(.043-.52)/2})\log X\big)
                        \ll_k X^{-.043}.
$$
Taking the eighth root in (7) and the square root from Cauchy gives the saving $.043/16>.0026$ in (4).

For $4\le k<500$ take a single eligible prime as $q_0$, with $q_0\ge X^{.99/k}$. The remaining prime powers are $\le X^{.25}$. Group them consecutively up to $X^{.26}$, ending a group as soon as the next prime power would exceed this limit. The product of consecutive groups exceeds $X^{.26}$, so $m\le11$ since $Q\le X^{1.34}$. Use $H=\lfloor X^{1/(10k)}\rfloor$. Each collision modulo $q_0$ determines one $h_s$ given the others, as $H<q_0$. The exceptional proportion is $O_k(1/H)$. Otherwise (8) divided by $A$ is $O_k(\log X/\sqrt{q_0})$ since $q_0<A$. The saving after both roots is at least $1/(10k\cdot 2^{12})>1/(10^5k)$.

## The two band primes at k = 2

The remaining assignment is $(1,1,0)$ up to permutation. Denote the other marked site by $j$ and write $s=j-i$. The class $u_{b_0,\nu}$ is $s+b_0 w$ with $w\bmod d_0$ determined by $b_0\bmod d_0$. Split both variables into classes modulo $d_0$. Then the part $e_{d_0}(h w\overline{a_0})$ is constant. Use [Bettin and Chandee, Theorem 1](https://arxiv.org/pdf/1502.00769#page=2) on the remaining phase
$$
                      e_{d_0 b_0}(h s\overline{a_0}).
$$
Take their first variable equal to one, their two lengths comparable to $A$ and $d_0 B$, with the second sequence supported on multiples of $d_0$. The two norms cost $O(\sqrt{AB})$ together. Since both lengths are between $X^{.499}$ and $X^{.501}$ and $|hs|\ll X^{.0021}$, the other factor in their bound is
$$
  \ll X^{.0001}\big(X^{1.002\cdot 7/20+.501/4}
             +X^{1.002\cdot 3/8+.501/8}\big)\ll X^{.477}.
$$
Here one can fix a sufficiently small positive exponent in the theorem. Even after $d_0^2$ classes this proves (4) with $\gamma_2=.01$.

## Back to the three sieves

Put $\theta_k=.002$ for $k\ge500$, zero otherwise. Fix
$$
     0<\tau<\min(10^{-6},(\gamma_k-\theta_k)/100),\qquad
     0<\delta<\tau/10
$$
with the preceding smallness requirements. For squarefree $d\le X^{2\tau}$ supported on the small inert primes and any specified residue $w\bmod d$, we claim
$$
 \sum_{t\equiv w\bmod d}\prod_s\binom{R_s}{r_s}
   =\frac Dd\,\mathcal M_{\mathbf r}
                   +O_k(X^{1-\tau}/d+1+X^{1-20\tau}),               \tag{9}
$$
where the sum also uses the original interval and progression, and
$$
 \mathcal M_{\mathbf r}=\sum_{a_0,b_0,\nu,\ (a_0,b_0)=1}\frac1{a_0 b_0}
                     \ll_k1
$$
runs over all the band assignments, without dyadic restriction. The bound follows by the reciprocal prime sum. Importantly this same finite sum works at every modulus.

Replace the sharp interval by $W(t/X)$, a smooth cutoff with support enlarged by $X^{-\tau}$ at each end, with $j$-th derivative $O_j(X^{j\tau})$. Take the convolution of the interval indicator with a smooth probability density on that scale. The difference costs $O_k(X^{1-\tau}/d+1)$ by counting residues, since the binomial weights are bounded on the enlarged interval. The integral of $W$ is one. For each assignment set $t=i+a_0 x$. The condition on $x$ is precisely $x\equiv u_{b_0,\nu}\bar a_0\bmod d_0 b_0$. Poisson summation gives
$$
 \frac{X}{a_0d_0 b_0}\sum_{h\in\mathbb Z}
      \widehat W\!\left(\frac{hX}{a_0d_0 b_0}\right)
      e\!\left(\frac{hi}{a_0d_0b_0}\right)
      e_{d_0 b_0}(h u_{b_0,\nu}\overline{a_0}).
$$
The zero frequency gives the main term in (9). On dyads (3) retain $0<|h|\le 10X^{2\tau} A d_0 B/X$. The sum of all discarded terms costs $O_k(X^{-10})$ by repeated integration by parts with order sufficiently large depending on $\tau$. In particular the retained frequencies are $\le X^{\theta_k+5\tau}$, within the bound used in (4). After removing the common size factor $X/(A d_0 B)$, the smooth multiplier on the two rescaled dyads and its first partial and mixed derivatives are $O(X^{4\tau})$. Indeed the Fourier argument is $O(X^{2\tau})$ and the first two derivatives of $\widehat W$ are bounded by its compactly supported defining integral. Double partial summation and (4), valid on all subrectangles by restricting the two weights, bound the nonzero frequencies on each dyad by
$$
      \ll_k X^{2\tau}\frac{A d_0 B}X\,
               \frac{X}{A d_0 B}\,X^{4\tau} AB X^{-\gamma_k}
         \ll_k X^{1+\theta_k+6\tau-\gamma_k}.
$$
There are $O_k((\log X)^2)$ dyads. This proves (9).

Finally at $p\le Y$ apply upper and lower fundamental-lemma sieves at the inert primes below $p$, with three excluded roots, at level $X^\tau$. Use (9) on each sieve term $d=e$, and also $d=pe$ when prescribing one new hit at $p$. The root assignments cost $3^{\omega(e)}$ per sieve index. The main terms summed over the sieve are respectively
$$
 D\mathcal M_{\mathbf r}V(p-)\,(1+O_k(\epsilon_p)),\qquad
 \frac3p D\mathcal M_{\mathbf r}V(p-)\,(1+O_k(\epsilon_p)),
 \qquad \epsilon_p=\exp(-c'_k L/\log p).
$$
The second count includes all three choices at $p$. The relative errors use the dimension-one fundamental lemma as in [the lower moments](band-survival.md#absolute-bounds-for-all-lower-moments), with $c'_k>0$ allowed to depend on the chosen $\tau$. In absolute value the accumulated errors from (9) at each $p$ are $O_k(X^{1-\tau+o(1)}+X^{1-19\tau+o(1)})$, by the ordinary and reciprocal divisor sums. Even summed over all $p\le X^\delta$ these save a power of $X$.

Subtract the second count from the first to obtain the numerator after the sieve step. As $V(p)=(1-3/p)V(p-)$, the main terms cancel on taking the normalized difference. The relative error in the first count is multiplied by $O(1/p)$ in this difference, so the sum of absolute differences is
$$
     \ll_k\sum_{p\le Y}\epsilon_p/p+o_X(1)
     \ll_k\exp(-c_k/\delta)+o_X(1),
$$
by grouping $\log p$ in successive halves of $\delta L$. This proves (1). ∎

For $k\ge4$ or $k=2$ one may thus impose $r>k+\lfloor k/500\rfloor$ in both of [the remaining ranges](band-mixed.md#the-two-remaining-ranges-under-failure). In the interpolation step of [the common count](band-survival.md#extracting-the-top-coefficient-from-small-perturbations), the Taylor cutoff can likewise be raised from $k$ to $k+\lfloor k/500\rfloor+1$, using $2k-\lfloor k/500\rfloor$ distinct nodes with the corresponding interpolation coefficients. This also uses the initial distribution at fixed cutoff in that argument. The remaining signed moments up to $3k$ still include the top coefficient, so these estimates do not prove the strict lower bound.
