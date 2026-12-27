# The three inert parts near zero and the two marginal scores

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The affine comparison](affine-tails.md) · [The exact sufficient test and its constants](tail-marginals.md) · [Earlier simultaneous bound on the inert parts](full-inert-parts.md) · [Finite checks](check_relaxed_marginals.py)

Take $t$ uniform on $X<t\le2X$, $t\equiv3\bmod108$. Write $n_i=(t-i)/(3-i)$, $L=\log X$, $\alpha=1/3$, and
$$
 D(n)=\prod_{p\in I}p^{v_p(n)},\qquad
 D_Y(n)=\prod_{p\in I,\ p\le Y}p^{v_p(n)} .
$$
Here $I,S,T$ are the inert, split and transposition primes outside six. Optionally impose avoidance of $I$ through a fixed $W\ge1$ on all three sites. Its limiting probability is
$w_W=\prod_{p\in I,\,p\le W}(1-3/p)$. All probabilities and means below are conditional on these optional tests. Take $W=1$ for the unrestricted progression.

**Theorem 1.** The three variables $\log D(n_i)/L$ converge jointly to independent $\operatorname{Beta}(1/3,2/3)$ variables. In particular
$$
 \lim_{X\to\infty}\Pr\left(\prod_i D(n_i)\le X^h\right)
       =\frac{h}{\Gamma(2/3)^3}\big(1+O(h)\big)
              \qquad(0<h<1/2).                                      \tag{1}
$$
The limit is independent of the fixed $W$.

Use the quantities $y,\beta,w,Y=X^y,P,\Psi,F,r$ in any row of [the marginal test](tail-marginals.md#the-three-cutoffs). Keep the exact size and sign tests at zero and impose
$$
 \begin{split}
  X^{1-2\beta}\le P(n_0)\le X^w,\qquad \chi(P(n_0))=-1,\\
  \mathcal R=D(n_0)D_Y(n_1)D_Y(n_2)\le X^h .
 \end{split}                                                       \tag{2}
$$
Denote this event by $\mathcal D_h$ and the mean of $(F(n_1)+F(n_2))/2$ there by $M_{X,h}$. At $h=0$ these are exactly $\mathcal D$ and $M_X$ of that test. In fact the size and sign conditions force the remaining factor $n_0/P(n_0)$ to be a prime in $T$, without requiring $P(n_0)$ clean. Thus $D(n_0)=D(P(n_0))$. All prime powers and both score formulas stay unchanged in (2).

**Theorem 2.** Put
$$
 A=\frac12\int_{1-w}^{2\beta}(1-v)^{-1/3}\frac{dv}{v},
 \qquad G=1+J_y/3+J_{yy}/18
$$
with $J$ as in [the test](tail-marginals.md#the-cost-of-an-incorrect-sign-prediction). Then
$$
 \begin{split}
  \lim_{h\downarrow0}\lim_{X\to\infty}
       \frac{\Pr(\mathcal D_h)}{h}
      &=\frac{A G^2}{\Gamma(2/3)^3},\\
  \liminf_{h\downarrow0}\liminf_{X\to\infty} M_{X,h} &>r .
 \end{split}                                                       \tag{3}
$$
In particular the strict score margin holds when the **product** of the three offending parts is allowed any sufficiently small fixed positive exponent. The estimates have $X\to\infty$ first. They leave open the value at the atom $\mathcal R=1$.

## A full inert part with prescribed large primes

First consider a single integer $n$ uniform in a fixed positive dyadic interval scaled by $X$, in a fixed unit class of a modulus supported on $2,3$. Write $V=\log D(n)/L$. For primes above $X^\eta$ at fixed $\eta>0$, repeated factors have vanishing probability by summing over squares. An ordered tuple of distinct primes of specified labels $\sigma_j\in\{I,S,T\}$ contributes limiting factorial measure
$$
    \mathbf1_{\sum x_j<1}\prod_j d_{\sigma_j}\frac{dx_j}{x_j},
 \qquad x_j=\frac{\log p_j}L>\eta,\qquad
 (d_I,d_S,d_T)=(1/3,1/6,1/2).                                    \tag{4}
$$
Indeed restrict first to $\sum x_j<1-\xi$. The common divisor specifies one class and the total rounding error is $O(X^{1-\xi})$ before normalization, up to a fixed factorial for ordering. Apply the fixed-field prime theorem by partial summation. The boundary strip costs $O_\eta(\xi)+o(1)$ for a fixed tuple length, since a divisor $d\ll X$ costs $O(1/d)$ in probability and the limiting reciprocal measure has bounded density on this box.

The part of $V$ coming from primes through $X^\eta$ has first moment $O(\eta)+o(1)$ by summing $\log p/(p^a L)$ over prime powers. This estimate holds also on each normalized site under the optional fixed tests by division by their positive density. All normalized log masses are bounded. For the $m$th moment on a single integer group equal primes in the expansion, apply (4) and let $\eta\downarrow0$. For $m\ge1$ this gives
$$
 \begin{aligned}
 \lim_{X\to\infty}\mathbb E V^m
 &=\sum_{j=1}^m\frac{\alpha^j}{j!}
   \sum_{\substack{r_1+\cdots+r_j=m\\r_i\ge1}}
   \frac{m!}{\prod_i r_i!}
   \int_{\sum x_i<1,\ x_i>0}\prod_i x_i^{r_i-1}\,d\mathbf x\\
 &= [z^m]\exp\left(\alpha\sum_{r\ge1}\frac{z^r}{r}\right)
  = [z^m]\,(1-z)^{-\alpha}.
 \end{aligned}
$$
These are the moments of $\operatorname{Beta}(\alpha,1-\alpha)$, and compact support determines the law.

We will use a joint version of (4). Upon prescribing those prime occurrences, put $s$ equal to the remaining normalized log inert mass, subtracting the $x_j$ of the prescribed inert primes from $V$. The limiting measure is
$$
 \frac{s^{\alpha-1}}{\Gamma(\alpha)\Gamma(1-\alpha)}
    \mathbf1_{0<s<1-\sum x_j}
    (1-s-\textstyle\sum x_j)^{-\alpha}\,ds
    \prod_j d_{\sigma_j}\frac{dx_j}{x_j}.                          \tag{5}
$$
For $\sum x_j<1-\xi$ the cofactor is uniform in one of finitely many unit classes at scale $X/\prod p_j\gg X^\xi$. Apply the one-variable law just proved with the cofactor's own log scale. The convergence is uniform above this lower cutoff in all the classes, and the rescaling multiplies that beta variable by $1-\sum x_j$. This proves (5) against continuous tests by uniform approximation. The boundary strip is controlled as for (4). The empty tuple is allowed.

## Passing to several forms

Apply [the affine comparison, (2)](affine-tails.md) on writing $t=108m+3$. The three normalized forms are $36m+1,54m+1,108m+1$. A bounded change of the interval endpoints costs $o(1)$. Fixed scale factors in $X^\eta$ cause no problem since one can apply the comparison at exponent $\eta/2$ and read the desired cutoff from its output. The optional conditions are a fixed periodic multiplier. At each site bounded tests of the large prime lists, including their masses truncated through $X^\eta$ from below, thus have asymptotically independent averages, with the single-integer distributions.

For each fixed lower threshold on the prescribed occurrences their number is bounded. The same argument first with an even smaller cutoff $X^\eta$, then using the small-mass bound above and sending $\eta$ to zero, proves convergence to the product of (5) across the three forms. More explicitly one may first test products of bounded continuous functions of the individual masses and lists, with a sum over ordered distinct prescribed occurrences on each list. Uniform approximation by sums of such products handles joint continuous tests on the compact boxes. Conditions cutting out boundaries of limiting measure zero follow by approximation. This gives the first assertion of Theorem 1. For $s_0+s_1+s_2\le h$ replace each $(1-s_i)^{-\alpha}$ by $1+O(h)$. Use
$$
 \int_{\substack{s_i>0\\\sum_i s_i\le h}}
             \prod_i s_i^{\alpha-1}\,d\mathbf s
       =\frac{\Gamma(\alpha)^3}{\Gamma(1+3\alpha)}h^{3\alpha}.
                                                                    \tag{6}
$$
Since $3\alpha=1$, this proves (1).

## Computing the means on the relaxed event

For $z>1/3$ and $j=0,1,2$ define
$$
 I_j(z,s)=
   \int_{\substack{x_i>z\\ \sum_{i=1}^j x_i<1-s}}
        (1-s-\textstyle\sum_i x_i)^{-\alpha}\prod_{i=1}^j\frac{dx_i}{x_i},
 \qquad I_0(z,s)=(1-s)^{-\alpha}.
$$
Thus $I_1(z,0)=J_z$ and $I_2(z,0)=J_{zz}$. All are continuous at zero, for instance by scaling $x_i$ by $1-s$ and applying dominated convergence. Factor $s^{\alpha-1}ds/(\Gamma(\alpha)\Gamma(1-\alpha))$ out of each marginal below.

At site zero the prime left after division by $P(n_0)$ is unique. It exceeds $X^\beta$, since $P$ contains the full part through that cutoff, and the size test makes the quotient greater than one and less than $X^{2\beta}$. Its sign is negative by $\chi(n_0)=1$. Conversely a prime of type $T$ with cofactor in the indicated range gives the required full part since $w\le\beta$. With $s=\log D(n_0)/L$ the remaining factor in (5) is therefore
$$
             A(s)=\frac12\int_{1-w}^{2\beta}
                  (1-s-v)^{-\alpha}\frac{dv}{v}
                        \quad(0\le s<1-2\beta).
$$
The fixed multiples in the height change the boundaries by $O(1/L)$, negligible by (4).

At either neighbor write $s=\log D_Y(n_i)/L$. For $0\le s\le h<y$ prescribe all inert primes above $Y$ and remove them. Since $s<y$ no further inert prime above $Y$ can remain in the mass in (5). There are at most two prescribed primes, so the remaining density factor is
$$
                    G(s)=\sum_{j=0}^2\frac{\alpha^j}{j!} I_j(y,s).
$$
Consequently the limiting probability of (2) is the integral on the simplex of (6) with additional factor
$$
   \frac{A(s_0)G(s_1)G(s_2)}{(\Gamma(\alpha)\Gamma(1-\alpha))^3}.
$$
Continuity gives the first limit in (3).

For a score lower bound set $v=y$ in A and $v=\beta$ in B and C. At the scored neighbor use no inert prime above $Y$, no split prime above $X^v$, and at most one transposition above $X^\beta$. Then $\Psi=1$ and $n_i/P(n_i)$ is either one or a single transposition prime. In the latter case $\chi(P(n_i))=-1$. In both cases $F(n_i)\ge1$, and $F$ is always nonnegative. The corresponding lower density factor is
$$
 N(s)=I_0(y,s)-\frac16 I_1(v,s)+\frac1{72}I_2(v,s)
                           -\frac18 I_2(\beta,s).
$$
Indeed use (5) with **full** inert mass $s<y$, include and exclude the split primes through order two, then subtract the transposition pair without restrictions on the split primes. This gives a signed lower bound for the integral, using (5) for each term. The other two marginals stay unchanged.

Now (6) and continuity give $\liminf_{h\downarrow0}\liminf_{X\to\infty} M_{X,h}\ge N(0)/G(0)$. The [single-integer calibration](tail-marginals.md#calibration-using-a-single-integer) and its [rational check](check_tail_marginals.py) give $N(0)/G(0)>r$. Theorem 2 follows. ∎

## What remains at the atom

For each fixed $h>0$ sufficiently small, the proportion of (2) contributed by $\mathcal R=1$ is of order $1/(hL)$ as $X\to\infty$, by (3) and [the exact population bounds](tail-marginals.md#a-certified-prime-at-the-first-site). This proportion goes to zero. Neither joint weak convergence nor the positive limit in (3) controls the score on that subset. In particular replacing the two limits by $h<\log 2/L$ would require a new estimate. At that cutoff (2) already forces $\mathcal R=1$.
