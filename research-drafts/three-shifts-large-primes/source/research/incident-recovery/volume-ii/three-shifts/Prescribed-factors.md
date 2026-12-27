# Clean pairs with prescribed factors and the determinant after squaring

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Four tests](Four-tests.md) · [Thread](../README.md) · [Pair sieve](../Three-Consecutive-Cubic-Norms.tex#L6836)

There is a positive result for sharing **proper factors** of the three shifted integers. One can prescribe small products of allowed primes on all three sites, even in separate intervals with bounded prime reciprocal sums, and retain a fully clean pair and a third sieve. The estimate allows arbitrary selections of the tuples of products. We use it to produce the exact determinant equation with many different large obstructing primes at a common cofactor if the clean triple is missing. Retaining one *fixed* large obstruction through the Cauchy step has a different effect. It forces the two marks to be identical.

## A lower bound with three prescribed divisors

Take $X<t\le 2X$, $t\equiv3\pmod{108}$, and put
$$
 L=\log X,\qquad g_i=3-i,\qquad n_i=(t-i)/g_i,\qquad Q_i=108/g_i,
 \qquad i=0,1,2.
$$
Let $\mathcal P$ consist of the primes $p>3$ where $2$ is a noncube. Write $w=X^{1/4}$ and $z=X^{1/32}$. A clean integer has no divisor in $\mathcal P$. Fix a pair of sites to be clean and require the third to be free of divisors in $\mathcal P$ through $z$. Denote this event by $E$. Use
$$
 H=\frac{X}{108}
 \prod_{p\le z,\ p\in\mathcal P}(1-3/p)
 \prod_{z<p\le w,\ p\in\mathcal P}(1-2/p)
 \asymp X/L.
$$

**Theorem.** Take $\delta=1/500$. Take tuples $\mathbf d=(d_0,d_1,d_2)$ of pairwise coprime squarefree positive integers, with
$$
 D=d_0d_1d_2\le X^\delta,\qquad
 p\mid D\ \Longrightarrow\ p\notin\mathcal P,\quad p>\exp(L^{1/10}).
$$
The two prime conditions here apply to every $p\mid D$. Write $N(\mathbf d)$ for the number of $t$ satisfying $E$ and all three divisibilities $d_i\mid n_i$. Then for every fixed $A>0$
$$
 \sum_{\mathbf d}\left(\frac{.01 H}{D}-N(\mathbf d)\right)_+
 \ll_A X L^{-A}.
 \tag{1}
$$

For example, the exceptional tuples with $N(\mathbf d)<.005H/D$ have total reciprocal weight $O_A(L^{-A})$ for every fixed $A$. There is no requirement that the mean number of available tuples per integer tend to infinity. This differs from the [concentration estimate for lifted classes](../Three-Consecutive-Cubic-Norms.tex#L2411), which allows much larger moduli and arbitrary bounded tests.

### Proof

Take any weights $0\le v_{\mathbf d}\le1$ and write $P=\sum v_{\mathbf d}/D$. We prove a lower bound $.01HP-O_A(XL^{-A})$ on the weighted count. Selecting precisely the tuples with positive deficit then proves (1). Use a separate fixed endpoint parameter $0<\eta<1/40$.

First sieve both designated sites through $w$ and the third through $z$. At each tuple one begins on a single progression of modulus $108D$. Every sieve prime is prime to this modulus. Apply the lower linear sieve with level $X^{1-2\delta}$, padding the two-root part to three by the independent rejections of the [pair sieve proof](../Three-Consecutive-Cubic-Norms.tex#L6862). In the units $HP$ the lower main factor is $f(4-8\delta)+o(1)$, where $f$ is the lower linear sieve function. The total progression errors are $O(X^{1-\delta+o(1)})$ because there are at most $X^{\delta+o(1)}$ tuples and every sieve index costs a fixed divisor power.

We must subtract failure on each designated site separately. Fix such a site $i$ and fix $d=d_i$. Write $n_i=d h$ and $T=X/d$. The interval for $h$ has length $T/g_i$ and
$$
 h\equiv d^{-1}\pmod{Q_i}.
$$
On this interval and class, require $h$ to be free of inert factors through $w$. To count failure there, mark a prime $p\in\mathcal P$ in $h=p b$, $w<p\le T^{1-\eta}$, with weight $1/(1+\Omega_{\mathcal P}(b))$, counting multiplicities. Here $\Omega_{\mathcal P}$ counts prime factors in $\mathcal P$. Denote the resulting weight on $h$ by $A_i(h)$. It is at most one and equals one on the failures without a prime above the ceiling, apart from repeated large primes. These repetitions may instead be included by counting a marked prime with its multiplicity. To see they are negligible even after summing tuples, their unweighted count before the tuple tests is $O(X/w+\sqrt X)$, and the number of tuples realized by one $t$ is $X^{o(1)}$ by the divisor bound.

Put $A_* =\sum_h A_i(h)$ and $V_1(w)=\prod_{p\in\mathcal P,\,p\le w}(1-1/p)$. Uniformly in $d$,
$$
 A_*\le \frac{X}{108d}V_1(w)
 \big(.4364+o_X(1)\big).
 \tag{2}
$$
Indeed the [single-site mass integral](../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L87) applies with height $T$ and $s=\log T/\log w\in[4-4\delta,4]$. The fixed unit class is allowed because for the non-Galois cubic only the principal character contributes the leading term. At $4$ the upper sum for the positive count is below $.43609$ by the [pair estimate](../Three-Consecutive-Cubic-Norms.tex#L6880). For uniformity one can take a subsequence with converging $s$ and constant class. Truncate the integral to $\sum u_j\le1-\nu$, use the same uniform cofactor asymptotic and partial summation, then restore the boundary at cost $O(\nu^{2/3})$. Every nonempty integral for $s\le4$ is bounded by the corresponding one at $4$ since the region only shrinks. The prefactor increases by at most $(1-\delta)^{-1/3}$, with $.43609(1-\delta)^{-1/3}<.4364$. Here and below $o_X(1)$ is taken at fixed small parameters.

In the following distribution estimate restrict $r$ to squarefree integers with all prime factors at most $w$. For any fixed $A',J>0$ we have
$$
 \sum_{r\le X^{1/2-\delta},\ (r,6)=1}
 J^{\omega(r)}\max_{(c,r)=1}
 \left|\sum_{h\equiv c\bmod r} A_i(h)
 -\frac{1}{\varphi(r)}\sum_{(h,r)=1} A_i(h)\right|
 \ll_{A',J,\delta,\eta} T L^{-A'} .
 \tag{3}
$$
Here $\omega(r)$ counts distinct prime factors. For clarity, the [bilinear proof of (4)](../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L123) works with the principal sum restricted to units as displayed. The lengths in $h=p b$ exceed fixed powers of $T$ and $X^{1/2-\delta}\le T^{1/2-\delta/3}$. The small-conductor prime estimate for the fixed splitting field applies to conductors coprime to $6$, since the field ramifies only at $2,3$ and the fixed residue modulus $Q_i$ has the same prime support. The fixed class of $h$ is separated into classes for $p,b$. For the moduli used here a marked $p>w$ cannot divide $r$, since all its factors, from the sieve or the prescribed divisors, are below or equal to $w$. With $r=lu$ and primitive conductor $u\asymp U$ above $L^B$, the large sieve bound on a dyadic block $p\asymp P_1$, $b\asymp P_2$ is
$$
 \ll \frac{L^{O(1)}}{\varphi(l)}
 \left(\frac{T}{U}+\frac{T}{\sqrt{P_1}}+
       \frac{T}{\sqrt{P_2}}+\sqrt T\, U\right).
$$
As in that proof, Perron separation of the interval on $pb$ costs logarithms. Sum in $l$ and the blocks, choosing $B$ large. The divisor powers follow by Cauchy from the trivial bound $O(T/\varphi(r))$ and the unweighted estimate with increased savings. All constants are uniform in $d$.

Set $R=D/d$. In the variable $h$, the two remaining prescriptions select one **unit** class modulo $R$, since the differences between sites are units at these primes. A remaining sieve index $l$ imposes unit classes modulo $l$ by the same argument, and $(R,l)=1$. Use (3) for $r=Rl$ with sieve level $X^{1/2-2\delta}$. For each $r$ the choices of the two prescribed divisors, $l$ and the two-root assignments cost only a fixed divisor power. Thus (3) absorbs the sum over the other two divisors with the arbitrary coefficients $v_{\mathbf d}$. Summing over $d$ costs at most one further logarithm in the error.

The principal mass in this calculation is
$$
 \frac{1}{\varphi(R)}\sum_{(h,R)=1} A_i(h)
 \le (1+o(1)) A_*/R ,
$$
uniformly since the prime divisors of $R$ exceed $\exp(L^{1/10})$. Importantly it is the same principal numerator for every $l$, since $h$ avoids all those sieve primes. We may therefore use the Selberg upper bound **before** applying this inequality. The two remaining sieve densities are $2/(p-1)$ through $z$ and $1/(p-1)$ from $z$ to $w$. Their product of survival probabilities times $V_1(w)$ gives exactly the product in $H$.

Use [the limiting distribution and the numerical estimates](../Three-Consecutive-Cubic-Norms.tex#L6900). The Selberg upper factor at this level is at most
$\Pr(U+V/8\le 1-4\delta)^{-1}+o(1)$ for the same independent variables $U,V$ of dimension $1/3$. Here $\Pr(U\le t)>.92384 t^{1/3}$ for $0<t\le1$, $\mathbb E V=1/3$ and $\mathbb E V^2=5/18$. Apply $(1-y)_+^{1/3}\ge1-y/3-2y^2/3$ at $y=4\delta+V/8$. This gives
$$
 \Pr(U+V/8\le 1-4\delta)\ge
 .92384\left(1-\frac{4\delta+1/24}{3}
 -\frac{2}{3}\left(16\delta^2+\delta/3+5/1152\right)\right)>.9054.
$$

For the omitted endpoint write $h=p b$ with $p>T^{1-\eta}$, so $b\ll T^\eta$ is clean. If $(b,R)>1$ there is no solution. Otherwise the two remaining prescriptions put $p$ in one class modulo $R$. The interval there has length comparable to $T/(bR)$, a fixed power of $X$ or larger. In this progression sieve for primality and both remaining tests through a small fixed power below $z$. The excluded classes at an inert prime are three distinct ones since $d b$ is clean. At other primes outside $6R$ only zero is excluded. The loss at $R$ is bounded since $R/\varphi(R)=1+o(1)$. The upper sieve of dimension $5/3$ gives
$$
 \ll X/(D b L^{5/3})
$$
uniformly in the tuple and $b$. The [clean reciprocal bound](../Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex#L117) gives a weighted total $O(\eta^{2/3}HP)$ for large $X$. The implied constant can be taken independent of small $\eta,\delta$, using a single sufficiently small sieve cutoff.

Finally $f(4-8\delta)\ge3.56\log(3-8\delta)/(4-8\delta)>.976$ by the linear sieve formula through parameter four. The difference before the endpoint cost is at least
$$
 .976-2(.4364)/.9054+o(1)>.012
$$
for sufficiently large $X$. Choose $\eta$ sufficiently small before taking $X$ large. This proves (1). ∎

[Exact rational checks](check_prescribed.py) cover these inequalities at $\delta=1/500$.

## The determinant with both third sites retained

Take $E$ with sites $2,1$ clean, in that order. Write $C$ for the count of strictly clean triples on this progression. Use any fixed $K\ge1$ and
$$
 1/10<c_1<\cdots<c_K<1/5,\qquad
 \mathcal B_i=\{\ell\text{ prime}:\exp(L^{c_i})\le\ell\le\exp(2L^{c_i})\}.
$$
Use $a$ for a product of one prime from each band, all of them allowed. One may further require a fixed good Frobenius class separately in each band. Fix $0<2\tau<\delta$. Take $m$ a completely split prime in $(X^\tau,X^{2\tau}]$.

**Consequence under failure.** Along any sequence $C=o(X/L)$, there is a dyadic $Y$ in the range of $a$ (so $\log Y\asymp_K L^{c_K}$) with
$$
 \gg \frac{X Y}{L^{2+2c_K}}
 \tag{4}
$$
ordered pairs of distinct parameters at a common $h$ of the following form:
$$
 \begin{array}{lll}
 t=a h+2, & m n=a h+1, & p u=a h+2, \\
 t'=b h+2, & r s=b h+1, & q v=b h+2 .
 \end{array}
$$
Both parameters belong to $E$. The labels $a,b\in [Y,2Y)$ are coprime, $m,r$ are split primes as specified, and $p,q>z$ are distinct inert primes. The displayed count uses one choice of $m,p$ per $(a,h)$ and one choice of $r,q$ per $(b,h)$. It counts the data $(h,a,b)$, so it does not claim distinct *unlabelled* pairs across different $h$. We may require the total number of band prime divisors of $h$ to be bounded in terms of the fixed data. In particular damping by a fixed positive number less than one raised to that count preserves (4) up to a constant.

For every such pair the two determinants satisfy
$$
 bmn-ars=b-a,\qquad bpu-aqv=2(b-a).
 \tag{5}
$$
One can also require arbitrarily many different $a$ at the same $h$, pairwise coprime, with pairwise different $m$ and pairwise different $p$.

**Proof.** In (1) use $(d_0,d_1,d_2)=(1,m,a)$. The total reciprocal mass is bounded below by a fixed positive constant. Indeed it is a product of prime reciprocal sums, each tending to the specified positive prime density times $\log 2$. The bands are disjoint and $ma\le X^\delta$ for large $X$. Hence there are $\gg X/L$ incidences. There are boundedly many choices of $m$ per integer. Keep one for each $(a,h)$.

Here are the multiplicity and tail details. Put $W(t)=\sum_a\mathbf1_{a\mid t-2}$ and let $\omega_{\mathcal B}$ count prime divisors in the union of the bands. On the population $S$ passing all three tests through $z$ we have
$$
 \sum_{t\in S}\left(W(t)^2+W(t)\omega_{\mathcal B}(t-2)\right)\ll_K X/L .
$$
Indeed expand the two expressions and sieve in progressions imposing each resulting least common multiple $d\mid t-2$. Terms with an inert prime in $d$ vanish. Every other $d$ is $X^{o(1)}$ and prime to the sieve, giving upper bound $O(X/(dL))$. The reciprocal sum is bounded since each band costs at most its reciprocal mass plus the square of that mass in the first expression. For the second expression sum over the band of the extra prime and use the same bound there. Thus the incidence cost of clean triples is $o(X/L)$ by Cauchy, and the cost with $\omega_{\mathcal B}(t-2)>R_0$ is $O_K(X/(R_0 L))$. Choose $R_0$ sufficiently large. Every retained $t$ has an inert $p>z$ dividing $t$. Select one.

There are $O_K(L^{c_K})$ dyadic intervals for $a$. Choose one containing $\gg X/L^{1+c_K}$ retained incidences. For each $h$ let $N_h$ count its retained $a$ in this interval. Since $h\le2X/Y$, Cauchy gives
$$
 \sum_h N_h^2 \gg XY/L^{2+2c_K}.
$$
Equivalently we may discard rows with $N_h<cY/L^{1+c_K}$ for a sufficiently small fixed $c$ and retain a fixed fraction of all incidences. In any remaining row a given $a$ shares a prime with at most $O_K(Y\exp(-L^{c_1})+1)$ possible $b$. Repeating the exclusion greedily for any fixed number of choices costs a vanishing fraction. For distinct choices in one row, $m=r$ would imply $m\mid a-b$, and $p=q$ would imply $p\mid 2(a-b)$, both impossible since $m,p>4Y$. This proves the assertions. ∎

### Many rows at the same labels

There is a simultaneous version of (4). For any fixed positive integers $u,v$, the same $Y$ supports at least
$$
 \gg_{u,v}\left(\frac{X}{YL^{1/3}}\right)^u
 \left(\frac{Y}{L^{c_K}}\right)^v L^{-2uv/3}
 \tag{6}
$$
ordered arrays on distinct rows $h_1,\ldots,h_u$ and pairwise coprime labels $a_1,\ldots,a_v$. The implicit constant also depends on the earlier fixed data. At **every** cell $t=a_jh_i+2$ we have the retained tests and the indicated split mark and inert obstruction. All $uv$ split marks are different, as are all $uv$ obstructions. Thus the parameters too can be taken distinct.

**Proof.** Form the bipartite graph of retained incidences in this box. There are at most $O(X/(YL^{1/3}))$ possible rows by cleanliness of $h$ and the one-site upper bound. The number of labels is $O_K(Y/L^{c_K})$. Indeed fix the product $l$ of the first $K-1$ factors, then the last prime belongs to $[Y/l,2Y/l)$ and to the last band. Its count is $O(Y/(l L^{c_K}))$ by the prime upper bound when the intersection is nonempty. Sum using the bounded reciprocal mass of the other bands. The number of edges is $\gg X/L^{1+c_K}$. Pad both sides by isolated vertices to the two given upper sizes, with sufficiently large fixed constants. The graph has density $\gg L^{-2/3}$ there. Two applications of convexity give (6) first with repetitions allowed. In fact, for independent uniform rows the mean fraction of common neighbours is at least the density to the power $u$. Taking the $v$th moment gives the assertion.

For the exclusions we may enlarge the row and label sets to all integers up to $2X/Y$ and $2Y$ respectively, losing at most fixed powers of $L$ in comparison with (6). A repeated row costs a fraction $O(Y/X)$ of this full box. For a shared prime between two actual labels, fix the first label and use the band bound $O_K(Y\exp(-L^{c_1})+1)$ on the second, which also handles equality. In a common row the marks and obstructions are already distinct. For two different rows, fix the labels and one row. Its chosen prime at the first cell is now fixed. To occur at the second cell, that prime must divide $a_jh_i+1$ or $a_jh_i+2$, respectively. It is larger than the label, and the second row lies in a single class. The fraction lost is $O(X^{-\min(\tau,1/32)}+Y/X)$. A repeated parameter between rows likewise specifies at most one value of the second row. All the losses are negligible against (6). ∎

### Why keeping one prescribed obstruction through the square loses the relevant pairs

The first equation of (5) occurs in the Cauchy square of OpenAI, [*The Poisson–Dirichlet law for prime predecessors*, §3, one-sided marked Type II](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026). In that argument the marked endpoint function $F$ satisfies $F(\ell h)=F(h)$ for **every** band prime. The other coefficients are a prime-minus-normalized-rough comparison and a rough-supported sequence on power-size intervals. These are essential hypotheses for using that estimate. The configurations in (4) are integer incidences, with neither a signed sum nor those support hypotheses. In particular $n,s$ here are even.

Already for one fixed inert prime $p>4Y$, inserting $\mathbf1_{p\mid ah+2}$ at the first endpoint and $\mathbf1_{p\mid bh+2}$ at the second forces $a=b$, as just proved. On $a=b$, $mn=rs$, giving only divisor multiplicity. In the box above, even summed over all $p>z$ and allowing **all** factorizations of $ah+1$, the count with this common obstruction is
$$
 \ll \sum_{Y\le a<2Y}\sum_{h\le 2X/Y}\tau(ah+1)^2
 \ll X L^3,
$$
where $\tau(k)$ here denotes the number of divisors. There are boundedly many choices of $p$ per value. For the final bound use $\tau(k)^2\le\tau_4(k)$, omit a largest factor in an ordered four-factor decomposition, and sum over the product $d\ll X^{3/4}$ of the rest. For each $a$, a divisor $d\mid ah+1$ is prime to $a$ and costs at most $2X/(Yd)+1$ choices of $h$. Summing with coefficient $4\tau_3(d)$ gives the bound since $Y=X^{o(1)}$.

This is negligible against (4). A high-moment estimate for the sum with $p$ fixed on both occurrences can therefore be small even while the simultaneous failures occupy many rows at the same cofactor. If the obstruction is summed over **before** taking the square, the terms $p\ne q$ in (5) survive. The lower bound for them is conditional on failure and entirely unsigned. A comparison using the genuine prime and rough signs would require a separate estimate on those mixed terms.

## What the shared factors alone can force

The following check separates sharing of the marked site from constraints involving the **other** two factorizations across cells. It uses only the [abstract label experiment](Weighted-labels.md#hiding-a-bad-label-on-one-list).

Let each cell have a public list $X_e$ and two private lists $Y_e,Z_e$, each of weight one. Public lists may use any overlapping subsets of one common collection of labels, for example the factors of a row and a column. Each private list is disjoint from all other lists. Within any one list the entries are distinct. Under the reference law use independent labels with bad probability $1/3$.

There exists a law killing every clean triple and preserving the reference law on all of the following observations.

* Reveal all public labels and less than half the weight separately in every private list.
* Reveal one private list in full, less than half the weight separately in all other private lists, and any public labels that together expose less than half the weight in the public list of the chosen cell.

Public labels seen by way of other cells count towards that last budget. The construction does not prescribe actual primes, congruences or all integer identities.

Indeed write $U_X,U_Y,U_Z$ for the [half-weight functions](Weighted-labels.md#hiding-a-bad-label-on-one-list) at a cell. Give the whole experiment the density
$$
 \prod_e\left(1-\frac{U_X U_Y+U_X U_Z+U_Y U_Z+U_X U_Y U_Z}{4}\right)
$$
relative to the reference law. Every factor is the nonnegative three-list density there, expanded out, and vanishes on success. Given the public labels, the private lists integrate independently across cells. Each factor integrates to one, even with the first kind of private readings fixed, by conditional centering of each unexposed function. For the second observation only the chosen cell remains, giving $1-U_X U_Y/4$ if $Y$ was the full list. Conditional centering on the observed public labels gives one again. This proves both claims. If the public and middle lists at a cell are both entirely good, its factor reduces to $3(1-U_Z)/4$. In that case the last list is forced to fail.

The genuine mixed determinants (5) carry additional arithmetic beyond the identifications in this experiment.
