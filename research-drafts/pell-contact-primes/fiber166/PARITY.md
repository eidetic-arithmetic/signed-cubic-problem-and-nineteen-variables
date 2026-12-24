# What the nine Pell supports cannot see

*An audit, a family of empty levels under a prime-values hypothesis, and effective bounds on the family*  
24 December 2026 · [Pell guide](PELL.md) · [Exact checks](check_parity.py)

## 1. The question and the results

At the empty level in [Contacts](CONTACTS.md), the prime 19 detects the failure precisely where the sieve asks no question. All nine contacts look at the branch of a square root **over zeros of other functions**. At a prime where the nine functions are units, the two possible quadratic characters of that root problem are both invisible. There is also a second failure, at a much larger prime, where the order of the radicand itself is odd. These failures belong to the same quadratic extension.

Write
$$
 Y:\ xM=y^2-2,\qquad H=x^2-3y^2+M,\qquad
 U:\ (3x-1)y^2+xz^2=x^3-2 .
$$
We use integral points of $Y$ with $X=|x|\ge 2$ and $H>0$. Put
$$
 k=x-3M,\quad u=3x-1,\quad q=3k+1,\quad d=k^2-24,\quad
 R=x^3-2,\quad S=2x^3+6xM+4-M^3,
$$
and write $\mathcal F=(x,M,u,q,y,R,S,k,d)$. A full pass means $H\in\mathbb Z_p^2$ (a square in the local integers) at every prime of the product of these nine readings. A hit means $H=z^2$ in the integers. An empty level means there is no integral point of $U$ at that $x$, even with another ordinate.

**What can be proved.**

* The exponent $9/2$ in the original upper bound checks out. A new unconditional use of primes away from the nine readings gives a power saving for candidates with few external rejections. For any fixed $\epsilon>0$ their count on $X\in[B,2B)$ is $O_\epsilon(B^{27/28+\epsilon})$ with the test in §3. It does not require any of the nine tests.
* Unconditionally the logarithmic order is sharp for the truncated sieve. In every large dyadic box there are $\asymp_L B/(\log B)^{9/2}$ balanced false candidates **on empty levels** passing all contacts through $B^\alpha$ and any fixed list $L$ of extra primes. Even after imposing this, the smallest direction and norm together can cost $B^{1/3-o(1)}$. See §§8–9.
* Given **any finite set of primes** $L$, one can construct a rational direction and an arithmetic progression of integral candidates. Every sufficiently late member passes $L$ to arbitrary precision and fails at an extra prime outside the nine supports. At each of the nine readings all remaining nonsquare signs occur in pairs, counted with multiplicity. Unconditionally there are infinitely many such candidates with only boundedly many untested prime factors, all above a fixed positive power of $X$ after removing fixed factors.
* **Assuming Schinzel's Hypothesis H**, infinitely many of the candidates pass the full nine supports to arbitrary precision and lie on empty levels. One may insist on $x=2p$ with $p$ prime, squarefree readings individually, $6(2y)^2\le d$, and $M,q,y,\sqrt H$ all comparable to $x$ with constants fixed along the progression. The union as directions vary is Zariski dense on $Y$. No conjecture is needed for the construction of the progression, its reciprocity identities, or the verification of admissibility.
* **Effective cutoff on the constructed curves.** Independently of the prime-values hypothesis, every hit on each of these curves satisfies the explicit polynomial bound in §7. The very same curves can therefore give unbounded local passes and admit a finite global search. A descent proves that every directional quartic of nonzero norm is separable. Under the effective height input of [Shared](SHARED.md), equation (6) bounds the height at every hit polynomially in the direction and norm, with no split restriction.

The unrestricted first hit on $U$ remains open. In particular a theorem bounding **all full passes** would disprove a concrete instance of Hypothesis H. A bound on actual hits would have no such consequence.

## 2. Reconstructing the sieve

### The witness

The starting matrix is
$$
 G_0=\begin{pmatrix}1286914&222766\\222766&38561\end{pmatrix},
 \qquad \det G_0=-2.
$$
Direct calculation gives $q_0=3513694$ and
$$
 H_0=1507273609689=3^4\cdot 18608316169.
$$
The last factor $P$ is prime. The nine residues modulo 19, in the order above, are
$$
 (6,10,17,5,10,5,5,14,1),\qquad H_0\equiv12,\qquad 12^9\equiv-1.
$$
There are **17** primes in the support union. The reported 19 tests include the two extra primes 3 and 53. Each reading separately is squarefree, and the product is coprime to $H_0$. The primes in the union are
$$
\begin{gathered}
 2,5,29,31,67,191,941,1867,1987,3593,38561,264529,643457,\\
 1171231,5185753,5579370650139581,852516427229606387 .
\end{gathered}
$$
Removing even powers from $H_0$ leaves a unit square at each tested place, using the unit test modulo 8 at two. Thus the extension $\mathbb Q(\sqrt P)$ splits at every tested place. At 19 it is inert and at $P$ ramified. Also $x_0=2\cdot643457$ with odd factor prime, so the roots of 2 modulo $x_0$ are precisely $\pm y_0$. The next magnitude $x_0-y_0$ violates $u_0(x_0-y_0)^2\le R_0$. This proves emptiness of the level. The original [checker](check_contacts.py) tests the local conditions. The [companion checker](check_parity.py) explicitly tests squarefreeness, the two prime counts and the missing square class as well.

### The local dimension

The identities at the heart of the calculation hold already on $Y$,
$$
 u y^2+xH=R,\qquad 9H+53=uq,\qquad
 RS=2(3y^2+H)^3-y^6 .
$$
For good odd $p$ let $\chi$ denote the quadratic character extended by zero. Count reductions on $Y$ at which one reading vanishes and $\chi(H)=-1$. The following are the counts divided by $p$, each with error $O(p^{-1/2})$. In the cubic entry $b_p$ counts $a^3=2$ in the residue field with $\chi(1/a-3)=-1$.

| Readings, each counted separately | Main term | Reason |
|---|---|---|
| $x,M$ | $(1+\chi(2))/2$ | Two lines or none, with restrictions $M-6,x^2-6$ respectively |
| $u,q$ | $(1-\chi(-53))/2$ | Constant $9H=-53$ on a line or a smooth conic |
| $y$ | $1/2$ | Squarefree quartic $x(x^3-2)$ after clearing a square |
| $R,S$ | $b_p$ | On each rational component $H=(1/a-3)y^2$ |
| $k$ | $1/2$ | Weight $\chi(x/3-6)$ by $1+\chi(x^2/3+2)$ |
| $d$ | $2\mathbf1_{\chi(6)=\chi(3)=1}$ | Four lines when both split, each with nonconstant linear $H$ |

For $S$ expand $-S=\prod_{a^3=2}(M-ax-a^2)$. The corresponding conics have $y^2=a(x^2+ax+a^2)$. The intersection of conjugate components has $M=-x^2$ and $x^3=2$, whence $y=H=0$. For $d$, use $3y^2=(x-k/2)^2$ on $k^2=24$. Components belonging to different rows or readings share no curve. One can see this by substituting the indicated lines and conics, including the two constant-$k$ fibers. Their intersections therefore cost $O(1)$ points. The squarefree character sums above have the stated errors by the Weil bound.

The only nonabelian mean needed follows by putting $K=\mathbb Q(\sqrt[3]2)$, $a=\sqrt[3]2$, and $K'=K(\sqrt{1/a-3})$. Negativity at the real place makes the extension quadratic. If $n_F(p)$ counts degree-one primes, $2b_p=2n_K(p)-n_{K'}(p)$ away from ramification. The prime ideal Mertens formula gives harmonic coefficient $1/2$. The last row has the same coefficient by independence of the classes 3 and 6. **Add** all nine coefficients. The two cubic terms may be identical at every prime and still contribute one full unit together.

### The common sample space

The form $xA^2+2yAB+MB^2$ is primitive of discriminant 8. A common odd factor is excluded by the determinant, and two even diagonal entries are impossible modulo four. Proper equivalence to $A^2-2B^2$ follows from narrow class number one (norm Euclidean, with a unit of negative norm). Write the basis columns as $(a,c),(b,e)$ of determinant one. Multiplication by norm-one units and a sign puts the first real embedding of $a+c\sqrt2$ in $[2\sqrt X,2(3+2\sqrt2)\sqrt X)$. The conjugate has absolute value at most $\sqrt X/2$. Thus on $B\le X<2B$ one has $a\asymp T=\sqrt B$, $|c|\ll T$. The equation $H>0$ bounds $|y|\ll B$, and $b=(ay+2c)/x$, $e=(cy+a)/x$ give the same box for the other column. Counting bases overcounts triples in the safe direction.

Over $\mathbb F_p$ the fiber has size $p-\chi(2)$ by the norm-one group. The determinant class gives equivalence and a reflection adjusts orientation. For each form at most two bases have $a=0$ by $x=-2c^2$ and the determinant equation. Restrict the discarded bases to $a\ne0$. The bad proportion is therefore the table sum divided by $p$, up to $O(p^{-3/2})$.

For later use record the uniform box estimate. With $A_1T\le a\le A_2T$, $|b|,|c|\le CT$, $e=(1+bc)/a$, a prescribed determinant-one residue modulo squarefree $l$ with $a$ invertible has count
$$
 \frac{(2CT)^2\log(A_2/A_1)}{\zeta(2)|\mathrm{SL}_2(\mathbb Z/l)|}
       +O_\epsilon(T^{3/2+\epsilon}). \tag{1}
$$
For fixed $a$ complete the two progressions modulo $a$ in $bc=-1$. After frequency rescaling by $l$, the normalized interval coefficients are $O((1+|h|)^{-1})$ in centered frequencies. The zero pair gives $(2CT/l)^2\varphi(a)/a^2$ with rounding cost $O(1)$. The Kloosterman bound costs $O_\epsilon(a^{1/2+\epsilon})$ in total. Indeed sum $(h,j,a)^{1/2}$ over common divisors with these weights. A zero frequency in one slot costs at most $\sum_{r\mid a}r^{-1/2}O(\log(2a))$, and two nonzero slots cost still less apart from logarithms. For the zero pair expand $\varphi(a)/a=\sum_{r\mid a}\mu(r)/r$. Summing $1/a$ in the given progression gives the factor
$$
 \sum_{a\ \mathrm{allowed}}\varphi(a)/a^2
 =\frac{\log(A_2/A_1)}{l\zeta(2)\prod_{p\mid l}(1-p^{-2})}
 +O(\log(2T)/T).
$$
This proves (1), uniformly also for the moduli in §3.

There are at most $l^3$ residues to sum. At level $T^{1/20}$ the errors total $O_\epsilon(T^{17/10+\epsilon})$. The prime harmonic estimate and the bound $g(p)\ll 1/p$ give the dimension condition of the upper-bound combinatorial sieve (increase the dimension by a fixed constant if using only a bounded Mertens remainder). The Euler product retains exponent $9/2$ upon sifting to a sufficiently small fixed power of $T$. Thus the count is $O(B/(\log B)^{9/2})$ and the reciprocal tail is $O((\log B)^{-7/2})$. Neither the normalization nor the sieve equates separate local choices of a root.

## 3. Test the complement

**Theorem.** Put $P_*=B^{1/28}$ and take the primes in $[P_*,2P_*]$. Count, for each candidate on $B\le X<2B$, only rejections $\chi_p(H)=-1$ with **all nine readings units** at $p$. At most $O_\epsilon(B^{27/28+\epsilon})$ candidates have fewer than one quarter of the primes rejecting them in this sense. Their reciprocal tail is $O_\epsilon(B^{-1/28+\epsilon})$ for $0<\epsilon<1/28$.

**Proof.** On the determinant-one box define
$$
 W_p=\mathbf1_{p\nmid a\prod_{f\in\mathcal F}f}\,\chi_p(H).
$$
Its complete mean is $O(1/p)$. To see the cancellation directly, fix $x\ne0$ on $Y$ and sum over $y$. Then $H=R/x-(u/x)y^2$. Unless $uR=0$ the complete sum has absolute value one, by counting a difference of two squares. The exceptional levels and the two possible lines over $x=0$ cost $O(p)$ altogether. Lift by the equal fiber size. Removing the nine divisors and $a=0$ changes the mean by $O(1/p)$.

Write $J$ for the number of primes in the interval. Every candidate has a normalized representative where only $O(1)$ of these primes divide $aH\prod f$. Indeed the product is nonzero of polynomial size (for $X\ge2$, $y=0$ would require $x=\pm2$, outside large boxes, $k=0$ would give $3y^2=x^2+6$ and then $x\equiv0\bmod3$, $y^2\equiv2\bmod3$, and $S=0$ is impossible by the cubic factorization). Thus a candidate in the theorem gives $\sum_p W_p\ge J/2-O(1)$.

Sum the square over the entire box. The diagonal costs $O(BJ)$. For distinct primes, the main term in (1) factors by CRT and the error for their pair is $O_\epsilon(P_*^6 B^{3/4+\epsilon})$. Division by $J^2$ gives
$$
 \ll_\epsilon B/J+B/P_*^2+P_*^6 B^{3/4+\epsilon}.
$$
Use $J\gg P_*/\log P_*$ and sum dyadically for the tail. This proves the assertion. In particular there is a power saving even if many external failures are tolerated. $\square$

A single hit contributes about $1/B$. Even this improved tail pays for it. In fact [Descent §39](../descent/allcounts.tex) already supplies a much smaller count for actual isolated points under its height hypothesis. We need to understand the difference between zero and one at a remote height. We now keep the original candidate space and try to transport the failure itself.

## 4. A reciprocity identity along one parameter

Here is the ingredient that allows the primes of the supports to move. Suppose $A,B\in\mathbb Q[t]$ are coprime. Run **ordinary** Euclidean division, starting with $r_0=A,r_1=B$, then $r_{i+1}=r_{i-1}\bmod r_i$, ending at a nonzero constant $r_s$. Include 2 in a finite set $E$ and require outside $E$ that all coefficients be integral and all leading coefficients units. For integral $n$ with $A(n)B(n)\ne0$ set
$$
 J_E(A,B;n)=\prod_{p\notin E,\ p\mid B(n)}
                 \left(\frac{A(n)}p\right)^{v_p(B(n))}.
$$
At good primes no consecutive pair vanishes simultaneously, by running the divisions to the final constant.

**Lemma.** Fix an integer $n_0$ with $A(n_0)B(n_0)\ne0$. On any real interval through $n_0$ where $AB$ never vanishes, $J_E(A,B;n)$ is constant for integers $n$ sufficiently close to $n_0$ at the primes of $E$. The required precisions are computable. No congruences at any other primes are needed.

**Proof.** For a place $v$ use the quadratic Hilbert symbol and omit the first edge of the Euclidean chain. Put
$$
 \Psi_v(t)=\prod_{i=2}^s (r_{i-1}(t),r_i(t))_v .
$$
Initially avoid zeros of intermediate entries. At a good prime, the symbol of a consecutive pair is the unit character raised to the valuation of the other entry if either has positive valuation, and one otherwise. Each intermediate factor with positive valuation occurs twice, and its neighbors agree modulo that prime. The first neighbor of $B$ is $r_2\equiv A\bmod B$, and the constant at the end is a unit at good primes. When $s=1$ the desired product is empty. Hilbert reciprocity now gives
$$
 J_E(A,B;n)=\Psi_\infty(n)\prod_{p\in E}\Psi_p(n). \tag{2}
$$
At a zero of any intermediate $r_i$ with $2\le i<s$, its two neighbors are equal and nonzero. Their product is locally a square, so the adjacent symbols cancel throughout a neighborhood. Nonconsecutive zeros can be treated together, as the pairs of edges are disjoint. Hence $\Psi$ extends locally constantly wherever $B\ne0$, including at the real place. At an integer zero of an intermediate remainder the same identity holds directly by deleting its two edges, whose product extends to one at every place. For good primes the adjacent entries there are units and the preceding cancellation still works. This also describes an algorithm for the precisions by square-class neighborhoods at the nonzero entries. $\square$

In particular a product of signs equal to one at the starting point remains one far away. If the part of $B(n)$ away from $E$ is prime, this determines **its individual sign**. If there are two primes with negative signs, it need not determine either. This is the exact place at which a prime-values assumption will enter.

## 5. Transporting the empty example

### Choosing the direction before the parameter

Consider a rational number $m=b/a$ in lowest terms, $a>0$, $7<m<8$. We shall also require $m^2-3$ to be a rational square. Put
$$
 v=(-1,m)^t,\quad w=(m,1)^t,\quad
 A_m(t)=I+t v w^t,\qquad
 G_m(t)=A_m(t)^tG_0 A_m(t)=\begin{pmatrix}x&y\\y&M\end{pmatrix}.
$$
Here the superscript denotes transpose. Since $w^tv=0$, the determinant of $A_m$ is one. Take $t$ a positive integer divisible by $a^2$ to obtain an integral point on $Y$. Define
$$
 N_m=x_0-2my_0+m^2 M_0,\qquad
 l_1=my_0-x_0,\qquad l_2=mM_0-y_0 .
$$
Then
$$
 x=x_0+2ml_1t+m^2N_m t^2,\quad
 y=y_0+(l_1+ml_2)t+mN_m t^2,\quad
 M=M_0+2l_2t+N_m t^2.
$$
All displayed coefficients are positive. Moreover $l_1/l_2>5$ throughout the interval (subtract $5l_2$). Thus $x>5M$ coefficientwise in the sense that $x-5M$ has positive coefficients. The same is true of $k=x-3M$. Using $H=xk+M-6$ and $S=2x^3-M^3+6xM+4$ shows all nine readings and $H$ remain positive on $t\ge0$. At infinity
$$
 y/x\to 1/m,\qquad M/x\to 1/m^2,\qquad H/x^2\to1-3/m^2 .
$$
The strict inequality $24/m^2<(1-3/m^2)^2$ gives the balanced condition at all sufficiently large parameters. These examples have exponent zero. The old [one-modulus family](JOINT.md) could let the companion stay fixed while $x$ went to infinity.

### A finite computation with a variable slope

We need to be free to change $t$ at a prime where the original value of $H$ is bad. Otherwise the progression in §4 might require $t$ close to zero precisely at 19. The following construction addresses this order of choice.

In $\mathbb Z[m][t]$ form the pseudo-remainder chains for $(H,f)$ for every $f\in\mathcal F$. Mark the leading coefficient of $H$, its discriminant, and the leading coefficients in $t$ of all nonzero members of these chains, including the final constants in $t$. Let $C(m)$ be the primitive squarefree part of their product. The [finite computation](check_parity.py) gives
$$
 \deg C=137,\qquad \text{content primes of the marks}\ \subseteq\{2,3,53\}.
$$
Every chain ends in degree zero. To reproduce without multiplying a large product, accumulate the lcm of the primitive squarefree parts. At any odd prime outside the three exceptions, for $m$ integral locally and $C(m)$ a unit, the ordinary divisions used in §4 have integral coefficients and unit leading coefficients. Indeed pseudo-division multiplies by powers of the preceding leading coefficient, and scaling either input by a unit only rescales the remainder by a unit. This also covers the initial reversal when $\deg f>4$.

We will force $m\equiv7$ at 701, 709 and 757. At these slopes the first eight polynomials are irreducible over $\mathbb Q$ by reduction, using respectively
$$
 701,\ 701,\ 701,\ 701,\ 701,\ 709,\ 757,\ 701 .
$$
The test is irreducibility of the full-degree reduction, ignoring a nonzero scalar. For $d$ a separate argument is essential. One has
$$
 \operatorname{disc}_t(k)=4(3N_m^2+2(m^2-3)^2),\qquad
 \operatorname{lc}_t(k)=(m^2-3)N_m .
$$
Over $\mathbb Q(\sqrt6)$ the discriminants of $k\pm\sqrt{24}$ are
$$
 4\left(\sqrt3\,N_m\mp\sqrt2\,(m^2-3)\right)^2 .
$$
The quantity inside parentheses is nonzero and changes sign under simultaneous negation of both radicals. It is outside $\mathbb Q(\sqrt6)$. Hence both quadratics are irreducible there. A root already generates a field containing $\sqrt6$ by evaluating $k$, so its degree over $\mathbb Q$ is four. This proves irreducibility of $d$. The nine polynomials are pairwise nonassociate. For the quadratics use $x,M,1$ linearly independent by the two nonconstant coefficient rows ($ml_2-l_1=N_m$), and $y=(x+m^2 M-N_m)/(2m)$. For $R,S$ compare the leading ratio $2-m^{-6}$ with the constant ratio $S_0/R_0$ (the latter is smaller throughout this interval, by direct substitution at 7).

### Preparing any prescribed finite list

Enlarge $L$ to include the primes through 28, the three irreducibility primes, and $p_0=643457$. For every $p\in L$ where $H_0$ is not a local square, and also at the irreducibility primes and $p_0$, choose residues $(i,j)$ for $(m,t)$ satisfying
$$
 C(i)\ne0,\quad \chi_p(i^2-3)=1,\quad
 \chi_p(H_i(j))=1,\qquad \prod f_i(j)\ne0\pmod p. \tag{3}
$$
Call this set of places $D$. At the three irreducibility primes take $(7,0),(7,0),(7,11)$ in that order, and at $p_0$ take $(1,2)$. At 19 and 23 take $(11,4)$ and $(2,14)$. The checker enumerates the remaining required cases below 300. The places 2, 3 and 53 are already good at the origin.

For $p>300$ not specifically assigned, at least $(p-3)/2$ residues have $i^2-3$ a nonzero square by the quadratic character sum. This exceeds 137. With $C(i)\ne0$, the quartic $H_i$ is separable and of full degree. Each nonzero character sign occurs at least $(p-4-3\sqrt p)/2>28$ times by Weil. The nine degrees sum to 28. Hence one can avoid all nine zeros. The same proof permits any finite additional list of primes above 300 disjoint from the enlarged $L$ and the original support union, with prescribed negative sign. Choose at least one such prime $\rho$, include these places in $D$, and require $\chi_p(H_i(j))=-1$ in (3) there.

To realize all these slopes together, parameterize
$$
 m=(s+3/s)/2,\qquad m^2-3=((s-3/s)/2)^2 .
$$
At every assigned prime, $s=i+\sqrt{i^2-3}$ is nonzero since $p\ne3$. Choose a rational $s$ meeting these residues and the real interval condition by weak approximation, for instance by taking a large denominator prime to the moduli and using CRT on the numerator. Avoid the finitely many rational zeros of $C$. This gives infinitely many distinct $m$, each with $a$ prime to the assigned places. The extra congruence at $p_0$ will let the large original prime of $x$ disappear.

Now fix $m$. Include in $E$ all bad places for the chains, the primes of $2\cdot3\cdot53a$, the support primes at the origin other than $p_0$, and $L\setminus D$. We can and do keep $D$ disjoint from $E$, by (3) and the tests at the origin. At $E$ take $t$ sufficiently close to zero to preserve all nine valuations, to have $a^2\mid t$, and to apply §4 to all nine pairs. Where a reading vanishes modulo a prime of $E$, or where the prime lies in $L\setminus D$, also preserve the local square condition on $H$ by openness at $H_0\ne0$. This does **not** require preserving a square at every bad place of a division chain. At $D$ take $t\equiv j\bmod p$.

By CRT take the resulting progression $t=t_0+W n$, $t_0>0$, with $W$ supported on $E\cup D$. Increase the precisions at $E$ when necessary. For every $f$ write
$$
 c_f=\prod_{p\in E}p^{v_p(f(0))},\qquad
 f(t_0+W n)=c_f F_f(n).
$$
All $F_f$ have integer coefficients and are units at every prime of $E\cup D$ for every integer $n$. To see coefficient integrality directly, take $W$ sufficiently divisible that the nonconstant coefficients after substitution are divisible by $c_f$ locally at $E$ and are integral everywhere. The constant terms have the specified valuations. Note in particular $c_x=2$.

### What survives unconditionally

For $n\ge0$ equation (2) gives the nine simultaneous identities
$$
 \boxed{\displaystyle
 \prod_{p\mid F_f(n)}\left(\frac{H(t_0+W n)}p\right)^{v_p(F_f(n))}=1
 \quad (f\in\mathcal F).} \tag{4}
$$
At the origin all good primes of each reading have positive sign. At the new parameter none of the moving primes divides $H$, by the remainder chains. Every fixed support prime passes, every test in $L$ passes, and $\rho$ rejects outside all supports. The conclusion in (4) allows two negative signs on one reading. We have retained that ambiguity exactly.

The system of nine $F_f$ is admissible for simultaneous prime values. At primes of $E\cup D$ all are units. At every other prime the substitution is invertible, the leading coefficients are units, and the product has degree 28, less than the prime. Affine substitution and removal of scalars preserve the irreducibility and distinctness just proved.

Apply the lower-bound fundamental lemma to the interval $N\le n<2N$ and the product of the nine polynomials. If $\nu(p)$ is its number of roots, the local proportion is $\nu(p)/p<1$ with $\nu(p)\le28$. For squarefree $l$ the counting remainder is at most $\prod_{p\mid l}\nu(p)\le28^{\omega(l)}$. Summing through $N^{1/2}$ costs $O(N^{1/2}(\log N)^{27})$ by the 28-fold divisor function. The dimension bound 28 suffices. For some fixed $\delta>0$, at least
$$
 \gg N/(\log N)^{28}
$$
parameters have all moving primes above $N^\delta$. Since $\prod F_f(n)\ll N^{28}$ and $X\asymp N^2$, only a bounded number of prime factors with multiplicity remain, and every remaining failure on the nine supports occurs at a prime exceeding $X^{\delta/3}$ for large $N$. This statement uses no prime-values conjecture. Section 8 gives a sharper count for a different family without the parity constraints.

## 6. Empty levels under Hypothesis H

Use only the following assertion of Schinzel's Hypothesis H. Distinct nonassociated irreducible integral polynomials of positive leading coefficient with no fixed prime divisor of their product take simultaneous positive prime values infinitely often. The preceding section checks all hypotheses, including primitivity by admissibility.

At every such sufficiently large $n$ the single prime on the left of each identity (4) has positive sign. It is odd and prime to $H$, hence $H$ is a square in the corresponding local integers. The fixed primes were already handled. Each $c_f$ is squarefree by the base computation, and its moving prime is coprime to it. This proves the asserted full pass including all higher precisions.

Now $x=2p$ with $p$ an odd prime. There is just one root modulo two and the known nonzero root gives both signs modulo $p$ for large $n$. There are exactly two roots modulo $x$ and they are $\pm y$. As $y/x\to1/m<1/7$,
$$
 \frac{u(x-y)^2}{R}\longrightarrow 3(1-1/m)^2>1 .
$$
Every other magnitude is too large. At $\pm y$ the prime $\rho$ rejects. The level is empty. In particular $L$ can include 19 or any prescribed prime prefix before the family is built.

For different $m$ the irreducible parameter curves on $Y$ are distinct by their limiting ratios at infinity. Infinitely many points on each are Zariski dense in that curve, and infinitely many distinct curves are dense in the irreducible surface. The same argument without Hypothesis H proves density for the unconditional progression examples of §5. It does not prove an unconditional infinite family of full passes.

## 7. A cutoff for every direction and norm

First return to the constructed progression. Since $A_m(t)v=v$, the integer
$$
 N=a^2x-2ab y+b^2 M=a^2 N_m
$$
is constant. Also $b^2-3a^2$ is an integer square. The elementary [split-direction estimate](SPLIT.md) gives, at every true hit,
$$
 \boxed{\quad X<10002 b^6 |N|^3
 \le 10002 (x_0+2y_0+M_0)^3 b^{12} .\quad} \tag{5}
$$
This excludes even the unconditional parity examples from being hits past an explicit height, without using their rejecting prime. It is a statement about these ordinates. The separate $x=2p$ argument in §6 is what excludes all other ordinates on the conditional examples.

We now remove the split restriction and the requirement that the curve be based at $G_0$. A geometric obstruction to the argument would be a repeated root of the quartic below. We rule this out **for every rational direction and nonzero rational norm**. Compare [A20 §3][shape], which uses a parity certificate for the norm-one charts that can contain a witness. Here the proof goes through the entire branch of the square-root map.

### A descent on the branch

**Lemma.** The affine curve $H=0$ on $Y$ has no rational point.

**Proof.** We would have $x\ne1/3$ and $(uy)^2=(3x-1)(x^3-2)$. In fact the only rational affine point on
$$
 v^2=(3x-1)(x^3-2)
$$
is $(1/3,0)$. To see this, away from that point put $w=1/(3x-1)$, $D=-159w$, $V=27\cdot53\,v w^2$. The equation becomes
$$
 E:\quad V^2=D^3+9D^2-27\cdot53D+27\cdot53^2 .
$$
Conversely $D=0$ gives no rational point, so every finite rational point recovers such an $x$. We prove $E(\mathbb Q)=0$.

Write $x=A/B$ in coprime integers, choosing the common sign so $3A-B>0$. The product $(3A-B)(A^3-2B^3)$ is an integer square, and the gcd divides 53 since $27(A^3-2B^3)\equiv-53B^3\bmod (3A-B)$. Consequently
$$
 3A-B=53^i h^2,\qquad A^3-2B^3=53^i l^2,\qquad i=0\ \text{or}\ 1.
$$
Let $\theta^3=2$ and take $K=\mathbb Q(\theta)$. Its integer ring is $\mathbb Z[\theta]$ since only 2 and 3 can divide the index and $\theta,\theta+1$ are respectively Eisenstein there. The discriminant is $-108$. The Minkowski class bound is below 3 and the unique prime over two is principal, so the class number is one. The units positive at the real place modulo squares have order two by the unit theorem. The element $\theta-1$ represents the nontrivial class since it maps to 2 under $\theta\mapsto3$ modulo five.

For each prime dividing the norm of $A-B\theta$, $B$ is a unit there and there is only one possible prime ideal dividing the element, with $\theta\equiv A/B$ and residue degree one. Hence the ideal valuations are even except possibly over 53. If $i=1$ that prime is generated by $3\theta-1$, of norm 53. Positivity therefore gives
$$
 A-B\theta=(3\theta-1)^i(\theta-1)^j\beta^2,\qquad
 j\in\{0,1\},\quad\beta\in\mathbb Z[\theta].
$$
When $i=0$, if $53\mid 3A-B$ then $53^2\mid 3A-B$, forcing $v_{53}(A^3-2B^3)=1$ by the same cubic expansion. This is impossible. Reduce at $\theta=1/3$ modulo 53. The left side becomes $h^2/3$, a nonsquare, whereas $-2/3$ is a square. Thus $i=1$.

For $j=1$, reduce modulo eight. For completeness the entire finite test is to run through $\beta=r+s\theta+t\theta^2$ with $0\le r,s,t<8$. If $(U,V_1,W)$ are the three coefficients of $(3\theta-1)(\theta-1)\beta^2$, retain $W=0\bmod8$ with $U$ or $V_1$ odd. None gives $3U+V_1\in\{0,4,5\}\bmod8$, the possible residues of $53h^2$. The [short verifier](check_branch.py) implements multiplication by convolution with $\theta^3=2$ and checks all 512 cases. This eliminates $j=1$.

A root of the Weierstrass cubic is $e=-159/(3\theta-1)$. We have proved
$$
 D-e=\frac{477(A-B\theta)}{(3A-B)(3\theta-1)}
       =(3\beta/h)^2.
$$
Thus every rational point is twice a rational point. Explicitly take the three conjugate square roots $r_i$ of $D-e_i$ and change their common sign to get product $-V$. With $\sigma_1,\sigma_2$ their first two elementary symmetric functions, the rational point with coordinates $(D+\sigma_2,-V-\sigma_1\sigma_2)$ doubles to $(D,V)$ by the tangent law. This formula follows by substituting $e_i=D-r_i^2$ into the cubic, with tangent of slope $-\sigma_1$.

By Mordell–Weil the group is finite of odd order. The cubic discriminant is $-2^2 3^{15}53^2$ and direct counts at 5 and 7 give group orders 2 and 7. Prime-to-residue-characteristic torsion injects at good reduction. These two primes leave no torsion, proving the lemma. $\square$

### No singular directional quartic

For coprime integers $a,b$ with $b>0$, use $T=ax-by$ and $N=a^2x-2ab y+b^2M$. Then $Nx=T^2-2b^2$, so $N\ne0$ on integral candidates. With $Z=T^2-2b^2$ set
$$
 Q(T)=b^2 Z^2-3(aZ-NT)^2+N(a^2Z-2aNT+N^2).
$$
This gives $Q(T)=b^2N^2 H$. Conversely the substitutions
$$
 x=Z/N,\quad y=(ax-T)/b,\quad M=(a^2x-2aT+N)/b^2
$$
map the entire parameter line to $Y$. Thus the branch lemma excludes even a **simple** rational root of $Q$.

Put $c=b^2-3a^2\ne0$, which here denotes the leading coefficient itself. If $Q$ has a repeated root then, since it has no rational root, it must be $c$ times the square of a monic quadratic. The only possibility, by matching the three highest coefficients, is
$$
 W=Z+3aNT/c+N(a^2c-3b^2N)/(2c^2).
$$
Subtracting gives $Q-cW^2=L T+J$ with
$$
 L=\frac{a N^2(9b^2N-2c^2-3a^2c)}{c^2},\qquad
 \frac{J}{N^2}=N-\frac{6b^4}{c}-\frac{(a^2c-3b^2N)^2}{4c^3}.
$$
For $a=0$ the last expression is $N-6b^2-9N^2/(4b^2)<0$. Otherwise $L=0$ forces $9b^2N=c(2c+3a^2)$. Substitution gives
$$
 \frac{J}{N^2}=-\frac{54b^6-c^3}{9b^2c}\ne0
$$
since $c\le b^2$. This proves separability for all rational $a,b,N$ with $bN\ne0$. The [algebra checker](check_branch.py) verifies the polynomial identities.

### Paying for a nonsquare defect

For a positive integer $H$ let $\Delta=\prod_{v_p(H)\ {\rm odd}}p$. This includes primes outside the supports. Put $D_0=2+|a|+b+|N|$. Under the effective line inequality (2) of [Shared](SHARED.md#the-line-estimate), for every fixed rational $0<\eta<1$ there is an effective $C_\eta$ such that
$$
 \boxed{\quad (1-\eta)\log X\le \log\Delta+C_\eta\log D_0.\quad} \tag{6}
$$
This uses the [OpenAI Theorem A input][V] in precisely the moving-coefficient form of that proof. No isolation, exceptional curve, or square-class restriction on $c$ is needed.

Indeed the monic $Q/c$ has coefficient log height $O(\log D_0)$, and $Q(T)$ is a nonzero integer. Applying the inequality with degree four gives
$$
 (3-\eta)h(T)\le\log\operatorname{rad}|Q(T)|+O_\eta(\log D_0).
$$
The numerator after division by $c$ divides $Q(T)$ in absolute value. Since $Q(T)$ is $\Delta$ times an integer square, its radical is at most $\sqrt{\Delta |Q(T)|}$. Also $\log|Q(T)|\le4h(T)+O(\log D_0)$ and $\log X\le2h(T)+O(\log D_0)$ by $Nx=Z$. Combining proves (6).

For a hit $\Delta=1$, so $X\le D_0^{C}$ with effective absolute $C$. More generally for $\Delta\le X^{1-\sigma}$, take $\eta=\sigma/2$ for $0<\sigma\le1$. Then $X\le D_0^{2C_{\sigma/2}/\sigma}$. This is a finite effective cutoff whenever a direction and norm of bounded size are supplied. On the curves through $G_0$ even a sublinear power cap on the squarefree part of $H$ forces a bound polynomial in $b$, with exponent depending on the saving. In particular if the full passes of §6 exist, their missing square class grows at least as $X^{1-o(1)}$ along each fixed curve under the line input. It cannot remain the original prime $18608316169$.

[shape]: ../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/First-Shape-Bounds.md#3-on-the-conic-every-relevant-a18-quartic-is-separable
[V]: https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287

## 8. Sharpness before the large prime factors

Here we return to all integral candidates, so neither the prime-values hypothesis nor the height inequality is used.

**Theorem.** There is an absolute $\alpha>0$ with the following property. Fix any finite list $L$ of primes. For every sufficiently large $B$ there are
$$
 \asymp_L B/(\log B)^{9/2}
$$
distinct triples with $B\le x<2B$, balanced exponent zero and $M,y,q,\sqrt H\asymp B$ that pass all places of $L$ and every support prime $p\le B^\alpha$ to arbitrary precision, yet fail at a fixed prime $\rho\notin L$ dividing none of the nine readings. All the counted triples can be required to lie on **empty levels**. The prime $\rho$ is chosen after $L$ and before $B$. The upper bound holds without forcing the failure.

It matters that the sieve in §2 discards a bad matrix **only** where its first entry is a unit. A lower bound requires control of all matrices. We give the extra distribution argument.

### Removing the unit restriction

Take a box $a\in[A_1 T,A_2 T]$, $b,c$ in intervals of lengths $L_b,L_c\asymp T$ inside $[-CT,CT]$. For every determinant-one residue $(a_0,b_0,c_0,e_0)$ modulo $l\le T^{1/30}$, including prime powers, the count is
$$
 \frac{L_b L_c\log(A_2/A_1)}{\zeta(2)|\mathrm{SL}_2(\mathbb Z/l)|}
       +O_\epsilon(l^2 T^{3/2+\epsilon}). \tag{7}
$$
Fix $a\equiv a_0\bmod l$. Split $l=l_0 l_1$ with $l_0$ the product of the **full** prime powers in $l$ at primes dividing $a_0$, and $(a,l_1)=1$. Write $Q=a l_0$. Modulo $Q$ impose
$$
 bc\equiv a e_0-1,\qquad b\equiv b_0\pmod{l_0}.
$$
The right side is a unit modulo $Q$, and $c\equiv c_0\bmod l_0$ follows. These conditions encode the determinant and $e\equiv e_0\bmod l_0$ even at arbitrarily high valuation of $a$. Modulo $l_1$ use the two given progressions of $b,c$ and the determinant to recover $e$.

Complete the two $l_1$-progressions modulo $Q$. The zero frequency has $\varphi(Q)/\varphi(l_0)$ choices by unit reduction and gives
$$
 \frac{L_b L_c}{l_1^2}\frac{\varphi(a)}{a^2 l_0\varphi(l_0)}
$$
up to $O(1)$ rounding. To bound nonzero pairs, expand the restriction on $b$ by additive characters modulo $l_0$, averaging $l_0$ Kloosterman sums. In centered frequencies $h,j$ after scaling by the unit $l_1$, the first frequency is shifted by a multiple of $a$, so the gcd factor before taking a square root is at most $l_0\gcd(h,j,a)$. The coefficient of each progression is $O((1+|h|)^{-1})$ or its $j$ analogue since $Q\gg T$. The divisor sum in §2 with $Q$ in the logarithms gives $O_\epsilon(l_0 T^{1/2+\epsilon})$ per $a$. This treatment includes the pairs with exactly one zero frequency.

Finally
$$
 \sum_{a\ \mathrm{allowed}}\frac{\varphi(a)}{a^2}
 =\frac{\log(A_2/A_1)}{l\zeta(2)}
 \frac{\varphi(l_0)}{l_0}
 \prod_{p\mid l}(1-p^{-2})^{-1}
 +O(\log(2T)/T).
$$
Pull out $\prod_{p\mid l_0}(1-1/p)$ first and expand over divisors coprime to $l$. Each divisor $r$ gives one class modulo $lr$ in the harmonic sum, with error $O(1/T)$ before weighting by $1/r$. Combining proves (7), using $|\mathrm{SL}_2(\mathbb Z/l)|=l^3\prod_{p\mid l}(1-p^{-2})$.

### A real box and a finite cylinder

Take $T=\sqrt B$ and sufficiently small fixed intervals about
$$
 (a,b,c)/T=(11/10,\, 11/60,\,1/10).
$$
In the limit $e/T=(b/T)(c/T)/(a/T)+O(T^{-2})$. At the center $x/B$ tends to $119/100$, $y/x$ to $1/6$, and $M/x$ to $1/36$. The strict balance inequality $24/36<(1-3/36)^2$ and all required real inequalities persist after shrinking. A single Gram triple has bounded multiplicity in this box. Two bases differ by an integral norm-one isometry, hence multiplication by a unit, and their positive first embeddings lie in a common interval $[c_1 T,c_2 T]$ with $c_1>0$. Only boundedly many unit ratios occur.

Enlarge $L$ by all small exceptional primes in the local calculation. Choose $\rho>300$ outside the enlarged set. Choose it outside the original support union as well. A parameter value from §5 gives a positive local square at every required fixed place and a nonsquare unit at $\rho$ with the nine readings units. Use its integral basis, which exists by §2. Take one determinant-one residue modulo a fixed integer $l_*$ supported at these places, to sufficiently high precision to retain all these open conditions. Only this finite cylinder is carried into the real box. It imposes no real restriction on that box by (7).

At the remaining primes forbid a support zero with $\chi_p(H)\ne1$, **including zero**. Relative to the table in §2 this adds only $O(1)$ Gram reductions at each prime since no component lies in $H=0$. The full bad density $g_*(p)$ has the same harmonic dimension and Euler product. For squarefree $l$ prime to $l_*$ use (7) modulo $ll_*$ and sum over the allowed fixed residue and the bad residues at every $p\mid l$. The error is $O_{l_*,\epsilon}(l^5 T^{3/2+\epsilon})$. Through $l\le T^{1/40}$ it totals $O_{l_*,\epsilon}(T^{33/20+\epsilon})$, a power saving. For large $T$ the modulus bound in (7) holds throughout.

The lower-bound fundamental lemma now gives a positive constant times the expected sifted main term up to $T^{2\alpha}$ for sufficiently small absolute $\alpha>0$. For uniformity in the finite omissions, use $g_*(p)\le C/p$ for a fixed $C$ and remove the fixed small primes before choosing the sieve parameter. The lower product is $\asymp_L(\log T)^{-9/2}$ by §2. The original upper sieve with the same or smaller exponent gives the matching upper bound, including for local squares which reduce to zero.

Finally discard every triple whose level has any hit at all. By §3 only $O_\epsilon(B^{27/28+\epsilon})$ levels can have a hit. Each level has $O_\epsilon(B^\epsilon)$ candidates, since $|y|\ll B$, $y^2\equiv2\bmod x$ has at most $2^{\omega(x)}$ roots and $M$ is forced. For sufficiently small $\epsilon$ this costs a vanishing fraction of the lower bound. This proves the empty-level assertion.

The lower and upper bounds have the same logarithmic order even though we forced a failure at an entirely different place. In particular the reciprocal tail of these truncated false candidates, with the threshold defined dyadically, has order $(\log B)^{-7/2}$. A first-hit contradiction from this tail alone would reject a set that provably occurs in every large dyadic box.

## 9. Where a stopping proof would have to act

There are now three distinct arithmetic questions.

1. **Is the square class trivial at the contacts?** This is the nine-support question. The sieve counts it from above, §8 identifies its exact scale before the large primes, and §6 gives a conditional obstruction to using even the full pass as a finite search space.
2. **How large is the square class away from the contacts?** For a full pass every prime of $\Delta$ is outside the contacts. Its unramified character is visible even at primes not dividing $\Delta$, as 19 illustrates. The power saving in §3 uses the character. The height bound (6) uses the ramified part. These are two observations of the same class.
3. **Which direction is cheap before the point is known?** Minimize $2+|a|+b+|a^2x-2ab y+b^2M|$ over primitive pairs with $b>0$. The minimum exists and can be computed at a supplied triple by bounding the search by the value at $(0,1)$. By (6) at a hit this minimum is at least a fixed effective positive power of $X$, up to a constant. No presumption of isolation is involved. A fixed cap or a sufficiently small power upper estimate on the minimum at a first hit would therefore give a computable first search.

The last request has a concrete obstacle. The exact identity
$$
 xN=(ax-by)^2-2b^2
$$
and Dirichlet approximation with $1\le b\le Q$ give $|N|\le X/Q^2+2Q^2/X$. For large candidates $|y|\ll X$, so $|a|\ll Q+1$. Balancing the two costs $b$ and $|N|$ at $Q\asymp X^{1/3}$ yields a universal upper estimate of order $X^{1/3}$. This does not meet (6). Even in the split case (5) is a lower bound of order $X^{1/9}$ on the maximum cost, and the approximating pair need not split.

There is a sharper way to state why reducing the Gram basis alone stalls. Fix $0<\gamma<1/3$. In the box of §8 one can discard **every** triple admitting $|a|,b,|N|\le B^\gamma$ and keep the same order of magnitude. For each primitive direction and nonzero $N$ in this range,
$$
 |T|=|ax-by|\le \sqrt{2B|N|+2b^2}\ll B^{(1+\gamma)/2},
 \qquad T^2\equiv 2b^2\pmod{|N|}.
$$
To avoid a loss from common divisors, use a unimodular completion of $(a,-b)$ instead. In the transformed Gram matrix the first entry is $N$ and the off-diagonal entry $J$ satisfies $J^2\equiv2\bmod |N|$. Choose the other row $(c,d)$ with $ad+bc=1$. Then $bJ=T-dN$ because $b(c,d)=(1,0)-d(a,-b)$. Thus each permissible residue of $J$ confines $T$ to a progression of step $b|N|$. There are $O_\epsilon(|N|^\epsilon)$ residues by the elementary prime-power root count. Each $T$ determines the triple by §7. Summing over $|a|\le B^\gamma$, $1\le b\le B^\gamma$, $1\le |N|\le B^\gamma$ gives
$$
 \ll_\epsilon B^\epsilon
 \left(B^{3\gamma}+B^{1/2+3\gamma/2}\right).
$$
Here use $\sqrt{2B|N|+2b^2}\ll\sqrt{B|N|}$ and sum $1/b$ and $|N|^{-1/2}$. Both exponents are below one. This proves the claim. Thus the exponent $1/3$ for this minimum is sharp up to arbitrarily small powers even among balanced candidates passing all the truncated tests and failing at a single specified external place (without excluding other failures).

For actual hits, [Shared](SHARED.md) instead bounds the error of a single integer used twice. [Simple primes](../descent/contact-primes.md) gives a large product of split primes on $R$. Neither produces the cheap direction above. In particular a simple prime of $R$ already sees $H=(1/x-3)y^2$ modulo that prime. Its splitting at a full pass, away from the fixed bad primes, is part of the information the conditional counterfamily can retain.

The outstanding task is to force a height saving that uses the existence of $z$ as an integer. A second Gram form for $uq=9z^2+53$ supplies another family of directions. The first form alone is sufficient to prove (6), and the counting argument just given measures the cost of choosing from it blindly. A useful next theorem would bound the **joint** minimum with the two basis changes constrained by the same $x,M$. A comparison that can be made independently on the two forms would need its own proof of a gain over the one-third scale. No such gain, nor a last occupied companion, follows here.

### Verification and dependencies

Run the following in this directory with Python 3, SymPy and assertions enabled.

~~~sh
python3 -B check_contacts.py
python3 -B check_parity.py
python3 -B check_branch.py
~~~

The scripts check the finite field identities, factorizations, local residues, slope choices, irreducibility certificates, branch descent residues and polynomial manipulations. They do not test infinitude, the analytic estimates or the height input. The source of the original count is [commit 55b23c416](https://github.com/Jason1649/Math/commit/55b23c41619e61ca2008c4ca73c76e998684f08f). The later shared-root proof is [commit d5f08b887](https://github.com/Jason1649/Math/commit/d5f08b887313662720c37d6d1a16eac77f41cbaa). The use of Hypothesis H is confined to the simultaneous prime values in §6 and consequences explicitly conditional on that step.

