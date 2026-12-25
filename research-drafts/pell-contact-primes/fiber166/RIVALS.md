# The fourth-root cost survives arbitrary fixed congruence precision

[Mixed determinant theorem](MIXED.md) · [Construct polynomial families](mixed_rivals.py) · [Pell guide](PELL.md)

The prime replacement in [A13][a13] suggests varying one factor of a difference of squares and choosing the others by congruences. Here that method gives a test of what a first-witness argument would have to use.

**Theorem.** For any prescribed positive integer $N$ we can produce polynomial families of matrices $g,h\in\mathrm{SL}_2(\mathbb Z)$ with $A=\operatorname{diag}(1,-2)$, $B=\operatorname{diag}(1,53)$ and
$$
 g^tAg=\begin{pmatrix}x&y\\y&M\end{pmatrix},\qquad
 h^tBh=\begin{pmatrix}3x-1&3z\\3z&q'\end{pmatrix}.
$$
Both determinants and the common first diagonal rule hold exactly. The missing equality has
$$
 0\ne q'-(3x+1-9M)\equiv0\pmod N.
$$
As the positive integer parameter grows, $x\to+\infty$, all Gram entries are $O_N(x)$, and the minimum mixed comparison cost of [MIXED](MIXED.md) is $\asymp_N x^{1/4}$, even allowing arbitrary nonzero singular comparisons and reselection of balanced presentations **of these two Gram matrices**. Discard a finite prefix. One can arrange $x\equiv10\pmod{12}$, $y$ even and $z$ odd. The defect has size comparable to $x$ in this construction, so it does not simulate a power saving in the second diagonal.

## 1. Make the cost unavoidable

Take first columns
$$
 v=(5a-n,a)^t,\qquad w=(4m+c,-m)^t.
$$
We will keep $c\ne0$ fixed. The shared diagonal equation becomes
$$
 (69a-15n)^2-(69m+4c)^2=18n^2+53c^2+69.
$$
Indeed subtracting the right side from the left gives $69(3A[v]-B[w]-1)$. Fix a positive first factor $D=69a-15n-69m-4c$, and put
$$
 E=(18n^2+53c^2+69)/D,\quad
 a=(E+D+30n)/138,\quad m=(E-D-8c)/138 .
$$
Thus $a,m\asymp_N n^2$, $x\asymp_N n^4$, and $v$ is balanced since $\|v\|_2/\sqrt x\to\sqrt{26/23}$.

The fixed unimodular column changes between $v,w$ and $(a,n)^t,(m,c)^t$ turn the readings $\det(v,Qw)$ into integral linear combinations of
$$
                    am,\quad nm,\quad ac,\quad nc .
$$
The coefficients are $O(\|Q\|)$ and not all zero if $Q\ne0$. The four displayed weights have orders $n^4,n^3,n^2,n$. For coefficients of magnitude at most a sufficiently small fixed multiple of $n$, the first nonzero term dominates the sum of the later terms by at least half its magnitude. This proves the lower bound, and a fixed matrix selecting $nc$ proves the upper bound. All other balanced presentations of the first Gram matrix differ by a bounded integral isometry: in the two real split coordinates both first columns have both absolute values comparable to $\sqrt x$ by balance and their norm. A split isometry scales those coordinates reciprocally, possibly interchanging them. The changes preserving the definite presentation are bounded by definiteness, also across the finite reduced list. Absorb these changes into $Q$.

## 2. Choose one factor and lift locally

Put $N_0=12N$ and start with primes dividing $2\cdot3\cdot5\cdot23\cdot53N_0$. At each take a local cubic point and primitive first columns of the desired norms:

* At two use $x=y=2$, $z^2=-7$, $v=(2,-1)^t$ and $w=(\sqrt{-207},2)^t$. Here $M=1$.
* At 53 take $x=4,y=0,z^2=62/4$ (root 25 modulo 53), $v=(2,0)^t$, $w=(\sqrt{11},0)^t$.
* At every other odd prime take $x=1$, $v=(1,0)^t$. Solve $2y^2+z^2=-1$ and $B[w]=2$. Both forms are nonsingular and represent every nonzero field element by the binary norm or split product description. Lift smooth solutions. At three one may take $z=0$.

These give the required off-diagonal entries by local completion: for a first column of unit norm the determinant and pairing are two linear equations with unit determinant. At two $(1,0)^t$ completes $v$ with pairing 2. The second norms then follow from the determinants.

Write each pair of columns in our variables. Reversing $w$ if needed makes the local $D$ nonzero: the first term $69a-15n$ is respectively $36,30,15$ in the three cases. Choose a single positive integer $D$ matching these local factors, and residues of $n,c$, to sufficient precision by CRT. To preserve $e$ digits in $a,m$, match through $e+v_p(138D)$ digits, using the local valuation. Preserve at least the precision of $N_0$ and one extra digit at two and three. This ensures local primitivity.

At every additional prime power $p^j\Vert D$ require $18n^2+53c^2+69=0$ modulo $p^j$ with $n,c$ both units. Here $p\ge7$ and the conic has at least $p-1$ affine points modulo $p$ by the same norm count, at most four on the axes. Lift by Hensel. Combine the residues. Fix any positive representative $c$.

For primitivity of $v$ we need $\gcd(a,n)=1$. A remaining offending prime would divide $D^2+53c^2+69$. For $w$ we need $\gcd(m,c)=1$, so only primes of $c$ remain. At each of these finitely many additional primes choose $n$ nonzero and avoid $18n^2+69-D^2=0$ if the prime divides $c$. This excludes at most three residues. One may use 1 unless it fails, then 2. We have an arithmetic progression of $n$ with both columns integral and primitive throughout. Its coefficients can be made integral by further progression restriction.

## 3. Complete the columns once for the whole family

Each first column has coprime polynomial entries over $\mathbb Q$ by the nonzero constant term of $a$ and $c\ne0$. Complete by polynomial Bézout over $\mathbb Q$, choosing partners of degree at most two by Euclidean division. Add a rational constant multiple of the first column to agree with an integral completion at parameter zero. Integral completions there differ by integer multiples of the first column. Thus choose the desired local pairings by CRT, since the first columns agree with the local ones and completing columns of determinant one differ locally by a multiple of that column. After replacing the parameter by a sufficiently divisible multiple, all matrices are integral and constant modulo $N_0$. The second pairing is then a multiple of three, and the two lower diagonal entries satisfy the required congruence.

Adding $jN_0 v$ to the first partner for $j=0,1,2$ preserves the congruences. The leading coefficient of the degree-four defect is a quadratic in $j$ with nonzero quadratic coefficient $9N_0^2$ times the leading coefficient of $x$. Choose a nonroot. This proves the theorem. In fact the cubic residual is exactly $x(q'-(3x+1-9M))/9$.

Run `python3 -B mixed_rivals.py` with SymPy. The checks verify polynomial identities on entire progressions, including determinants, not just on sample points. The replay also passed separately for all 25 prime inputs below 101. The procedure chooses compatible local points and makes no claim about every prescribed local class.

[a13]: ../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Divisor-Selection.md
