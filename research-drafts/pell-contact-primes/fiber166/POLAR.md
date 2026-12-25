# Three unbounded-height searches for a first integral point

[Guide](PELL.md) · [Pell proof](ORBITS.md) · [Projective inverse][ratio] · [Raw counts](polar-run.txt) · [Independent small checks](check_polar.py)

## 1. Exterior regions

Every integral solution of $(3x-1)y^2+xz^2=x^3-2$ must satisfy simultaneously
$$
 \boxed{|q|>500\,000\,000,\qquad |M|>100\,000\,000,\qquad
 3A^2+B^2>2\cdot10^{12}},
$$
where
$$
 M=3y^2+z^2-x^2,\quad q=3x+1-9M,\quad (|y|,|z|)=t(A,B),\quad t=\gcd(y,z).
$$
The first two exclusions are independent of the earlier level computation. The third uses the [two trillion level theorem][levels] and a new search on [A33][ratio]. None uses V, isolation or the existence of a second point. The searches include both signs of $x$. They leave an unbounded region open.

Indeed $xM=y^2-2$ and $(3x-1)q=9z^2+53$. Modulo 16 and 9 one obtains $x\bmod16\in\{2,5,6,13\}$ and $x\equiv1\pmod3$. Every odd prime of $x$ splits for 2, so the signed odd part is $\pm1\bmod8$. This leaves $x\equiv34\pmod{48}$. The equation then gives $y\equiv2\pmod4$, $z$ odd, $3\mid z$, $3\nmid y$ (check modulo 16 and 3). In particular $M\equiv1\pmod8$, $q\equiv22\pmod{72}$ and $x,M,q$ all have the same sign. Both ordinates are nonzero. Geometrically the exclusions give
$$
 y^2-2>10^8 |x|,\quad 9z^2+53>5\cdot10^8|3x-1|,
 \quad t^2<(x^2+M)/(2\cdot10^{12}).
$$

## 2. Entire Pell orbits

[polar.cpp](polar.cpp) uses a polynomial sieve in the progression $q=22+72i$. Require $-53$ square at the tested prime divisors of $q$ and $53^2\nmid q$. We may omit primes beyond $\lfloor B/3\rfloor+3$ for bound $B$, retaining extra candidates. Set $k=(q-1)/3$, $d=k^2-24$. The same prime limit exceeds $\sqrt d$. Sieve both roots of $k^2\equiv24$ at every prime $p\ge5$ to this limit, removing all powers. The residual integer is one or prime. Here $d$ is prime to six.

Use [the norm enumeration](ORBITS.md#a-necessary-and-sufficient-orbit-test) in $\mathbb Z[\sqrt3]$. At inert primes reject odd orders, otherwise use the scalar half-power. At split primes take the Euclidean gcd and distribute each exponent between conjugates in every possible way. Reduce partial products by units and sign. For positive norm reduce until $6w^2\le d$. For negative intermediate norm $-D$ reduce until $2r^2\le D$, since outside that range $|w|<|r|<\sqrt3|w|$ and the indicated unit step decreases $|r|$. These reductions preserve each associate class. At the end take both signs of $r$ and one sign of $w$ by conjugation.

For each orbit the same exponent must pass every periodic test of [ORBITS](ORBITS.md). Use 16, 81 and primes from 5 to 499. Skipping an intersection for size or overflow only enlarges the candidate set. The 4,412,838 signed orbits left exactly two modular survivors:

| $q$ | $r$ | $w$ |
|---:|---:|---:|
| 281888518 | −95047157 | 8265328 |
| 287178214 | −108512915 | 29504644 |

Both are impossible over the reals on this orbit. Positive norm makes both embeddings have the sign of $r$, preserved by all powers of $2+\sqrt3$. But $r=x+3M$ must have the sign of $q$. This resolves both entries marked SURVIVOR in the log.

## 3. The opposite end of the conic

Use the [older BM5 divisor identity][bm] with $M$ itself as the search parameter:
$$
       (2x-3M-2z)(2x-3M+2z)=9M^2-4M+24=N.
$$
Sieve $M=1+8i$, omitting levels where 2 is a nonsquare at any odd prime divisor of $M$. Factor $N$ by sieving $(9M-2)^2\equiv-212\pmod p$ for $5\le p\le3B+10$, and handle 3 directly. $N$ is odd and the limit exceeds its square root. Generate every positive divisor pair $a\le b$, $ab=N$. Both signs of the sum give $4x=6M\pm(a+b)$. Require $4x\equiv8\pmod{64}$ and $xM+2$ a square. This is complete since $a\equiv b\pmod4$ and $|z|=(b-a)/4$. All 36,897,715 unordered pairs yielded zero solutions. There is no cutoff on the imbalance of the factors.

## 4. A centered residue for the entire ratio fiber

Write $a=A^2$, $d=3A^2+B^2$. From [A33 §3][ratio] one has
$$
 (dx-a)t^2=x^3-2,\qquad
 h=\frac{a^3-2d^3}{dx-a}=d^3t^2-d^2x^2-dax-a^2\in\mathbb Z\setminus\{0\}.
$$
For $|x|>X_0$ with integer $X_0\ge d$, one has $|dx-a|>d X_0$ and therefore
$$
 |h|<2d^2/X_0\le 2d,\qquad h\equiv-A^4\pmod d,\qquad h\equiv1\pmod8 .
$$
Indeed $t$ is odd, $A\equiv2\pmod4$, $B\equiv3\pmod6$, $3\nmid A$, $d\equiv5\pmod8$. The last congruence follows from the polynomial expression for $h$. Thus the entire fiber outside the box has **at most one possible signed level**, obtained without factoring. With $j=A^4\bmod d$, take $\ell=5(1+j)\bmod8$ represented in $[-3,4]$. Then $h=\ell d-j$ is the only possible answer. The case $j=0$ is excluded by primitivity.

[slope.cpp](slope.cpp) enumerates the indicated progressions with $d\le X_0=2\cdot10^{12}$. The outer bound $A<820000$ exceeds $\sqrt{X_0/3}$. Check the size inequality and coprimality, exact divisibility by $h$, and $x=((a^3-2d^3)/h+a)/d\equiv34\pmod{48}$ integral beyond the box. There were no surviving levels, even before testing $t^2$. This eliminates an unbounded family of common multipliers for each tested direction.

### Why this residue is intrinsic

For $\alpha^3=2$,
$$
 (x-\alpha)(M-x\alpha-\alpha^2)=t^2(A^2-d\alpha),\qquad
 t^4h=N(M-x\alpha-\alpha^2)=M^3-2x^3-6xM-4.
$$
These follow by multiplication and taking norms. In particular at **any** divisor $m>1$ of $|h|$, $d$ is invertible since $\gcd(a,d)=1$. Put $c=a/d\bmod m$. Then $c^3=2$ and $M\equiv cx+c^2\pmod m$. The latter follows directly from $c\equiv a/d$, $d t^2=x^2+M$, $a t^2=xM+2$:
$$
 d^2M-adx-a^2=h
$$
by substitution. In particular this congruence requires no cancellation of $x-c$ even at a shared prime. For a supplied $(m,c)$ all candidate pairs in a box $|x|,|M|\le H$ with $m>8H^2$ lie on a single affine line if there are at least two. The determinant of any three augmented rows is divisible by $m$ and bounded by $8H^2$ by subtraction. This identifies another possible source of linear constraints. The modulus and root remain unknown at a first point.

## 5. Reproduction and limits

Run in this directory using GNU C++17 with OpenMP, Python and SymPy.
~~~
g++ -O3 -std=gnu++17 -fopenmp polar.cpp -o /tmp/polar
g++ -O3 -std=gnu++17 -fopenmp slope.cpp -o /tmp/slope
export OMP_NUM_THREADS=4
/tmp/polar q 500000000
/tmp/polar M 100000000
/tmp/slope 2000000000000 2000000000000
python3 -B check_polar.py
~~~
The q run returns status 1 to flag the two rows requiring the sign test. Keep assertions enabled. The polynomial sieve uses signed 64-bit levels and products, with the largest sieving prime below $1.5\cdot10^9+11$ and the largest value of $N$ below $2.3\cdot10^{18}$ even at the source cap. Norm gcds, multiplication intermediates, $xM+2$ and the slope numerator use signed 128-bit arithmetic. For slopes the numerator magnitude is at most $2(2\cdot10^{12})^3<2^{127}$. Floating square roots only initialize integer correction loops. The independent tests use direct representative enumeration, factorization, integer square roots and a short list of lifts instead of the centered formula at smaller bounds.

**Open.** The three lower bounds do not force a first occupied level or rule out an integral point. A global upper bound for one of these three parameters at some hit would suffice for a finite search, by the existing fixed-companion decisions, the divisor identity or A33 respectively.
[ratio]: ../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Joint-Ratio.md
[bm]: ../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/foundations/what-forces-eid/fifth-cubic-brauer/boundary-conic-fibration/bm5_booker_sutherland_hunt.cpp
[levels]: ../../../research/tensor-galois/diophantine/Tangent-Tensors.tex
