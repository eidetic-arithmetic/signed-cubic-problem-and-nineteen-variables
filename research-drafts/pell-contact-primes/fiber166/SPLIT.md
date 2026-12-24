# An unconditional polynomial bound for moving split directions

[Exact identity checks](split.py) · [Pell slices](CUTS.md) · [Earlier determinant theorem][both] · [Square-root endpoint][gain]

The earlier work proves effective finiteness for each fixed direction and level, including both Pell parities by specialization. Its general polynomial height estimate invokes E or V. Here one family admits a uniform elementary estimate with explicit powers and constant.

## Theorem

Let $(3x-1)y^2+xz^2=x^3-2$ in integers. Put $M=(y^2-2)/x$. For **every** coprime pair $a,b$ with $b>0$ and $b^2-3a^2=c^2$ a positive square, set
$$
 T=ax-by,\qquad N=a^2x-2aby+b^2M.
$$
Then
$$
 \boxed{|T|<100 b^3|N|^2,\qquad |x|<10002 b^6 |N|^3.}
$$
In particular
$$
 |ax-by|^2\ge \frac{|x|^{4/3}}{10002^{1/3} b^2}-2b^2.
$$
This applies simultaneously to all these rational directions. There is no need to know which pair a point might choose. For example if $b^2|N|\le C|x|^{1/3-\eta}$ for even one such pair, $|x|<(10002C^3)^{1/(3\eta)}$ for $C,\eta>0$.

## Proof

The [elementary congruences](ORBITS.md) give $x$ even, $M$ odd. The determinant identity
$T^2-2b^2=Nx$ implies $N\ne0$. Write $J=|N|\ge1$ and choose $c>0$. Substitution in $z^2=x^2-3y^2+M$ gives
$$
 (bNz)^2=b^2 X^2-3(aX-NT)^2+N(a^2X-2aNT+N^2),\qquad X=T^2-2b^2.
$$
Take the polynomial part of the square root at infinity:
$$
 E=\frac{N(a^2c^2-3b^2N)}{2c^3},\qquad W=cX+3aNT/c+E.
$$
Direct expansion using $b^2=3a^2+c^2$ gives
$$
 (bNz)^2-W^2=LT+R,\qquad
 L=\frac{aN^2(9b^2N-2c^4-3a^2c^2)}{c^4},\qquad
 R=N^3-6b^4N^2/c^2-E^2 .
$$

**The extra factor of the level.** The integer
$$
 2c^3 W/N=2c^4 x+6ac^2T+a^2c^2-3b^2N
$$
is odd. Indeed $a,b$ cannot both be odd since then $c^2\equiv6\pmod8$. Consequently $c$ is odd, and $N\equiv b^2\pmod2$. The claimed parity follows. Hence
$$
 \big||bNz|-|W|\big|\ge J/(2c^3).
$$
Using only the denominator of $W$ would lose the factor $J$.

Suppose $|T|\ge100b^3J^2$. From $1\le c\le b$, $|a|<b$ we get
$$
 |E|\le 2 b^2J^2/c,\quad c^2|L|\le14b^3J^3,\quad
 c^2|R|\le11b^4J^4.
$$
Also $|W|\ge c T^2/2$ by subtracting $2cb^2+3bJ|T|/c+|E|$ from $cT^2$. Thus
$$
 JT^2/4\le c^2 |LT+R|\le14b^3J^3 |T|+11b^4J^4< JT^2/4,
$$
a contradiction. Dividing $|T^2-2b^2|$ by $J$ gives the bound on $|x|$, and the determinant identity gives the last inequality.

## What this buys for the Pell search

For an even exponent $n=2m$, take $b+a\sqrt3=(2+\sqrt3)^m$. Then $c=1$ and $h=6N$ in the notation of [the seed calculation](CUTS.md). Rational boosts of norm one also enter after clearing denominators. The bound says exactly how much an algorithm can pay for moving the direction. For odd exponents the corresponding direction has nonsquare discriminant. The proof also leaves open whether one witness must admit a sufficiently cheap split direction.

[both]: ../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/bothmatrices.tex
[gain]: ../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/matrixgain.tex
