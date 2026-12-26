# All heights in a tangent strip on the product cubic

## The exclusion

Let $yz(y+z)=6x^3+x^2+1$ in integers. In any order take two of $y,z,-y-z$ and call them $y,z$ again. Then
$$
 |8y+5z-18x-1|>10^6,\qquad
 |2y-z|>\max\{1.5\cdot 10^9,\tfrac12 |x|^{3/5}\}.
$$
There is **no height ceiling**. We use the [earlier both-sign computation](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/signed-search/README.md#both-signs-through-a-trillion) for $|x|\le 10^{12}$. The [new computation](scan.txt) applies to the entire remaining strip, including arbitrarily large values of all three coordinates.

The linear form is the tangent at $[1:1:2]$ on the boundary $yz(y+z)=6x^3$, shifted by one. The [moving ratio calculation](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/six-inventions/49-ratios.md#492-the-tangent-coordinate) gives its natural coordinates and an explicit square-root separation. The [moving-plane argument](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/moving-plane-independent-audit/Moving-Plane-Audit-and-Extensions.md#83-rational-endpoint-targets-on-the-second-benchmark) reaches stronger asymptotic rates near the rational point. Here an elementary factorization gives small numerical constants and a scan in which the tangent strip can be exhausted without a general integral-curve solver.

## Two integral factors

Set
$$
 u=18x+1,\quad d=8y+5z-u,\quad j=2y-z,\qquad H=|u|,\quad D=|d|,\quad J=|j|.
$$
Throughout the new argument $|x|>10^{12}$, so $H>18\cdot10^{12}$. The identity
$(u+d)^3-21(u+d)j^2+20j^3=u^3-3u+974$ gives
$$
 3du^2+3(d^2+1-7j^2)u+d^3-21dj^2+20j^3-974=0.       \tag{1}
$$
If $d=0$, then $7j^2-1$ divides $20j^3-974$, hence also $20j-6818\ne0$. Thus $J\le 32$ and (1) contradicts the lower bound on $H$.

Define
$$
\begin{aligned}
 v&=3087ud+400d^2+2940dj-21609j^2+3087,\\
 w&=d(3087u+2687d-2940j),\\
 Q&=21609j^2-5880dj+2287d^2-3087,\\
 A&=6723780d^2-9075780,\\
 B&=-2101723d^3+8294769d+3093933402.
\end{aligned}
$$
Then
$$
                  w-v=Q,\qquad vw=d(Aj+B).                  \tag{2}
$$
Indeed the difference between the two sides of the product is $3\cdot1029^2d$ times the left side of (1). To find these factors, take the discriminant of (1) in $u$. Its leading term in $j$ is $441j^4$. Subtract the square of $Q/1029$ to cancel the three highest powers. The remainder is linear. Retaining both choices of sign in the difference of squares gives (2).

## The smaller factor

Suppose $H>18\cdot10^6 D$, automatic when $D\le10^6$. We claim
$$
 J>\sqrt{DH/8},\qquad
 1\le \min(|v|,|w|)\le315 D^3/J.                         \tag{3}
$$
Otherwise for the first inequality we would have $J/H\le1/12000$. Dividing the bound in (1) for $3DH^2$ by $DH^2$ gives
$$
 3\le \frac{3(D^2+1)}{DH}+\frac{21}{8}
 +\frac{D^2}{H^2}+\frac{21D}{8H}
 +\frac{20}{8\cdot12000}+\frac{974}{DH^2}<2.63 .
$$
Hence $J>1500D$ and $J>1.5\cdot10^6\sqrt D$. These give
$$
 Q>21605J^2,\qquad 2352000D^2\le |A|\le6723780D^2,\qquad
 |B|<3500D^2J.
$$
For the last estimate use the first bound on $J$ for the cubic term and the second for the other terms. In particular $vw\ne0$. The larger factor has magnitude at least $Q/2$, so the smaller is at most $624D^3/J<J^2$. The larger now has magnitude greater than $21604J^2$, proving (3). It follows that
$$
                       H<793800D^5.                         \tag{4}
$$

## Exhausting the strip

For $1\le D\le10^6$ there are just two searches.

* If $|w|\le|v|$, then $J>H$. In fact $J\le H$ would give $|w|\ge D(147H-2687D)>146DH$, contradicting (3). Hence $0<|w/d|\le315D^2/J<17.5$. Test the nonzero integers $w/d$ between $-17$ and $17$.
* If $|v|\le|w|$, then $0<|v|<21D^{5/2}/100000$. Use the slightly wider interval $|v|\le \lfloor21D^2\lceil\sqrt D\rceil/100000\rfloor$.

For either $s=-w$ in the first case or $s=v$ in the second, (2) gives $s(s+Q)=d(Aj+B)$. Thus test all integer roots of
$$
 21609s j^2 -d(5880s+A)j
 +s(s+2287d^2-3087)-dB=0.                                 \tag{5}
$$
The leading coefficient is nonzero. Recover $u$ from the selected factor, $x=(u-1)/18$, $y=(u+d+5j)/18$ and $z=2y-j$. Require integrality and the original equation.

### Keeping the same local triple

Reduction modulo nine gives $y,z\equiv1\pmod3$. Write $y=1+3e$, $z=1+3f$ and
$$
 t=d/3=4+8e+5f-6x,\qquad j_0=-11(d+1),\qquad
 j=j_0+18r,\quad r=8+15e+9f-11x.
$$
In particular $w/d\equiv3087+2687d-2940j_0\pmod{2646}$. Put
$$
 v_0=3087d+400d^2+2940dj_0-21609j_0^2+3087.
$$
Direct expansion gives $v=v_0+7938n$, where
$$
 n=21xt+20tr+1078(3t+1)r-882r^2 .
$$
For each listed modulus $p$ in [tangent.cpp](tangent.cpp), tabulate the pairs $(t,n)\bmod p$ obtained from **one** triple $(x,e,f)\bmod p$ obeying the original equation. These are integer polynomials even at primes dividing 7938. Reject a candidate only if its pair is absent at some modulus. In a word numbered $i$, bit $b$ represents $n=64i+b$, including for negative $i$. Each table therefore repeats after $p$ words. The two end words are trimmed explicitly.

The quantities for (5), its discriminant, square roots, recovery and substitution use GMP integers. The remaining signed arithmetic fits 64 bits. In particular $|j_0|\le11000011$, $|v_0|<2.7\cdot10^{18}$, the scan radius is at most $2.1\cdot10^{11}$ and $|7938n|<2.8\cdot10^{18}$ on all tested entries. Table inputs are below 104 and the displayed polynomials for $t,r,n$ stay below $10^{11}$ in magnitude there. The bit operations use unsigned 64-bit words.

### Replay

Run in this directory with the repository environment active. Split the computation into twenty independent pieces for the shared queue.

```sh
g++ -O3 -march=native -std=c++17 tangent.cpp -lgmpxx -lgmp -o /tmp/u3tangent
for lo in $(seq 1 50000 1000000)
do
    leancap-run /tmp/u3tangent "$lo" "$((lo+49999))" || exit 1
done > /tmp/u3-replay.txt
diff -u scan.txt /tmp/u3-replay.txt
leancap-run python3 -B check.py
```

The [twenty intervals](scan.txt) left 7,660 exact tests from $v$ and 7,558 from $w$. No test yielded a point. [Independent identities and controls](check.py) check the factorization and the congruence formulas on integer grids. The script changes the constant term of the original equation to $7,13,-5$ in temporary builds and widens the interval to include supplied points. Both signs in (5) recover all 15 controls.

## Consequences and limit

We have $D>10^6$. When $H\le18\cdot10^6D$ the bound (4) follows at once as well. For $J\le H/1000$, put $T=u+d$. The cubic identity first gives $|T|<2H$ by comparing the cubic and lower terms. Since $T^2+Tu+u^2\ge3H^2/4$,
$$
 D\le\frac{42HJ^2+20J^3+3H+974}{3H^2/4}<H/1000.
$$
Using $|T|\le1.001H$ and $T^2+Tu+u^2>2.99H^2$ now gives $D<8J^2/H$ for $J\ge2$. The same identity rules out $J\le1$ since $D>10^6$. Hence $J>1.5\cdot10^9$ and $J>\tfrac12|x|^{3/5}$ by (4) and $H\ge17.99|x|$. Both bounds are immediate if $J>H/1000$. Permuting the three signed entries preserves the equation since their product is $-6x^3-x^2-1$.

A point away from these six strips can have $D$ of order $H$ in every order. The argument does not bound that region or decide existence.
