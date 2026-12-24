# Simple primes on every fiber of the two test cubics

The [December calculation](December-14.md#what-the-bound-misses) charges both a gap and simple primes. We can drop the gap entirely for a height bound, including at equal factors. On the other test the primes must split in the moving quadratic algebra. Both conclusions hold on exceptional curves too.

## The estimate

Fix a finite set of primes $S$ including 2. Write $R(n)=\operatorname{rad}(|n|)$ and
$J(n)=\prod_{p\notin S,\ v_p(n)=1}p$. For either row put $X=|x|\ge1$ and $D=|L|/R(L)$.

| $F$ | $L$ |
| --- | --- |
| $6x^3+x^2+1$ | $x(6x+1)(1+9x)(1-18x)$ |
| $x^3-2$ | $x$ |

For every rational $0<\epsilon<1$ and **every** such integer $x$,
$$
 R(F)\gg_\epsilon D X^{2-\epsilon/2},\qquad
 J(F)\gg_{S,\epsilon} D^2 X^{1-\epsilon}.
$$
The constants are effective. In particular a supplied cap $J(F)\le B X^\theta$ with rational $\theta<1$ and positive integer $B$ gives an effective finite search by choosing $\epsilon<1-\theta$.

## Proof by a primitive triple

The [comparator solution](https://github.com/elliotglazer/diophantine-z-q/blob/main/comparator/solution.lean#L18-L32) calls [HeightBound.lean, lines 28–93](https://github.com/elliotglazer/diophantine-z-q/blob/main/src/HeightBound.lean#L28-L93). The useful step is to build one coprime sum, charge each prime once and retain the multiplicities on the height side. Its identity $243f^2+100k^2=\Delta^3$ requires its particular contact forms. Our fibers give different polynomials. We use [OpenAI effective abc, explicit_abc_bound](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/ABC/Effective/Main.lean) with a freely chosen increment. The comparator's fixed $1/11$ would lose too much in degree 732.

For the first row the critical values of $F$ are $1,244/243$. Choose
$$
 P(t)=t^{243}(244-243t),\qquad P'(t)=243\cdot244t^{242}(1-t).
$$
Then $P(1)=1$ and $P(t)-1=(t-1)^2 Q(t)$ with $Q\in\mathbb Z[t]$ of degree 242. The point of these exponents is that
$$
 F-1=x^2(6x+1),\qquad 244-243F=(1+9x)^2(1-18x).
$$
Set $A=P(F)$. The consecutive integers $A,A-1$ are nonzero for integral $X\ge1$ (here $|F|\ge4X^3$ and $|244-243F|\ge X^3$). Rearrange their difference into a positive coprime sum. Its largest entry is at least $X^{732}$, while
$$
 R(A(A-1))\le R(F)R(L)|Q(F)|\ll R(F)X^{730}/D.
$$
Indeed $730=4+3\cdot242$. All upper constants follow by summing absolute coefficients. Apply abc with $\delta=\epsilon/1464$. Since $732/(1+\delta)\ge732-\epsilon/2$, the first bound follows.

For the second row use $x^3=F+2$, again rearranging signs. The common divisor is at most two, so the largest primitive entry is at least $X^3/2$ and the radical at most $2R(F)X/D$. Take $\delta=\epsilon/6$.

Finally $R(F)^2\le |F|J(F)\prod_{p\in S}p$ prime by prime, and $|F|\le8X^3$. This proves the second bound. One may also exclude primes dividing any fixed polynomial $G(x)$ coprime to $F$ over $\mathbb Q$ by adding the prime divisors of the nonzero resultant to $S$.

## What the primes tell us

* On $yz(y+z)=F$, each counted prime belongs to exactly one of $y,z,y+z$, simply. It avoids all three differences among $y,z,-y-z$ since modulo an odd counted prime the triple is a permutation of $(0,t,-t)$ with $t\ne0$. Thus even the moving gaps cost nothing. One of the three factors carries at least $J(F)^{1/3}$ in these primes. In particular equal magnitudes of the two same-sign entries give $|F|=2a^3$ and $J(F)=1$, hence an effective bound. For bounded $x$, enumerate signed divisors of $F$. The level $x=0$ has odd right side and even left side.
* On $(3x-1)y^2+xz^2=F$, add 53 to $S$. A counted prime avoids $x(3x-1)$ since $27F\equiv-53\pmod{3x-1}$. Neither $y$ nor $z$ can vanish modulo it, since then both would and $p^2\mid F$. Consequently $-x(3x-1)=(xz/y)^2$ modulo $p$. The entire lower bound survives on split primes alone. This is a necessary test on $x$ before searching a fiber. For bounded nonzero $x$ the form is definite, and $x=0$ would give $y^2=2$.

The [surface theorem](specialized.tex#L10-L25) separates individual divisors off a closed exception. The [Pell reduction](../fiber166/SUPPORT.md#what-the-height-input-buys) also controls six readings there. Here we control a single product on every fiber. A large supply of split primes does not force a representation by the integral form. The first-point question still needs an upper restriction on this supply or another way to exclude large levels.
