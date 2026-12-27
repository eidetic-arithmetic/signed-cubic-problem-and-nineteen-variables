# The leading term after pooling every cubic substitution

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [The theorem](cubic-selections.md#what-is-counted) · [Heights and the exceptional curves](selection-heights.md#what-about-the-exceptional-curves)

## The series

Use the primitive integral coefficient vectors of [(1)](cubic-selections.md#the-surface-of-coefficients), choosing the sign so that $s>0$. Call one such vector $v$, of size $M$. Put $F_i(x)=x^3-6h_0x+d_i$. Write $\mathcal V$ for all vectors and $\mathcal V_*$ for those having no zero pair $(b_i,c_i)$. At a nonzero pair the associated trace-zero element generates $K$, so these latter vectors are exactly the original selections up to rational affine changes of parameter. A zero pair forces $h_0=0$ and fixes the ratio between the cubes of the other two active coordinates. Thus there are just finitely many vectors outside $\mathcal V_*$.

Fix either no progression or $t\equiv3\bmod108$. Let $p_v$ be the periodic density of integers $x$ giving an integer $t=F_0(x)/s$ in the requested progression. The period $108s$ suffices. If an inert prime $p>3$ divides $s$, there are no such integers. Indeed $p$ would divide all three $F_i(x)$, hence $x$ and every $b_i,c_i$ by the field norm modulo $p$. This contradicts primitivity. Therefore every integer output passes the test of valuations divisible by three at the inert primes, by the norm formula. For $v\in\mathcal V_*$ let $p_v^*$ also require no inert factors at all. Provided $p_v>0$, the only extra exclusions are $p\nmid x$ for the inert primes dividing both entries of some pair. This is periodic with period at most $108s M^3$. For $p_v=0$ take $p_v^*=0$.

The constants in the theorem are
$$
             c=\sum_{v\in\mathcal V}s^{1/3}p_v,\qquad
             c_*=\sum_{v\in\mathcal V_*}s^{1/3}p_v^* .             \tag{15}
$$
They converge with a power saving in the cutoff on $M$. In fact for any fixed $v$ the number of arguments producing $3<t\le X$ is $s^{1/3}p_v X^{1/3}+O_v(1)$ by cubic growth and periodicity. Hence $s^{1/3}p_v$ is bounded by the coefficient of $X^{1/3}$ in [(9)](selection-heights.md#what-integrality-buys-at-every-prime) by sending $X$ to infinity at this fixed base point. That bound was summed on the whole base, including the projections of exceptional curves. The same majorant applies to $p_v^*$. The extended example of [the theorem](cubic-selections.md#what-is-counted) gives $c>0$. Any single qualifying integer from an original selection gives $p_v^*>0$ by periodicity and hence $c_*>0$.

## Uniform overlaps

Take $H=X^{1/500}$ and consider $M\le H$. There are $O(H^6)$ such vectors and $1\le s\ll H^3$. For either period test the count for a single vector differs from its main term by $O(H^6)$ uniformly. Indeed the interval $0<x\le(sX)^{1/3}$ agrees with the required real range up to length $O(H)$ in a bounded number of intervals by the coefficient bounds. Outside $|x|\ll H$ only the positive tail can contribute and the polynomial is increasing there. This also bounds the cost of duplicate outputs within one vector.

For two distinct vectors use primes on the notation of the second vector and let $\alpha=(s'/s)^{1/3}>0$. Common outputs have
$$
                    F'_0(y)=\alpha^3 F_0(x),
              \qquad |x|,|y|\ll H X^{1/3}.
$$
For $|x|\ge H$ first $|y|\ll H|x|$ by the cubic equation. Then
$$
                       |y-\alpha x|\ll H^7/|x|.                  \tag{16}
$$
Indeed the difference of cubes is $O(H^5|x|)$ and the remaining quadratic factor is $\gg x^2/H^2$.

If $\alpha$ is rational its denominator is at most $s$, so (16) gives $y=\alpha x$ beyond $O(H^{10})$. This cannot give an identity. An identity would give $F'_i(\alpha x)=\alpha^3 F_i(x)$ for all three shifts. Each nonzero pair is determined by its monic cubic since the non-Galois field $K$ has just one root of that irreducible cubic in $K$. Zero pairs are determined as well. Thus the primed vector would be $\alpha$ times the first, impossible by primitivity and the sign convention. The remaining polynomial on that line has at most three zeros.

If $\alpha$ is irrational, then for integers $r\ge1$ and $m$,
$$
                       |\alpha r-m|\gg H^{-5}r^{-2}.
$$
For $|m|\ll Hr$ this follows by taking cubes and using $|s'r^3-sm^3|\ge1$, and outside that range it is immediate. Distinct possible $x$ in a dyad $D\le |x|\le 2D$, $D\ge H$, are therefore separated by $\gg H^{-6}\sqrt D$ using (16) twice. Summing the spacing bound over dyads gives $O(H^7 X^{1/6}+\log X)$ common outputs. For a fixed argument only one output is counted.

Consequently even the sum of all pair overlaps is
$$
                O\big(H^{12}(H^{10}+H^7 X^{1/6}+\log X)\big)
                            =O(X^{1/3-\eta_0})
$$
for some $\eta_0>0$. The union through $H$ has the asymptotic from (15), with a power saving, by the two elementary inclusion-exclusion bounds and the power tail of the series.

## Recovering the union

For the extended class the [height proof](selection-heights.md#what-about-the-exceptional-curves) shows that this already counts every output up to a power-saving error. The finitely many exceptional cubic polynomials are themselves in the extended class and have fixed primitive representatives, so they are included for large $X$.

For strict outputs of the original class, exceptional cubic polynomials without a cube shift are again included. For any remaining exceptional polynomial a shift is a rational constant times a cube. In its fixed primitive representation the argument is integral of size $O(X^{1/3})$. Every inert prime outside a fixed finite set dividing that argument would divide the shift. The number of such arguments passing strict avoidance is $O(X^{1/3}/(\log X)^{1/3})$ by the upper sieve for one excluded class at the inert primes, or the fixed-field [one-site mean](../../Arithmetic-Records.tex#L652). This proves the second assertion without assuming that the exceptional polynomial was an original selection. It finishes the [theorem](cubic-selections.md#what-is-counted). $\square$

A positive strict constant would require one primitive vector with a nonempty periodic test. Its existence is separate from this count. Even a positive answer could only supply order $X^{1/3}$ from the entire class examined here.
