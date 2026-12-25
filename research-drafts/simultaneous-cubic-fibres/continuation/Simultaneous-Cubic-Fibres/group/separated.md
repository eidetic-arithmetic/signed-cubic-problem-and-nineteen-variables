# Separated prime scales and the full middle sum

Supplement to determinant.pdf. Use its notation throughout. All statements concern the progression in that note. The target remains open here.

## Eliminate the residual divisor sums together

For either candidate list on page 4, summing the short and long terms together gives exactly $1_{R=1}$ by Möbius inversion. Even individually the long terms admit a useful restriction. For $R>1$, choose any prime $r\mid R$. Then

$$
\sum_{d\mid R,\ wd>D}\mu(d)
=-\sum_{d\mid R/r,\ D/r<wd\le D}\mu(d).
$$

Pair the two choices for including $r$. This remains true with the common strip exclusion $wR>D'$. Choosing the smallest prime minimizes the logarithmic width. In particular, if $w\le D$ and every prime of $R$ exceeds $D/w$, the sum equals $-1$ regardless of the number of those large primes. Its contribution for an inert mark is positive. Thus simply discarding large divisors on sign grounds fails.

Instead restore the full sums, including the square correction. Discard triples hit at or below $U$ since the hit position then has zero trace weight and blocks both others. Of the remaining positions let

* $B$ count those with least inert divisor at most $V$,
* $F$ count those with least inert divisor above $V$ but finite,
* $J$ count positions among the $B$ with exactly one inert factor counted with multiplicity, above $z$,
* $G$ count distinct split prime marks above $z$ on clean positions, summed over those positions.

Then the exact score is

$$
1_{B>0}(2G-F-1_{B\ge2}J).
$$

Indeed each clean position needs another position supplying a middle hit. Each of the $F$ positions has only one inert factor since $V^2>2X$ for large $X$. Each of the $J$ needs a second middle position. Every other obstructed position has zero trace weight. This proves the formula without selecting a scale for either prime. Write $D_0=B+F$. For $D_0=1$ the score is nonnegative, for $D_0=3$ nonpositive. For $D_0=2$ with $B=2$ a single split mark on the remaining position cancels at most two negative marks exactly when both are present. More generally the score there is $2G-J$.

## A two-dimensional bound away from equal prime scales

For actual marks in the original middle sum write $P=\max(p,q)$, $Q=\min(p,q)$, $a=n_h/P$ where $h$ is the index carrying $P$. Put $u=\log_X a$, $v=\log_X Q$. For any fixed polygon $K$ with $1-u-v\ge\rho>0$, the absolute mark mass satisfies

$$
\limsup_{X\to\infty}\frac{1}{\mathcal H}
\sum_{(u,v)\in K}|\chi(p)|
\ll_m \iint_{K\cap\{u>0,\ v\ge .14\}}
\frac{du\,dv}{u^{1/3}v(1-u-v)^{5/3}}.
$$

This works even when the smaller prime is below the square root. In particular the mass in a band of width $\delta$ around a fixed positive log ratio $\log_X(P/Q)=c$, with $\delta<c/2$, is $O_m(\delta c^{-5/3})$ in normalized limsup.

To prove it note that every contributing triple avoids inert primes through $U$. Thus $a$ avoids them too, even if it is not fully clean. Fix $a,Q$ and the indices. The determinant forces $aP$ into a single nonzero residue modulo $Q$, so $Q\nmid a$. Dropping the fixed progression costs only a constant depending on $m$. The line has length $O(N)$ with $N=X/(aQ)$. Sieve the variable $P$ to $N^{.01}$ at level $N^{1/4}$. For a noninert prime exclude the root for primality. For an inert prime outside $M$ exclude also the two other positions. These are three distinct roots since the prime does not divide $a$ and the shifts differ by at most two. The sieve primes are smaller than $Q$ and $U$. The dimension is $1+2/3$, giving

$$
\ll_m N/(\log N)^{5/3}+N^{1/4+o(1)}.
$$

The error is uniformly absorbed for fixed $\rho$. The other index assignments have bounded multiplicity. The harmonic sum of allowed $a$ in a fixed exponent interval $I$ is bounded by
$O_m(1+(\log X)^{2/3}\int_I u^{-1/3}du)$
by partial summation of the upper sieve count through $\min(U,x^{.01})$ at counting height $x\le2X$. For $Q$ use prime Mertens on fixed exponent intervals. Summing first on rectangles and refining gives the integral, since the axis singularity is integrable. For the band use $1-u-v=\log_X(P/Q)+O(1/\log X)$ and integrate first in $v$.

This upper estimate controls concentration. It loses the trace sign. Even a bounded density on every compact separated region does not compare the two Frobenius classes there.

## Reproduction

From the group directory run

```sh
g++ -O3 -std=c++17 det.cpp -o det
python3 run.py > rerun.csv
diff -u counts.csv rerun.csv
python3 check.py
```

Use Python 3.11 or later. The checker compares with the seven totals on page 6 of the accompanying note. The column bad is $D_0$. The raw columns precede cancellation within each triple. Negative columns are magnitudes. The program uses the same segmented factorization as the earlier note and a different summation algorithm.

At $10^{10}$ the three signed totals in increasing order of obstruction count are 17,626,484, −6,169,037 and −11,289,545. The last two offset all but 167,902 of the first. A proof still needs a uniform comparison of these totals to within $0.037\mathcal H$ on the upper side. The numerical observation gives no such asymptotic guarantee.
