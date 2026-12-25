# Comparing one and multiple obstructions

Use the progression and thresholds in the accompanying determinant note. Work only with triples avoiding inert primes through U. Every omitted triple has score zero. Give each position one label.

* 0 through 5 denote a clean position with that many distinct split marks above z. Six would have product exceeding 2X for X>32.
* 6 denotes exactly one inert factor with multiplicity, above z and at most V.
* 7 denotes any other position whose least inert factor is at most V.
* 8 denotes a position whose least inert factor exceeds V and is finite.

Write b_i for membership in {6,7}, B for their sum, F for the number of 8s and J for the number of 6s. The negative magnitude summed over all triples is
$$
N=\sum_t (1_{B>0} F + 1_{B\ge2} J).
$$
Indeed an 8 has just one inert prime and needs a middle hit elsewhere. A 6 already supplies a hit and needs one more. A 7 has zero trace. On triples with i clean write g for its label, b and c for the other two hit indicators. Then
$$
E_{mid}=2\sum_i\sum_{i\ clean}g(b+c-bc)-N.
$$
The subtraction of bc is exactly the correction for two other hits.

## A comparison with a centered remainder

For each i let bars denote means on its clean sample, skipping empty samples. Define
$$
R=2\sum_i\sum_{i\ clean}(g-\bar g)(b-\bar b)(c-\bar c).
$$
Then $E_{mid}=K-R$, where
$$
K=-N+2\sum_i\sum_{i\ clean}
[g(b+c)-\bar g bc-\bar b gc-\bar c gb+2\bar g\bar b\bar c].
$$
This follows by expanding the centered product and summing. K uses just the three two-position label tables and the joint obstruction table with clean labels merged. The latter is needed for N and for the conditional bc counts. In particular the missing inequality is a lower bound on R by $K-.037\mathcal H$. No independence assumption is used. Controlling K asymptotically is also required if bounding these separately.

## Exact obstruction to a marginal argument

Choose one distinguished coordinate written first, g positive and b,c labels 6 or 7. Subtract one unit from each of
$$
(g,0,0), (g,b,c), (0,b,0), (0,0,c)
$$
and add one to each of
$$
(0,0,0), (0,b,c), (g,b,0), (g,0,c).
$$
Do this only when the four source cells are positive. Deleting any coordinate gives identical multisets on both sides. Merging clean labels also gives identical multisets. Thus K, all obstruction counts and the entire negative score are fixed. The one-obstruction score increases by 4g and the two-obstruction score decreases by 2g. The total increases by 2g. This is a nonnegative integer table modification, not a construction of new consecutive integers. It cannot disprove the arithmetic conjecture. It tests whether the aggregate information alone certifies the desired comparison.

## Reproduce

From compare/ use a 64-bit C++17 compiler and Python 3.11 or later.

```sh
g++ -O3 -std=c++17 det.cpp -o det
python3 run.py > rerun.csv
diff -u cells.csv rerun.csv
python3 test.py
```

The first output block gives X, actual sum, increase and modified sum. The second computes K and R using rational arithmetic before display. The code checks nonnegativity, all three label pair tables, the merged joint table and the score change. The progression is t congruent to 3 modulo 108. The artificial tables are used solely to test the proposed inference.

At X = 10^10 the actual score is 167902, K is approximately 162763.057 and R is approximately −5138.943. The modified table gives 3310902 with exactly the same K. The target threshold is approximately 946153. Thus the actual marginal data at this X do not imply the target among nonnegative tables. This says nothing about realizability of the modified table under the determinant equations or about the asymptotic size of R.
