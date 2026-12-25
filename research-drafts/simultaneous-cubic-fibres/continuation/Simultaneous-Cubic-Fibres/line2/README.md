# The distinguished cubic line 2

From the extracted archive root, run

```sh
python3 line2/bounds.py
g++ -std=c++17 -O3 -Wall -Wextra line2/marks.cpp -o marks
./marks 10000 100000 1000000 10000000 100000000 1000000000 10000000000 > rerun.csv
diff -u line2/components.csv rerun.csv
python3 switch/check.py 10000000
```

Use Python 3.10 or later, GCC supporting __uint128_t and a 64-bit system. Compile line2/line-two.tex twice with pdflatex. Keep the sibling advance directory for the bounds script. The earlier fixed-spacing and prime-switch notes supply the analytic inputs. The numerical bounds script verifies the rational inequalities only. Its second and third output columns for each cutoff are scaled by 10^15.

The C++ program accepts one or more X from 100 through 10^10. Every row is a fresh interval X < t <= 2X with t = 3 modulo 108. Columns z and inputs give floor(X^(1/5)) and the progression size. C is the strict count, S1_i counts the single simple inert obstruction above z at position i, K_i counts distinct large split marks on clean triples there, and Z2 sums twice K_i minus S1_i. H and Z_over_H are displayed using floating point, which may vary in the final digits. The pass bit uses exact rational comparison with -27/1000. Z10 and Z16 implement the two truncated tests. The final three columns carry a factor of 25 and sum to 25 Z2. The companion Python check uses a different algorithm and substantial memory, so use it only on small cases.

All data are for strict avoidance in the stated progression. They do not count the whole local acceptance set. No repository access is needed.
