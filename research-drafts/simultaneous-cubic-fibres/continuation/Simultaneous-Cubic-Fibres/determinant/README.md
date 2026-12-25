# Determinant and alternating sums

Read determinant.pdf alongside the supporting notes in the archive. From the archive root use a 64-bit C++17 environment and Python 3.11 or later.

```sh
g++ -O3 -std=c++17 determinant/det.cpp -o determinant/det
python3 determinant/run.py >rerun.csv
diff -u determinant/counts.csv rerun.csv
python3 determinant/check.py
```

The seven intervals are (X,2X] with t congruent to 3 modulo 108. The CSV columns positive and negative_abs for residuals refer to contributions after combining subsets per candidate. H and ratio are rounded display columns. Platform rounding may affect their last digits. The sharp divisor cutoffs use integer powers. The upper endpoint V uses a checked high-precision logarithmic comparison. The checker reads the archived counts, compares with middle/refined.csv, and separately enumerates subsets through X=10^6. The full middle sum is H2 + L + R + repeated. grouped is a second evaluation of H2 and equals b1 + b2plus.

The advance and tail folders contain numerical certificates for earlier reductions. The cubic folder is the separate original symmetric local acceptance experiment, with its own README. No finite check certifies the proposed asymptotic inequality.
