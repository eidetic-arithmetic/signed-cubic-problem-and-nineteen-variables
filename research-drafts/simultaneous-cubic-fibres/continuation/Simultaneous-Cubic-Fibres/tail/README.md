# First inert divisor of the other two shifts

Use the extracted archive root and Python 3.10 or newer with its standard library. The C++17 enumerator uses the GCC or Clang unsigned 128-bit integer extension. Reproduce the results with

```sh
python3 tail/verify.py > bounds-run.txt
diff -u tail/results.txt bounds-run.txt
g++ -Wall -Wextra -O3 -std=c++17 tail/tail.cpp -o tail-run
./tail-run 10000 100000 1000000 10000000 100000000 1000000000 10000000000 > rerun.csv
diff -u tail/tail.csv rerun.csv
python3 tail/check.py
```

The script verify.py uses directed rounding and the sibling advance/certificate.py. The decimal margin display is approximate. All comparisons for the bounds are made with integers or fractions. This checks numerical inequalities only.

The count is for t congruent to 3 modulo 108 in (X,2X]. Integers from 100 through 10^10 are supported as X. The regions are L for X^(1/16) < Q <= X^(7/50), R for X^(7/50) < Q < infinity, and T for their union. R includes the upper endpoint range of the proof. Each Q is the least inert prime of either other position. The positive column counts split marks with weight two. Negative marks are given in absolute value. The last four fields split both masses by the number of other positions with an inert divisor. T rows report the exact inequality test, with 1 indicating success. H and ratio use floating point for display and may differ in their last digits.

The script check.py uses the packaged data, including the earlier line2/components.csv, and repeats the 10^7 calculation by trial division. It does not need the C++ executable. Compile tail/first-hit.tex twice with pdflatex. Supporting notes are included for the analytic inputs.
