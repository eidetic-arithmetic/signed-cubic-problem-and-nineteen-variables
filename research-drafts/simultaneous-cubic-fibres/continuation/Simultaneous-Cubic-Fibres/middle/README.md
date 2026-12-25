# Middle-prime experiment

From the archive root use Python 3.11+ (standard library) and GCC with unsigned 128-bit support.

```sh
g++ -std=c++17 -O3 -Wall -Wextra middle/mid.cpp -o middle/mid
python3 middle/run.py > rerun.csv
diff -u middle/refined.csv rerun.csv
python3 middle/check.py
```

The wrapper supplies the required upper cutoff to the C++ executable. Use the wrapper, since the executable expects paired arguments. The wrapper uses high precision logarithms. The independent check certifies the cutoff for every sampled X by rational series bounds, checks the sums against the previous combined table, and uses trial division on the four smallest samples. Ratios and H use floating point only for display. Compile middle/middle-primes.tex twice with pdflatex.

All observations use integers t congruent to 3 modulo 108 with X < t <= 2X. The sampled X run from 10^4 to 10^10. The trace sums use the strict subfamily conventions in the note. In each row fail_count = 0 denotes the aggregate. Values 1, 2, 3 split the same aggregate by the number of positions that have at least one inert divisor. The negative_abs column counts the absolute negative weight, so net = positive - negative_abs.

| Range | Condition on the least inert prime q at either other position |
|---|---|
| A | X^0.14 < q <= X^0.2 |
| B | X^0.2 < q <= sqrt(X) |
| C | sqrt(X) < q <= X^0.9999999 |
| D | X^0.9999999 < q < infinity |
| M | Middle sum, A+B+C |
| L | Middle sum restricted to q <= sqrt(2X) |
| R | Middle sum restricted to q > sqrt(2X) |
| H | Part of R with marked p > sqrt(2X) |

The last three rows overlap with M. The signed inclusion-exclusion remainders of the research note are not separately estimated by these counts. The companion PDFs and earlier certificate files provide the preceding reductions. No repository access is needed.
