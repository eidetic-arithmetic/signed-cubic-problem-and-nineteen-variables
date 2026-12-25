# Local acceptance on three consecutive cubic fibres

This is a standalone companion to the research note. All intervals include both endpoints. The target is minus the integer-valued polynomial t(t-1)(t-2)/6. The three zero targets count as accepted. The computation makes no assertion of a common integral witness.

## Reproduce the main table

Use a 64-bit system, a C++17 compiler and Python 3.10 or later. No third-party Python packages are needed. From the extracted directory, run

```sh
g++ -std=c++17 -O3 -Wall -Wextra -pedantic enumerate.cpp -o enumerate
./enumerate 10000
./enumerate 1000000000 > rerun.csv
cut -d, -f1-12 counts.csv > expected.txt
cut -d, -f1-12 rerun.csv > actual.txt
diff -u expected.txt actual.txt
python3 verify.py
python3 certificate.py
```

The only floating-point column is the final Haar reference, whose last digits can vary by platform. Keep the supplied counts.csv for the checks. The included checks.txt records the two Python runs. The full main run needs about 2.2 GB RAM. A smaller bound uses roughly proportional memory. The default is one million, and the supported interval is 3 through one billion. A run emits the requested bound and smaller powers of ten from 100. For a pointwise trace use e.g. `./enumerate 10000 dump` (up to one million). Fields are magnitude n, a mask with bit 0 for passing at 2 and bit 1 for passing at 3, smallest tested cutoff detecting an inert failure (0 if none), indicator of no inert divisor, and number of distinct failing inert primes. Cutoffs are pooled across the run's checkpoints. The trace omits n=0,1.

## Independent full-range audit

The auxiliary C++ program needs GCC or Clang with the unsigned 128-bit integer extension. It uses a smallest-prime-factor recurrence and tests the binomial coefficient directly. Run it separately with at least 3.1 GB RAM for the largest bound.

```sh
g++ -std=c++17 -O3 -Wall -Wextra audit.cpp -o audit
./audit 1000000000 > audit-rerun.csv
diff -u audit.csv audit-rerun.csv
awk -F, 'BEGIN {print "X,through31,full"} $2 == 31 {print $1 "," $6 "," $7}' counts.csv > selected.csv
diff -u selected.csv audit-rerun.csv
```

The two C++ programs share the mathematical criteria for primes. The Python verifier instead searches for cube roots directly at small bounds. It compares every magnitude from 2 through 100004, then independently counts the signed intervals at the decimal checkpoints through 10000. It also enumerates the binary cubic images at every power through 4096 and 6561. The finite checks are separate from the proof by lifting.

## Reading counts.csv

| Column | Meaning |
| --- | --- |
| X, z | Signed bound and inclusive prime cutoff |
| pass2, pass3 | Marginal counts at 2 and 3, respectively |
| both | Count passing both exceptional tests |
| accepted | T(X,z), including the exceptional tests |
| full | N(X), with every prime tested |
| strict_nonzero | Nonzero targets passing at 2 and 3 with no inert divisor at all |
| tail1, tail2, tail3plus | Among cutoff survivors, counts failing at exactly one, exactly two or at least three larger primes |
| tail_sum | Total number of distinct failing primes summed over cutoff survivors |
| haar | Fixed-cutoff limiting density P(z), evaluated numerically |

Every row satisfies accepted = full + tail1 + tail2 + tail3plus. Divide counts by 2X+1 for densities. The rows with z=X+2 are exact full tests. The other cutoffs include 31, integer roots of orders 2 through 8 (clamped to at least 3), and the integer part of X^(4/9). All thresholds and sieve decisions are calculated with integers. Duplicate cutoffs appear only once.

## Proof certificate and note

The independent integer calculation in certificate.py verifies the integral gap in Proposition 1. It requires no data files. The PDF source is cubic-fibres.tex. Build it with two passes of pdflatex on a standard TeX Live installation. The manuscript is referenced by link and blob identifier in the note. No repository checkout or changes are needed.
