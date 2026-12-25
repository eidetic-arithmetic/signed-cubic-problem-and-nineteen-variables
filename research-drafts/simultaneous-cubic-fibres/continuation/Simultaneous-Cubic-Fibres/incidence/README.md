# Clean positions and the upper bound

Run from the Simultaneous-Cubic-Fibres directory with Python 3.11 and GCC.

```sh
python3 direct/verify.py
g++ -O3 -std=c++17 incidence/counts.cpp -o incidence/counts
incidence/counts 10000 100000 1000000 10000000 100000000 1000000000 10000000000 > rerun.csv
diff -u incidence/counts.csv rerun.csv
python3 incidence/check.py
```

The segmented sieve adapts line2/marks.cpp. All positions must avoid inert primes through the fifth root. F and P count clean positions and unordered pairs of clean positions with multiplicity across triples. D counts triples with exactly one clean position. R counts those with two clean positions and at least two inert factors counted with multiplicity in the third. K counts distinct split marks above the fifth root on wholly clean triples. The checker prints X, 2P minus F and the signed endpoint correction. It cross-checks line2 and middle, and checks the arithmetic using the upper multiplier from direct/verify.py. The asymptotic constants do not assert finite endpoint inequalities.
