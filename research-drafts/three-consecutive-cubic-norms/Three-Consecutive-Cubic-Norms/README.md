# Three consecutive cubic norms

Use a 64-bit C++17 compiler with unsigned 128-bit arithmetic and Python 3.11+. From this directory run

```sh
g++ -std=c++17 -O3 -Wall -Wextra counts.cpp -o counts
./counts 10000 100000 1000000 10000000 100000000 1000000000 10000000000 > rerun.csv
diff -u counts.csv rerun.csv
python3 check.py
```

Each row restricts X < t ≤ 2X to t congruent to 3 modulo 108. The three reduced shifts are 36u+1, 54u+1 and 108u+1 for t=108u+3. The omitted factors 3,2,1 have unique ideals. Strict mode forbids all inert divisors and full mode allows multiplicities divisible by three. N counts survivors through z=floor(X^(1/s)). Among survivors F counts successful positions and P counts successful unordered pairs with all primes tested. D1 counts exactly one successful position. C counts three successes. The score is 2P−F. ideal_triples sums the product of the three ideal counts on the successes counted in C.

The checker refactors through X=10^6 by trial division, compares the seven strict fifth-root rows against the first paper and checks the identities on all 56 rows. This is a finite experiment. The companion TeX file is one directory above.
