# Finite replay — December 25, 2026 (UTC)

The 29 feasible original scripts were inspected and freshly executed with assertions enabled using Python 3.12.16/SymPy 1.14. Where needed, script-local dependencies (colors, jets, visible, unsigned, shortshifts, check_threecuts) were loaded from the exact supplied source text in memory. The verification tests numerical and finite identities rather than general mathematical implications or completeness of the global search. The source tree and exact PDF match the archived Git object identities. No fresh TeX build or complete proof audit is claimed.

## check_cartier.py
Exit 0.
```
Both rational changes of parameters checked through order 14
24 central coefficients checked, including the second step mod 25 and 121
```

## check_chains.py
Exit 0.
```
3 1 [(2, (1,))]
3 2 [(4, (2, 1)), (5, (2, 2))]
4 1 []
4 2 [(3, (1, 1))]
4 3 [(5, (2, 1, 1)), (7, (2, 2, 2))]
Full chain [(19, (6, 6, 3, 3))] last multiplicities [(4, 4, 2, 1), (5, 2, 2, 2)]
```

## check_colors.py
Exit 0.
```
2025 triples, 866 short recoveries, 201 levels checked
```

## check_comparison.py
Exit 0.
```
Both seed fibers and discriminants checked
1225 mixed Smith matrices checked
1000 local orders and 27000 curve margins checked
5000 initial doublings and 20000 stopping bounds checked
```

## check_descent.py
Exit 0.
```
Smooth quartic, line equations and non-torsion test polynomial verified.
31 [6, 7, 23] 28 [1, 5, 25] 39
211 [26, 83, 137] 80 [59, 170, 193] 183
```

## check_digitgaps.py
Exit 0.
```
491254 signed digit tests agree, including both ends of each block.
64 lifts of a nonrational 7-adic root verified at slope 3/8.
63 translated singleton boxes and alternating expansions checked.
```

## check_frame.py
Exit 0.
```
240 changes, including 120 with three equal multipliers
82115 triples certified by three positive supports
64-term criterion and centered decoding on three synthetic inputs
```

## check_freeoptimizer.py
Exit 0.
```
scale 10000003115 output 0 input 0 difference 0
scale 10000003115 output 0 input 1 difference 1
scale 10000004004 output 1 input 1 difference 0
scale 10000004004 output 1 input 2 difference 1
scale 30000000580 output 2 input 2 difference 0
scale 30000000580 output 2 input 3 difference 1
scale 50000001265 output 3 input 3 difference 0
scale 50000001265 output 3 input 4 difference 1
```

## check_jets.py
Exit 0.
```
1154 primitive normals and 5770 corrections passed
10 translated cubic charts passed through total degree 8
```

## check_jointdegree.py
Exit 0.
```
21 exhaustive boxes with both objectives, 375 reverse chains
```

## check_level_rows.py
Exit 0.
```
Discriminants, resultant, bad primes, approximations, 2500 levels and three sign rows passed.
```

## check_multiplier.py
Exit 0.
```
600 factorial divisibility checks, 554 with shared factors
42 exact decodings in dimensions 1 through 6 with up to 3 errors
```

## check_orders.py
Exit 0.
```
Order weights, shared zeros and congruence subsequences passed.
```

## check_pairs.py
Exit 0.
```
infinity charts, unit orbit, affine level changes and residues checked
```

## check_projection.py
Exit 0.
```
226800 lattice membership tests passed
```

## check_pure.py
Exit 0.
```
Local identities at 2, 3, 53 and odd fourth-root norm checked
F3 partitions, first scale, both scales, separate derivative trials: 1 0 0 66
Equal, complementary and endpoint digit checks: 109313 108193 5248
Strict endpoints checked at rational and irrational roots, CRT prime 24757066274119073
```

## check_quadraticcost.py
Exit 0.
```
824 large pairs. Truncation and smooth cubic reduction passed.
```

## check_quadratics.py
Exit 0.
```
T=2, X=256, 64 matching triples outside |x| <= 2T
T=5, X=256, 394 matching triples outside |x| <= 2T
T=8, X=256, 908 matching triples outside |x| <= 2T
T=11, X=256, 1538 matching triples outside |x| <= 2T
Geometry and universal construction checks passed.
```

## check_selection.py
Exit 0.
```
Three transverse marks and only nondegenerate affine critical points: -6*x**3 + 2*z**3
Three transverse marks and only nondegenerate affine critical points: -x**3 + 13*x*z**2
Critical numerator and discriminant verified.
1875 block expressions verified, binary run counts checked through length 13.
```

## check_sharedclock.py
Exit 0.
```
surface 3 products change by [178970716333, 55963136197, 32867564797] contacts 7
surface 4 products change by [2087169021097, 2140180237537, 1774099232089] contacts 6
600 resultant tests, 564 with shared prime factors
```

## check_shortshifts.py
Exit 0.
```
short promised tables 6989
full windows (cases, incomplete, total) (90, 408666, 769410)
extra incomplete entries without zeros 110
Taylor divisibilities 14400
bands for exponent 3.99 3001
```

## check_signs.py
Exit 0.
```
Shift identities, both oriented rows, seeds and all local tables passed.
```

## check_threecuts.py
Exit 0.
```
35 direction triples and 3430 lcm tests
3 false tuple (31099822117, 8720217544, 23074116342619) residual 4644347400134061299966365254681105600 support primes above window 35
4 false tuple (387156351485554, 297323083046, 387421109915097) residual 79499117004480144129551507113122319996800 support primes above window 32
```

## check_triangles.py
Exit 0.
```
Degree, conic and exchange identities verified. Residue orbit size 88
448650 local comparisons and 5 square roots lifted through 33 digits.
98 critical lengths and 24 full rank step matrices verified.
```

## check_twomark.py
Exit 0.
```
quartic plane class (1331, 1331, 1, 2913) mod 4235 and 240 shifts passed
```

## check_unsigned.py
Exit 0.
```
60 translated tests passed, 2318 incomplete entries across tables
```

## check_vertical.py
Exit 0.
```
Boundary counts at 5 and 7: [6, 9]
Cyclic branch contributions checked: 11175
Diagonal character calculations checked: 13692
Positive margins for k = 1,...,10000
```

## check_visible.py
Exit 0.
```
checking box 3 1 1 69
checking box 3 1 3 69
checking box 4 1 1 12
checking box 4 1 3 12
Exposure, lifts, budgets, and small boxes passed.
```

## check_windows.py
Exit 0.
```
Weight projection and centered expansions through degree 12 passed.
32 critical interval examples verified with integer arithmetic.
```

## Not replayed

`check_sextic.py` requires python-flint, which was unavailable (ModuleNotFoundError). This exact source is included, but the resultant calculation used in §40 was not freshly verified during this publication. The earlier written proof and computational method remain available. The scripts do not certify V, independently prove the global asymptotic count, or establish a first witness.
