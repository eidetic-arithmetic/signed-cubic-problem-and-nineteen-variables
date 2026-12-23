# Verification record

Python 3, SymPy 1.14.0, December 23, 2026. Both source checks exited zero.

```
python3 check_triangles.py
Degree, conic and exchange identities verified. Residue orbit size 88
448650 local comparisons and 5 square roots lifted through 33 digits.
98 critical lengths and 24 full rank step matrices verified.

python3 integral.py
Norm reflection and sporadic bounds: 1<=D<=200, |X|,|Y|<=20
D=1 projections: [(-2, -1), (-2, 0), (-1, -2), (-1, -1), (-1, 1), (0, -2), (0, 0), (1, -1), (1, 1)]
Both dyadic families: r=2..30. CRT orbit counts: k=1..9.
Failure control: symmetric quartic evaluation representatives [3, 12, 12, 3]
Quartic roots 0,1,2,4: counts 8,4, classes [32, -3, -4]
h=1 n=4 twists=[5, 7] rank=3 mixed sign excluded
h=1 roots: [0, 3784693681055, 5491800603135, 22094756729851]
h=2 n=6 twists=[7, 11] rank=5 mixed sign excluded
h=3 n=8 twists=[11, 13] rank=7 mixed sign excluded
h=4 n=10 twists=[13, 17] rank=9 mixed sign excluded
h=5 n=12 twists=[13, 17] rank=11 mixed sign excluded
h=6 n=14 twists=[17, 19] rank=13 mixed sign excluded
h=7 n=16 twists=[17, 19] rank=15 mixed sign excluded
h=8 n=18 twists=[19, 23] rank=17 mixed sign excluded
```

No new Lean verification; the Brauer and global isomorphism arguments are written proofs.

The five-page paired manuscript and thirteen-page local-models chapter compiled with Tectonic. No undefined cross-references remained; the latter emitted a duplicate PDF page-anchor warning at its opening title page, not a proof or typesetting error.
