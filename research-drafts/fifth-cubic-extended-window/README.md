# The fifth cubic: extended signed window through 10^11

**Research-draft supplement, publicly released December 25, 2026.** The corrected full 10^11 census was already written and committed [December 7, 2026, 13:32:16 UTC](https://github.com/Jason1649/Math/commit/23ba1f3e029dde5887da8950b2fe1b1d1a9f3c30) in *Quadratic Conjunction, Logarithmic Mass and Curvature*, section “The fifth surface through one hundred billion”. Exact program bytes are unchanged at the [later Math source pin](https://github.com/Jason1649/Math/commit/4ab63998fc4622348c6abc355fe97bb1258c5102); independent larger-window replay and finite residue checks first recorded at [December 23, 2026, 22:33:13 UTC](https://github.com/Jason1649/Math/commit/9f158f77294ea6864765e283197159e70e73d874). The original erroneous filtered row and subsequent [public correction notice](../../drafts/FIFTH-CUBIC-WINDOW-CORRECTION.md) remain available. This supplement does not replace the old source or paper.

[Corrected annulus program](check_fifth_annulus.cpp) · [Replay transcript](pub30-window.txt) · [Residue checker](column53.py) · [Source identities](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS)

The equation is `(3x−1)y² + xz² = x³−2`. At x=0 the equation requires y²=2 and has no integral point. **Status correction (December 26):** Eugene Go published an integral point on December 20, beyond this search window. [Exact witness and attribution](EXISTENCE-CORRECTION-2026-12-26.md). The extended exact census finds no solutions for both signs with `|x| <= 10^11`. The earlier public default independently covered `10^10` without the optional mod-3 or mod-53 screen. Primitive rows and square tests count parameterizations with multiplicity.

| Program/range | Primitive rows | Positive tests | Negative tests | Hits |
|---|---:|---:|---:|---:|
| Public default, 10^10 | 1,051,139,309 | 525,567,649 | 525,571,667 | 0 |
| Corrected, 10^11 | 2,678,398,578 | 1,313,929,901 | 1,364,468,677 | 0 |
| Without 53, 10^11 | 5,255,726,247 | 2,627,858,196 | 2,627,868,051 | 0 |

Both corrected-program modes retain `x = 1 mod 3`. The compulsory congruences follow by enumerating triples mod 16 and 9, using `x | y²−2` and hence every odd prime factor of x is ±1 mod 8: only `x = 2 mod 16, y = 2 mod 4, x = 1 mod 3` remain. Put a=3x−1. Then `(3z)² = −53 mod |a|`; taking Jacobi symbols when 53 does not divide a and applying quadratic reciprocity gives `(a/53)=sgn(x)`. The corrected optional screen therefore uses a, not x, retaining zero residues for either sign. At x=898 the old rule drops a locally soluble fiber before testing the square target; it is **not** a global point. The public [column proof, Section 2](../../drafts/Two-Local-Obstructions-on-a-Column-of-the-Fifth-Cubic.tex) supplies the underlying balanced norm parametrization and finite y-window. Its historical screen sentence must be read with this correction.

Reproduce:

```sh
python3 -B column53.py
g++ -std=c++17 -O3 -fopenmp check_fifth_annulus.cpp -o annulus
./annulus 0 1000000 2
./annulus 0 1000000 2 --without-53
# Larger archived independent replay (not rerun during this publication):
./annulus 0 100000000000 3
./annulus 0 100000000000 3 --without-53
```

Fresh small-range replay (Python 3.12.16, g++ 14.2.0, exit 0): exact mod-16/mod-9 tables, exceptional local tests at 898 and the nonsquare target 803705, entire signed residue period, 4,716 previously dropped positive congruence candidates through 10^6 (not a count of locally soluble or global points). Corrected 10^6 run: 26,730 primitive rows, 13,128 positive and 13,602 negative tests, zero hits; without 53: 52,586 rows, 26,313 positive, 26,273 negative, zero hits. The already-independent December 23 larger transcript is included unchanged, not described as a fresh replay. No global height bound or full analytic audit is asserted.
