# Simultaneous cubic fibres — proof and computation guide

The final section of [the manuscript](../Simultaneous-Cubic-Fibres.tex) gives the combined argument. These are the supporting source files. The notes record successive stages, so earlier constants and sufficient targets are retained for reproducibility. Use [direct](direct/direct.tex) for the latest inequalities.

**Status.** The one-exception lower bound and the signed reductions leave the zero-exception lower bound at fixed spacing open. The estimate E_mid ≤ 0.037 H is a target. The inequalities in direct bound E_mid from below. Numerical certificates check constants under the analytic arguments. They do not certify those arguments or extrapolate the samples.

## Reading order

* [Local experiment](cubic/README.md) gives symmetric counts through 10^9, including zero targets, separate 2-adic and 3-adic tests, truncated densities and a trial-division audit.
* [Fixed spacing](advance/fixed-spacing.tex) supplies the mass integrals, distribution estimates and the one-exception sieve. [Dispersion](sd/signed-dispersion.tex) and [balanced ranges](balanced/balanced-ranges.tex) examine the signed pair problem.
* [Prime switch](switch/prime-switch.tex), [line two](line2/line-two.tex), [first hit](tail/first-hit.tex) and [middle primes](middle/middle-primes.tex) develop the trace and prime decompositions.
* [Determinant](determinant/determinant.tex), [separated scales](group/separated.md) and [comparison](compare/comparison.md) give the sign identities, counts and pairwise-data limitation. The modified tables are abstract and do not represent constructed integers.
* [Surface](surface/surface.tex) strengthens the sieve recursion. [Direct](direct/direct.tex) uses selective penalties and split-prime factorial moments. Its certificate imports the common routines from advance.

## Why local symmetry does not settle the signed sum

Write π = a + bω for a primary Eisenstein generator of a marked prime norm p, with ω a primitive cube root of unity. By cubic reciprocity with 2, the trace is 2 if π is 1 modulo 2 and −1 otherwise. For a finite modulus enlarged to 2^h m with h positive and m odd and divisible by 3, choose a multiplier congruent to ω modulo 2^h and 1 modulo m. Its norm is 1 modulo the full modulus. It cycles the three nonzero residues modulo 2 while preserving primarity and all norm congruences, including the determinant and the third-position exclusions at that level. This proves cancellation on complete residue sets. At a fixed rational prime norm the two primary generators are conjugate and give the same trace. Thus this permutation supplies no prime-restricted cancellation theorem.

## Reproduction

Use Python 3.11 or later with assertions enabled, a 64-bit GCC toolchain supporting C++17 and unsigned 128-bit integers, and TeX Live. Run from this directory. References to the archive root mean this directory. PDF names in the notes denote the files built from the corresponding TeX sources.

```sh
set -e
for f in */*.cpp; do g++ -O3 -std=c++17 "$f" -o "${f%.cpp}"; done
(cd cubic && python3 verify.py && python3 certificate.py)
for f in advance/certificate switch/check line2/bounds tail/verify tail/check middle/check determinant/check group/check compare/test surface/verify direct/verify; do
  python3 "$f.py"
done
for f in */*.tex ../Simultaneous-Cubic-Fibres.tex; do
  pdflatex -halt-on-error "$f"
  pdflatex -halt-on-error "$f"
done
```

These checks use the stored CSVs and smaller independent computations. Full regeneration instructions are in the individual folders. The dyadic samples use M = 108 and X < t ≤ 2X through X = 10^10. They must not be combined with the symmetric acceptance counts. Long runs write new output to a separate file for comparison. Keep the directory structure for cross-checks between experiments.

## Upper estimate from clean positions

[Incidence counts and verification](incidence/README.md) accompany the last subsection of the manuscript. The upper bound of 0.843897 H retains additional nonnegative terms. The target 0.222 H remains open.
