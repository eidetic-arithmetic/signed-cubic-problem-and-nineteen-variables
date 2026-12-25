# Verification receipt

Fresh finite replay with Python 3 and SymPy, assertions enabled, on the byte-identical original `fiber166/check_contacts.py`:

```text
Empty level 1286914 passes at 19 primes: [2, 3, 5, 29, 31, 53, 67, 191, 941, 1867, 1987, 3593, 38561, 264529, 643457, 1171231, 5185753, 5579370650139581, 852516427229606387]
Contact identities checked over all prime fields from 5 through 199.
```

Exit status 0. Additional exact controls checked the quoted values of $M,q,H$, the squarefreeness of $R,S$, and the factored ABC polynomial identities:

```text
R=2131319588353319942 = 2 * 191 * 5579370650139581
S=4262582136148031935 = 5 * 852516427229606387
Contact-prime ABC polynomial identities verified
```

These are finite checks only. No whole theorem formalization or independent certification of the analytic argument is claimed.

## Shared-root continuation

Source pin `d5f08b887313662720c37d6d1a16eac77f41cbaa`. Fresh replay of the byte-identical `fiber166/check_shared.py`, with SymPy and assertions enabled:

```text
Both degrees verified. Nonzero errors checked by sign of x: [642, 648]
```

Exit status 0. Checks cover both polynomial-lcm degrees, the possible common-root case and denominator/loss-product identities in finite Pell candidates. The written proof of the large-height implication explicitly uses Theorem A in [Effective truncated Vojta inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287); that uniform moving-parameter argument and any effective cutoff are not finite-check conclusions. The full problem remains open.

## Nine-support parity and branch continuation — 24 December

Source pin `e5a498adf2510bcc9871ce90a02df2e2d68354e7`. The prior PELL guide is preserved at public revision `0708a9f3107de6546b0614651ed5bae463e3539b`; its exact updated snapshot accompanies this continuation. Fresh Python 3/SymPy replays, assertions enabled, all exited successfully:

```text
Support primes alone [2, 5, 29, 31, 67, 191, 941, 1867, 1987, 3593, 38561, 264529, 643457, 1171231, 5185753, 5579370650139581, 852516427229606387]
External square class 18608316169
Degree of exceptional slope polynomial 137
Local choices (slope, parameter) {19: (11, 4), 23: (2, 14), 47: (2, 4), 59: (1, 1), 61: (4, 2), 79: (5, 1), 89: (5, 1), 101: (2, 2), 103: (2, 2), 107: (1, 2), 113: (1, 1), 139: (1, 4), 149: (2, 1), 167: (2, 3), 179: (1, 4), 181: (2, 5), 197: (2, 2), 199: (2, 1), 227: (1, 1), 229: (2, 3), 239: (2, 1), 241: (1, 2), 251: (1, 1), 257: (1, 4), 263: (2, 3), 269: (2, 1), 271: (2, 3), 277: (2, 4), 281: (1, 1), 283: (1, 1), 293: (2, 1), 701: (7, 0), 709: (7, 0), 757: (7, 11), 643457: (1, 2)}
All finite checks passed. No conjectural prime values are used.
```

```text
Branch descent, elliptic reduction and quartic remainder checks passed.
quartic remainder, division by the level and parity passed
```

The branch and split scripts check finite residues and polynomial identities; the parity script checks finite arithmetic and irreducibility/local-choice certificates. They do not reproduce the sieve estimates, global descent or Mordell–Weil argument, conjectural simultaneous prime values, or effective line-height inequality. The exact [split-direction proof](fiber166/SPLIT.md) and its checker are enclosed because the explicit cutoff (5) of PARITY §7 uses it. General bound (6) depends on the effective Vojta argument in SHARED; the Schinzel-H assumption is confined to claims about infinitely many simultaneous prime values and the ensuing full passes.

## Typeset edition

The December 24 source revision `36b9ecb5b60c1e8e81663dace2ec7be68109acf0` adds the 14-page PARITY PDF and links it in PELL.md. The Markdown PARITY proof is byte-identical to the prior reviewed release. The PDF was decoded and its text extracted successfully, matching the title, nine-section narrative, assumptions, bounds, open problem and verification scope of the source. SHA-256: `1bbd15d9a7b1bc0e9bb45b44a729b0f7b68422b379d2863ba265976ed7385971`. This is a typeset edition rather than a new mathematical result or fresh proof certification. The previous finite checker receipts remain applicable to the unchanged sources.

## Simultaneous reduction continuation — public December 25, 2026 (UTC)

The original manuscript is dated December 24, with final initial source `334e95e2657c7db83026b232db059fbef30f2fda` (23:11:19 UTC). Exact files copied from December 25 Math snapshot `d15522e79054d496e9759653ab38c2e6ca496650`; Git blob and SHA-256 recorded. Fresh replays used Python 3.12.16 and SymPy 1.14 with assertions enabled:

### check_simultaneous.py
Exit 0.
```
Pell return 20 steps. Descent and polynomial checks passed.
```

### check_diagonal.py
Exit 0.
```
Gram residuals, comparison transform and all three exterior norms passed
biquadratic degree and both simultaneous error formulas passed
fixed offset, exceptional primes and shifted approximation forms passed
```

### mixed_check.py
Exit 0.
```
two elimination identities and both slope charts passed
2112 nonsingular slope matrices passed
rank-one Gram identities and digit obstruction through n=7 passed
```

### mixed_rivals.py
Exit 0.
```
N = 1 two unimodular frames, exact first diagonal, defect degree 4
N = 8 two unimodular frames, exact first diagonal, defect degree 4
N = 9 two unimodular frames, exact first diagonal, defect degree 4
N = 25 two unimodular frames, exact first diagonal, defect degree 4
N = 4081 two unimodular frames, exact first diagonal, defect degree 4
N = 596160 two unimodular frames, exact first diagonal, defect degree 4
```

The finite checks do not verify the global height or infinite family theorems. The historical polar C++ search was not rerun. The PDF is the exact archived source edition; no fresh typesetting was performed.
