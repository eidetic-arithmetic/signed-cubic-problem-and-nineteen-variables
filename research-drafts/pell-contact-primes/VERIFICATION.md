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
