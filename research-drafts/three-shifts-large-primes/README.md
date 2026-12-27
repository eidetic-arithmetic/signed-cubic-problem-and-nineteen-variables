# Prescribed divisors and large prime factors for three fixed shifts


**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

Attribution-only edition: mathematical text unchanged; original source identities and original public edition retained at [`6079e4d5f9dd`](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/tree/6079e4d5f9ddc035b46cb32cdacf6b58131fb474). The [credit-edition register](../../CREDIT-EDITION-2026-12-27.tsv) maps original and credited public files. Existing source registers identify the original, not the edited credit line.

**Research drafts · original research 26 December 2026 UTC · public release 26 December 2026 UTC.** Extends the [weighted three-shift failure law](../weighted-three-shift-failure-law/README.md) and [simultaneous cubic fibres](../simultaneous-cubic-fibres/README.md).

The new arithmetic proofs retain the small-prime sieve at all three sites while producing large factors: a positive fraction have a prime above sqrt(2X) at each site with at least two allowed; alternatively an allowed prime above X^(5/14) at each site. They permit specified small allowed factors and give a lower bound for a clean pair and third partial sieve under stated modulus/size conditions. The four-test comparison and abstract sign deletion/label models record obstructions to using marginal information. The target of a matching lower bound with all three fixed shifts simultaneously clean remains open; no claim of unconditional global simultaneous cleanliness. Original weighted-label result dated 00:24 UTC is included for dependency completeness, not promoted as new.

Exact source Markdown and checkers, no source PDF exists for this note. All three fresh Python checks pass: rational cofactor margins, 36 coefficient rows and 13 continuation lengths, and 128 four-test configurations. Finite checks do not verify analytic distribution theorems.

## Original source and dated research checkpoints

Source snapshot [14d4cf83792073c86fa94f1c0b28b3d5bb182447](https://github.com/Jason1649/Math/tree/14d4cf83792073c86fa94f1c0b28b3d5bb182447), pinned. The selected proof text and verification scripts have the same original Git blobs; see SOURCE-BLOBS.tsv and SHA256SUMS. Historical repository links are preserved in the exact source. Use these entry points:

- [Four-tests.md](source/research/incident-recovery/volume-ii/three-shifts/Four-tests.md) — 2026-12-26T01:09:16Z, [e70766d8cc](https://github.com/Jason1649/Math/commit/e70766d8cccbb6933d3c06ebda9ff4e84f01c5e9)
- [Prescribed-factors.md](source/research/incident-recovery/volume-ii/three-shifts/Prescribed-factors.md) — 2026-12-26T01:09:16Z, [e70766d8cc](https://github.com/Jason1649/Math/commit/e70766d8cccbb6933d3c06ebda9ff4e84f01c5e9)
- [Weighted-labels.md](source/research/incident-recovery/volume-ii/three-shifts/Weighted-labels.md) — 2026-12-26T00:24:29Z, [94cfb66f00](https://github.com/Jason1649/Math/commit/94cfb66f00be7aac5683050fdc59a1465ce8ad97)
- [cofactor-moments.md](source/research/incident-recovery/volume-ii/three-shifts/cofactor-moments.md) — 2026-12-26T02:28:09Z, [e9b8dfcdbf](https://github.com/Jason1649/Math/commit/e9b8dfcdbf04202ac4512168e27e549721611af4)
- [sign-deletion.md](source/research/incident-recovery/volume-ii/three-shifts/sign-deletion.md) — 2026-12-26T02:28:09Z, [e9b8dfcdbf](https://github.com/Jason1649/Math/commit/e9b8dfcdbf04202ac4512168e27e549721611af4)

## Computational files

- [check_moments.py](source/research/incident-recovery/volume-ii/three-shifts/check_moments.py)
- [check_prefix.py](source/research/incident-recovery/volume-ii/three-shifts/check_prefix.py)
- [check_prescribed.py](source/research/incident-recovery/volume-ii/three-shifts/check_prescribed.py)

## December 26 continuation (02:43–03:00 UTC): full small-prime readings and adaptive last-prime controls

The new written proofs include signed divisor transfer at the half level, a total-variation joint small-prime law with one fully clean site and nonnegative quadratic divisor weight at another, an exact-profile one-exception inequality and an adaptive exceptional-prime upper estimate allowing a different set of discarded primes per observed profile. In the latter two results the last inert prime is not eliminated; the strict fixed-three-shift simultaneous matching lower bound remains open. The partial law uses $Z=\exp((\log X)^{1/100})$ with total-variation error $O((\log X)^{-1/150})$, in the tilted law specified in the source, not under uniform unweighted counting. Finite checker `check_partial.py` freshly passed the exact strip/truncation margins, rational local factors and CRT classes at nine primes 5–31, loading the prior exact `check_moments.py`. It does not establish analytic distribution estimates. Original Markdown proofs; no source PDF or independent Lean/analytic audit.

The public exact dependency editions are [Arithmetic Records](../arithmetic-records/Arithmetic-Records.tex), [Three Consecutive Cubic Norms](../three-consecutive-cubic-norms/Three-Consecutive-Cubic-Norms.tex), and the [surface](../simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/surface/surface.tex) and [direct](../simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/direct/direct.tex) sources. Exploratory handoffs are not copied.

Original research and public release **26 December 2026 UTC**; continuation source snapshot `1c17c31dc86d8bd8aa60877ddbe7d28ecd139631`.

- [sign-hyperbola.md](source/research/incident-recovery/volume-ii/three-shifts/sign-hyperbola.md) — 2026-12-26T02:43:25Z, [b7f4ace3a1](https://github.com/Jason1649/Math/commit/b7f4ace3a10507732486447d0aa55ee692b493a8)
- [sign-transfer.md](source/research/incident-recovery/volume-ii/three-shifts/sign-transfer.md) — 2026-12-26T02:43:25Z, [b7f4ace3a1](https://github.com/Jason1649/Math/commit/b7f4ace3a10507732486447d0aa55ee692b493a8)
- [partial-law.md](source/research/incident-recovery/volume-ii/three-shifts/partial-law.md) — 2026-12-26T02:54:11Z, [c20960ea3d](https://github.com/Jason1649/Math/commit/c20960ea3d350d17c43d7c6c7f862099d0da3b26)
- [sign-profile.md](source/research/incident-recovery/volume-ii/three-shifts/sign-profile.md) — 2026-12-26T02:51:07Z, [6d16283364](https://github.com/Jason1649/Math/commit/6d1628336404de75994189aabdf4dde0082b851b)
- [sign-menus.md](source/research/incident-recovery/volume-ii/three-shifts/sign-menus.md) — 2026-12-26T03:00:38Z, [a0bd38c4cc](https://github.com/Jason1649/Math/commit/a0bd38c4ccc8e7267a65459fa9ad026ed17d4b5b)
- [check_partial.py](source/research/incident-recovery/volume-ii/three-shifts/check_partial.py) — 2026-12-26T02:54:11Z, [c20960ea3d](https://github.com/Jason1649/Math/commit/c20960ea3d350d17c43d7c6c7f862099d0da3b26)

**Later continuation, 26 December 08:46–10:18 UTC:** [complete inert parts and sharp Selberg-square obstruction](neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-08461018-utc). Seven added proofs and six freshly replayed arithmetic scripts, including a prescribed large transposition with fully split cofactor, all three inert parts below the elementary counting level, and a sharp first-moment barrier for the specified common square. The actual three-clean-site lower bound remains open.

**Later continuation, 26 December 10:50–11:55 UTC:** [two fully clean sites and the subpower third sieve](neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-10501155-utc). Explicit clean-pair asymptotic, labeled Poisson–Dirichlet laws, third-site conditional profiles, power-residue tests and finite-family two-height replacements. Seven fresh finite checkers; strict triples remain open.

**Later continuation, 26 December 15:14–16:31 UTC:** [all cubic polynomial selections and bounded prime forecasts](neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-15141631-utc). Cited-Vojta asymptotic within the polynomial family, two-prime and common-seed inverse tests. Actual strict triples remain open; three finite checkers freshly passed.

**Later continuation, 26 December 16:57–18:24 UTC:** [actual split-prime prefixes and two single-neighbor marginal tests](neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-16571824-utc). Actual truncated field labels, explicit open full-list or marginal bound, unconditional twisted projection onto clean pairs, and seven finite checks.

**27 December continuation:** [divisor separation and many anchor spacings](neighboring-primes-2026-12-26/README.md#27-december-2026-utc--divisor-separation-and-many-anchor-spacings). One-anchor resampling only; the centered three-shift correlation remains open.
