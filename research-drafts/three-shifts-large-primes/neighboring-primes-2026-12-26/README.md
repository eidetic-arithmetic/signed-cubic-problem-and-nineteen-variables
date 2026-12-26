# Prime repairs and multiplicative tests beyond the square root

**Dated research draft — 26 December 2026.** Jason Gray mathematics programme.

Under the stated failed-triple-lower-bound hypothesis, an exact finite family in a single interval allows arbitrarily repeated repairs: arbitrarily long prescribed runs of single-prime moves alternating with block moves. The signed dispersion comparison extends to one neighboring prime above sqrt(2X) through X^.503, or two separately named neighboring primes with joint product above sqrt(X). The final result gives a uniform total-variation error O_A(zeta^A X/log X), in the stated limiting sense, for a bounded multiplicative function on the whole tested integer; the function may be complete inert-prime avoidance. The cofactor can also be read after erasing one transposition prime in the range stated in the manuscript. This does not prove unrestricted cleanliness on all three shifts. Two original finite regression checkers supplied, not a verification of the analytic argument; no independent specialist or Lean audit.

Read refresh, core, runs, beyond-half, two-neighbors, multiplicative in sequence. The private handoff pointer in refresh is navigational only; the exact earlier public proof inputs are listed below.

## Original proof sources and checks

Exact Git blob copies from source snapshot `ffbc160bc53d68695f3ea7b5295495e079227cd4`; relevant source commits `1ad6d0a310108f2982a7bed06a8946e92d2c3603`, `afab39d8497452559985f22bd1f59f06e20acb98`.

- [refresh.md](source/research/incident-recovery/volume-ii/three-shifts/dec26/refresh.md) — Git blob `da244d786e7df6ca88c444eb14093eccff75ec53`.
- [core.md](source/research/incident-recovery/volume-ii/three-shifts/dec26/core.md) — Git blob `f3d724de7333baf2630f0bc9a7ea6fba49a0a47d`.
- [runs.md](source/research/incident-recovery/volume-ii/three-shifts/dec26/runs.md) — Git blob `6b2bbd057fcd0ec40d949b4f3055f7f1e1b9e3f9`.
- [beyond-half.md](source/research/incident-recovery/volume-ii/three-shifts/dec26/beyond-half.md) — Git blob `db739da98f34ddfcd6fd29c2bed34d9cb2ec06a9`.
- [two-neighbors.md](source/research/incident-recovery/volume-ii/three-shifts/dec26/two-neighbors.md) — Git blob `58d3dae09598c6dcc1ed57e594ebfefa92b87fd3`.
- [multiplicative.md](source/research/incident-recovery/volume-ii/three-shifts/dec26/multiplicative.md) — Git blob `4691166801599faea62f11cf85b955b2ce86abd2`.
- [check_beyond.py](source/research/incident-recovery/volume-ii/three-shifts/dec26/check_beyond.py) — Git blob `0f2ddfaccb77839a94159b5767749aaa3a8acb53`.
- [check_two_neighbors.py](source/research/incident-recovery/volume-ii/three-shifts/dec26/check_two_neighbors.py) — Git blob `b9525ec0f54ad32fd3651cc2add7a6d8249aadc3`.

## Earlier proof dependencies

Original relative links in the preserved source point into the original working layout; use these pinned public equivalents. All matches below were checked by identical Git blob SHA against the source snapshot.

- [sign-transfer.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/sign-transfer.md) — `96960aa066f3731accf33eaa5d9c43e9185b5990`.
- [sign-menus.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/sign-menus.md) — `0ebd07b20e4ef01dc278ec73c3ec29af19c9409e`.
- [sign-profile.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/sign-profile.md) — `126c58f3a89ae1f06c03589a2cf42dd8d5768fb6`.
- [Three-Consecutive-Cubic-Norms.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/three-consecutive-cubic-norms/Three-Consecutive-Cubic-Norms.tex) — `1a5f59951d8dff2efa9635b19888d3659400f1d5`.
- [Arithmetic-Records.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/arithmetic-records/Arithmetic-Records.tex) — `fe608a2ee0b21cbc41bfa4b22647c972cec3d026`.
- [signed-dispersion.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/sd/signed-dispersion.tex) — `612c0791cd98335cf6947613388a9135838d1c30`.
- [surface.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/surface/surface.tex) — `21c77e7eda46d405970155a6caee312953ac0f5c`.
- [balanced-ranges.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/balanced/balanced-ranges.tex) — `338caee01592184027285c3d691f059bae99bae2`.
- [Iterating-Prime-Replacement.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/45d055d3669a3a42c1bd06d063350ed4a77553ab/research-drafts/three-consecutive-cubic-norms/Iterating-Prime-Replacement.md) — `74e27be29899dc0b4260ec5bebdf7630ca9c2905`.

## Fresh verification

[Finite exact replay](REPLAY.txt) passed all provided checks. The verification is scoped to those identities, not an independent audit of the main proof.

## Later continuation · 26 December 2026, 08:46–10:18 UTC

The new original research notes on the same fixed progression distinguish entire inert parts and actual prime names, and prove a sharp obstruction to one class of Selberg weights. Source snapshot `7d33ba0673d4e027c8ffe1d0657c0d049c215332`; principal commits `4f73c28805` (cubic trace), `e846283622` (giant prime), `0fa4cafe7b` (single transpositions), `ea181b7bb9` (two prescribed transpositions), `f996b0aaa9` (full inert parts), `d620b9e0bc` (Selberg square). These are research drafts, not a verified solution of the three-shift lower bound.

- [Cubic trace](source/research/incident-recovery/volume-ii/three-shifts/dec26/cubic-trace.md): both inert parities in the tested squarefree cofactor without transpositions, one fully clean neighbor and a third small sieve. Even parity is not the same as inert-free.
- [Two clean sites and a large prime](source/research/incident-recovery/volume-ii/three-shifts/dec26/giant.md): a prescribed site has a prime above X^.51 with its full cofactor clean; third site remains partially sieved.
- [One large transposition](source/research/incident-recovery/volume-ii/three-shifts/dec26/full-transposition.md) and [Two prescribed transpositions](source/research/incident-recovery/volume-ii/three-shifts/dec26/full-two-transpositions.md): sizes above X^.53 (single-site variant) or above X^.512 on both prescribed sites; no additional large transpositions in those cofactors, which may still contain inert factors.
- [Split cofactor and two completely clean sites](source/research/incident-recovery/volume-ii/three-shifts/dec26/full-pascadi.md): unique large transposition above X^.51 with entirely split rough cofactor, using the cited Pascadi estimate at level X^.53; third site still only sieved through X^zeta.
- [All inert parts inside the elementary counting range](source/research/incident-recovery/volume-ii/three-shifts/dec26/full-inert-parts.md): for ≫_zeta X/log X parameters, each entire inert part is below X^.498 and their product is squarefree and below X^.998, with prescribed prime classes independently at three sites in the stated interval. No claim the parts vanish.
- [Sharp common Selberg square obstruction](source/research/incident-recovery/volume-ii/three-shifts/dec26/full-square.md): under the total and face support restrictions in the theorem, the clean-site first moment is below 1.970; this family of squares cannot reach a positive mean of the number clean minus two. Not an impossibility theorem for every sieve.

All six added original finite arithmetic scripts freshly passed; [replay](REPLAY.txt). Exact source identities in [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). No new full written-proof, analytic or Lean audit. The fixed-shift simultaneous lower bound remains open.

Additional earlier proof inputs (identical Git blob SHA in the pinned original source and the following published copies):
- [Arithmetic-Records.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/arithmetic-records/Arithmetic-Records.tex) — `fe608a2ee0b21cbc41bfa4b22647c972cec3d026`.
- [Three-Consecutive-Cubic-Norms.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/three-consecutive-cubic-norms/Three-Consecutive-Cubic-Norms.tex) — `1a5f59951d8dff2efa9635b19888d3659400f1d5`.
- [Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/advance/fixed-spacing.tex) — `a5b7d68fd68c88120b2bf1580e742bc755d961ff`.
- [Simultaneous-Cubic-Fibres/surface/surface.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/surface/surface.tex) — `21c77e7eda46d405970155a6caee312953ac0f5c`.
- [Simultaneous-Cubic-Fibres/direct/direct.tex](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/direct/direct.tex) — `cd12f76138fc0f05d20b75f9adeb22394e7dac3b`.
- [Simultaneous-Cubic-Fibres/advance/certificate.py](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/simultaneous-cubic-fibres/continuation/Simultaneous-Cubic-Fibres/advance/certificate.py) — `e392cc59db03e71fa4c28ef94683e146458dba43`.
- [three-shifts/sign-profile.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/sign-profile.md) — `126c58f3a89ae1f06c03589a2cf42dd8d5768fb6`.
- [three-shifts/cofactor-moments.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/cofactor-moments.md) — `5908cba1e508018cade14b8445675d1b0a7ddb27`.
- [three-shifts/sign-transfer.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/sign-transfer.md) — `96960aa066f3731accf33eaa5d9c43e9185b5990`.
- [three-shifts/Prescribed-factors.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/Prescribed-factors.md) — `4876bf47aeaf3f0e07f478ae2c978d02eff71a33`.
- [three-shifts/Weighted-labels.md](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/4e786d832c8a567f746af14378c02e84141cd700/research-drafts/three-shifts-large-primes/source/research/incident-recovery/volume-ii/three-shifts/Weighted-labels.md) — `74129c0c1a9cd53c1d80be881320dd79a6055889`.

The taxonomy link in cubic-trace is a navigational motivation for the standard S3 inert-indicator expansion, not an included proof dependency; no private handoff or organizational essay is released.
