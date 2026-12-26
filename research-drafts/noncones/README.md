# Signed cubics: noncone decision frontiers

**Research drafts, Jason Gray · original research 26 December 2026 UTC · public release 26 December 2026 UTC.** This collection is a continuation of the [octonary Hasse and translated cones draft](../octonary-hasse-and-translated-cones/README.md), not a replacement for that edition.

The working proofs concern:
- Every additive five-plus-three split, including rational singular planes; the general mixed bilinear term is outside that earlier result; see the restricted coupled continuation below.
- Every eight-active and seven-active signed cubic with missing leading direction, including the seven- and six-coordinate cubic plus square cases, respectively.
- Restricted smooth-top cases using two polar quadrics; specified division-algebra trace/norm families including locally anisotropic leading norm at a division prime; rational double-point radial transfers for the stated top and perturbation hypotheses.
- Negative results on regular/finite rational transfers from nonary witnesses into eight-variable locally anisotropic smooth tops. They exclude specified polynomial/rational map models, not arbitrary decision reductions.

General eight-variable noncone input is still unresolved. The claimed decision proofs retain the hypotheses and invoked number-theoretic inputs of the companion octonary draft, including the cited Sha finiteness input where used. No full proof, Lean, or literature audit is supplied. These are exact Markdown research manuscripts and checker scripts, not newly compiled PDFs. Original relative citations are retained; see the earlier octonary collection and [the source snapshot](https://github.com/Jason1649/Math/tree/14d4cf83792073c86fa94f1c0b28b3d5bb182447) for dependencies. All eight original Python checkers freshly pass (the six-square checker loads the exact sibling one-square module); they verify examples, local calculations and exponents, not analytic proofs.

## Original source and dated research checkpoints

Source snapshot [14d4cf83792073c86fa94f1c0b28b3d5bb182447](https://github.com/Jason1649/Math/tree/14d4cf83792073c86fa94f1c0b28b3d5bb182447), pinned. The selected proof text and verification scripts have the same original Git blobs; see SOURCE-BLOBS.tsv and SHA256SUMS. Historical repository links are preserved in the exact source. Use these entry points:

- [double-point.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/double-point.md) — 2026-12-26T02:30:19Z, [40e7b113f0](https://github.com/Jason1649/Math/commit/40e7b113f0928247680ade4b5ccf3ed7b4a8c1e9)
- [five-three.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/five-three.md) — 2026-12-26T01:32:07Z, [b549c5bf2b](https://github.com/Jason1649/Math/commit/b549c5bf2bf42ffd9dc6a62cfd84b90eefea98fb)
- [one-square.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/one-square.md) — 2026-12-26T01:06:53Z, [d604660e9b](https://github.com/Jason1649/Math/commit/d604660e9b30880f9bc9b49de1d211414f5bfb43)
- [six-square.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/six-square.md) — 2026-12-26T02:32:20Z, [98c718f3c1](https://github.com/Jason1649/Math/commit/98c718f3c168741aca80cf53c06de8d3ed39527e)
- [split.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/split.md) — 2026-12-26T01:32:07Z, [b549c5bf2b](https://github.com/Jason1649/Math/commit/b549c5bf2bf42ffd9dc6a62cfd84b90eefea98fb)
- [trace-norm.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/trace-norm.md) — 2026-12-26T01:08:10Z, [b6c4a0ab3d](https://github.com/Jason1649/Math/commit/b6c4a0ab3d4634d359d48692af58de7ee3e02f71)
- [transfer.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/transfer.md) — 2026-12-26T02:08:31Z, [dd621a8d9f](https://github.com/Jason1649/Math/commit/dd621a8d9f09a4764155aa7d665bd3bc20a6e10e)
- [two-quadrics.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/two-quadrics.md) — 2026-12-26T01:11:32Z, [197a99776e](https://github.com/Jason1649/Math/commit/197a99776e554e558971156270d96a90d2cbac42)

## Computational files

- [check_double_point.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_double_point.py)
- [check_five_three.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_five_three.py)
- [check_one_square.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_one_square.py)
- [check_six_square.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_six_square.py)
- [check_split.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_split.py)
- [check_trace_norm.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_trace_norm.py)
- [check_transfer.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_transfer.py)
- [check_two_quadrics.py](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/check_two_quadrics.py)

## December 26 continuation (03:02 UTC): a restricted genuinely coupled octonary family

The new written proof treats $F=G(x,u)+auv+R(v)+D(w)$ with four coordinates in $x$, two in $w$, and $a\ne0$. It requires a cubic $R$, squarefree binary leading form $D_3$, smooth projective $G_3(x,0)$, and critical Hessian rank at least two at every geometric critical point of $G_3(x,1)$. The claimed integral decision works on full rational lattice cosets; smooth integral local points at every prime give a weighted asymptotic of order $P^5$, approximation and density. The binary collision input invokes the cited OpenAI effective Vojta theorem. Arbitrary mixed octonary forms and a general reduction to seven variables remain open. The original source is Markdown, with no companion PDF or new checker; no independent proof or Lean replay.

Public exact dependency editions for the relative links in this file are the [affine-nine](../eight-variable-reduction/affine-nine/) and [nonary](../eight-variable-reduction/nonary/) sources; [binary collision](../eight-variable-frontier/inputs/cubic-norm-strips/four-count.md), [major arcs](../eight-variable-frontier/inputs/cubic-norm-strips/bridged.md), and [local decision](../eight-variable-reduction/inputs/useful-tools-on-cubic/localdecision.tex). The earlier exploratory handoff and incomplete calculation are not copied.

Original research and public release **26 December 2026 UTC**; continuation source snapshot `1c17c31dc86d8bd8aa60877ddbe7d28ecd139631`.

- [mixed-proof.md](source/papers/10-Signed-Cubic-Equations/eight-next/noncones/mixed-proof.md) — 2026-12-26T03:02:03Z, [9a701e985e](https://github.com/Jason1649/Math/commit/9a701e985e2ff8e38ce1401234ecc1e69544895f)
