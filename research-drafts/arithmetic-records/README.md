# What the last record reveals

**Research draft — December 23, 2026.** Jason Gray, with assistance from OpenAI Codex. Written proofs pending independent specialist review. This is a separate manuscript, not a replacement for [Simultaneous local selection on integral cubic fibres](../simultaneous-cubic-fibres/README.md).

- [Manuscript PDF](Arithmetic-Records.pdf) and [complete LaTeX source](Arithmetic-Records.tex).
- Sections 1–2 construct arithmetic records on a sifted population. Under the stated bounded-density, available-prime-pool and growth assumptions \(m^{2+\kappa}=o(\log\log X)\), all \(m\) records recover the integer with high probability; any adaptive reader of \(m-1\) distinct records learns vanishing information about a prescribed finite-valued statistic. This is asymptotic population-level secrecy, not perfect secrecy for an individual input.
- Section 3 proves an entropy cost for explaining a missing binary pattern with fixed proper marginals and its first variation upon restoring the atom.
- Sections 4–7 establish lower bounds on the scale \(X/\log X\) for all seven patterns with at least one failed position after a common small-prime sieve on three distinct fixed shifts in a non-Galois cubic field, including singleton failure bounds. The eighth clean pattern is not settled.
- Sections 8–17 analyze prime deletion response, the one-record-short setting, sparse exceptional sets, cofactor/divisor tests, and limitations on signed corrections. The lower bound allowing an inert prime from a fixed sparse exceptional set has an iterated-logarithmic loss. No uniform unrestricted fixed-spacing clean lower bound or general signed-cubic decision procedure is claimed.

The LaTeX is self-contained apart from explicitly cited external work: Friedlander–Iwaniec (sieve), de la Bretèche–Tenenbaum (Selberg–Delange), Thorner (prime distribution), Iwaniec–Kowalski (analytic number theory), Shamir (secret sharing), and the entropy references in the bibliography. There are no external TeX input files. For exact assumptions, see the theorem statements and proof-critical appendix.

[Verification and provenance](VERIFICATION.md) · [Checksums](SHA256SUMS) · [Numerical checker](checks/records.py)
