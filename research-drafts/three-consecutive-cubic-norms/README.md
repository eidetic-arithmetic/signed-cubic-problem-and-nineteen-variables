# Three consecutive cubic norms — research draft

Jason Gray, assisted by OpenAI Codex. December 23, 2026.

- [Three consecutive cubic norms: geometry and counting at fixed spacing (PDF)](Three-Consecutive-Cubic-Norms.pdf) · [LaTeX](Three-Consecutive-Cubic-Norms.tex)
- [Iterating prime replacement at shift two](Iterating-Prime-Replacement.md), a separate mathematical continuation to the replacement maps in §§25–28.
- Earlier related drafts: [Simultaneous local selection on integral cubic fibres](../simultaneous-cubic-fibres/README.md) and [Arithmetic records](../arithmetic-records/README.md). The source note retains its original research-tree links; its Arithmetic Records reference corresponds to the latter public companion. The exploratory handoff taxonomy is not included.

The manuscript develops the exact local norm criterion on the regular progression, Galois line orbits and the rational Picard rank of the cubic surface, and a range of sieve, approximation, information and divisor-history results under the stated conditions. The continuation assumes a hypothetical failure sequence in which strict successes are sparse, and derives trees of legal failed prime replacements of every fixed depth, along with a collision and derivative-entropy constraint: almost all sampled depth-three histories in the specified law reach endpoints with many distinct derivatives. It does not prove uniform depth as height grows; nor does it prove that strict successes or all local successes have the matching lower bound of order X/log X. In particular, the clean three-shift lower bound is still open.

**Status:** a written-proof research draft, not an independently certified theorem package or a full solution of the signed cubic problem. The draft includes prior results, conjectural directions and intermediate estimates. The finite regression checker below is replayed; it does not validate the general analytic arguments.

## Exact source and finite checks

The PDF and TeX match the source pair at private main commit `68d7c208add130be204d32c991d4e71acb6bb024`. The prime-replacement note and associated data are preserved from private main snapshot `111f0fc7c6839a2a9378f3f46237720e068086a6` (the note was introduced in `e230dcedcda2874e35b798265ff1a4fb1f31f187`). See [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv) for immutable identities. The source manuscript is shared exactly, including internal historical references; not every private reference is publicly accessible.

The [finite experiment](Three-Consecutive-Cubic-Norms/README.md) includes the original C++ enumerator, CSV and Python checker, with the precise dependency CSV from the earlier fibre experiment. From this directory:

```sh
sha256sum -c SHA256SUMS
python3 Three-Consecutive-Cubic-Norms/check.py
```

For a complete rerun of the much larger enumeration through X=10¹⁰, follow the numerical experiment's README. That full rerun was not performed in this publication check. See [VERIFICATION.md](VERIFICATION.md).
