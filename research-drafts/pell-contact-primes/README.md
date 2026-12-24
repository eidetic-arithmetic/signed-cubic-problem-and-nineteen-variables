# Pell contact primes and two signed cubic benchmarks — research draft

Jason Gray, assisted by OpenAI Codex · December 23, 2026.

These are written-proof companion notes, not a decision procedure for arbitrary signed cubics. None claims to find a first integral point on the whole test surface.

- [Simultaneous prime tests on the Pell candidates](fiber166/CONTACTS.md): proposed upper-bound sieve count of $O(X/(\log X)^{9/2})$ on Pell triples satisfying nine moving supports in a dyadic range. Its stated proof uses classical quadratic form theory, Kloosterman/Weil bounds, prime-ideal Mertens and the upper-bound sieve, not Vojta. The same note gives an explicitly empty level $x=1286914$ that passes the specified tests at all nineteen primes in the union to every precision, yet fails the square test at 19, outside the union. This one example does not supply an unbounded family of exceptions.
- [Simple primes on every fiber of the two test cubics](descent/contact-primes.md): effective lower bounds for the radical and the product of simple primes, on every nonzero integral level and under the cited effective abc input. The estimate is $J(F)\gg_{S,\epsilon}D^2|x|^{1-\epsilon}$ with the definitions in the paper. On the conic surface all these simple primes outside the fixed exceptional prime set must split in the moving quadratic algebra. This is a necessary test and conditional finite-search criterion with a supplied cap, not an existence proof, uniform exclusion, or unconditional general feasibility theorem.
- [When a common approximate root is exact](fiber166/SHARED.md): conditional on the cited effective truncated Vojta theorem (Theorem A), for sufficiently large $X=|x|$, one integer $z$ shared between both moving moduli $u=3x-1,q=3x+1-9M$ is forced to be an exact root whenever its discrepancy $e=z^2-H$ and the two losses $D_u=|u|/\gcd(u,e),D_q=|q|/\gcd(q,e)$ satisfy $|e|D_uD_q\le X^c\sqrt{uq}$, for a computable $c>0$. No coprimality or isolation is imposed. The proof uses a moving-coefficient line-height bound under Vojta; neither the effective cutoff nor the existence of a representative meeting its hypotheses is checked computationally. Obtaining that shared representative (or ruling it out uniformly) across unbounded Pell companions remains open. [Pell orbit research guide](fiber166/PELL.md) is reproduced as historical source context, not as a new verification of its linked research claims; most of those external-to-this-package notes are not included.

[Proof context](PROOF-CONTEXT.md) records the inherited coordinate identities and Gram presentation. The original mathematical source and original finite checker are reproduced byte for byte, retaining historical reference labels; links into the larger research tree may not resolve publicly. Their exact source pin and Git blob IDs are in [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). No private handoff, unrelated research notes, or unverified broad theorem are included. These notes were written in Markdown; no author PDF or Lean formalization accompanies them. The proof of the sieve estimate and the effective abc and Vojta applications remain subject to specialist review.

## Reproduction

Run Python 3 with SymPy from this directory:

```sh
sha256sum -c SHA256SUMS
python3 -B fiber166/check_contacts.py
python3 -B check_primes.py
python3 -B fiber166/check_shared.py
```

The two original finite checks were replayed successfully in the first release. The new shared-root checker also passed: both possible degrees of the polynomial least common multiple (3 and 4), and 642 negative-level and 648 positive-level nonzero-error cases. These finite checks support the explicit example, field and polynomial identities, denominator and loss-product algebra. They do not establish the asymptotic count or the effective abc/Vojta height estimates.
