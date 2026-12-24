# Pell contact primes and two signed cubic benchmarks — research draft

Jason Gray, assisted by OpenAI Codex · December 23, 2026.

These are two written-proof companion notes, not a decision procedure for arbitrary signed cubics. Neither claims to find a first integral point on the whole test surface.

- [Simultaneous prime tests on the Pell candidates](fiber166/CONTACTS.md): proposed upper-bound sieve count of $O(X/(\log X)^{9/2})$ on Pell triples satisfying nine moving supports in a dyadic range. Its stated proof uses classical quadratic form theory, Kloosterman/Weil bounds, prime-ideal Mertens and the upper-bound sieve, not Vojta. The same note gives an explicitly empty level $x=1286914$ that passes the specified tests at all nineteen primes in the union to every precision, yet fails the square test at 19, outside the union. This one example does not supply an unbounded family of exceptions.
- [Simple primes on every fiber of the two test cubics](descent/contact-primes.md): effective lower bounds for the radical and the product of simple primes, on every nonzero integral level and under the cited effective abc input. The estimate is $J(F)\gg_{S,\epsilon}D^2|x|^{1-\epsilon}$ with the definitions in the paper. On the conic surface all these simple primes outside the fixed exceptional prime set must split in the moving quadratic algebra. This is a necessary test and conditional finite-search criterion with a supplied cap, not an existence proof, uniform exclusion, or unconditional general feasibility theorem.

[Proof context](PROOF-CONTEXT.md) records the inherited coordinate identities and Gram presentation. The original mathematical source and original finite checker are reproduced byte for byte, retaining historical reference labels; links into the larger research tree may not resolve publicly. Their exact source pin and Git blob IDs are in [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv). No private handoff, unrelated research notes, or unverified broad theorem are included. These two notes were written in Markdown; no author PDF or Lean formalization accompanies them. The proof of the sieve estimate and the effective abc application remain subject to specialist review.

## Reproduction

Run Python 3 with SymPy from this directory:

```sh
sha256sum -c SHA256SUMS
python3 -B fiber166/check_contacts.py
python3 -B check_primes.py
```

Both finite checks were replayed successfully before publication. They verify the explicit example (including prime factorizations, local square tests, and no other possible ordinate on the level), field identities through prime 199, and the contact-factor polynomial identities. They do not establish the asymptotic count or the effective abc premise.
