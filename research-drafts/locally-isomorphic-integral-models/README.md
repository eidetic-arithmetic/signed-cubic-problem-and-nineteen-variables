# Local comparisons and globally different integral cubic models — research drafts

Two complementary drafts, consolidated here because both ask which local information determines integral solubility. They are not a decision for all ternary cubics or the remaining general signed cubic problem.

## A prescribed singleton versus the empty set

[Read the five-page PDF](paired.pdf) · [TeX entry point](paired.tex) · [proof excerpt](triangles.tex) · [finite checker](check_triangles.py).

Theorems 13.1 and 14.1 of *Rigidity of integral descent on two cubic surfaces*: a decidable larger-invariant-lattice criterion for a triangle cubic, with conditional applicability (only if the larger rectangle exists); once it exists, the proposed algorithm lists the complete finite set or returns a point and proves density. The paired-model theorem constructs two primitive integral ternary cubics with the same cubic part, prescribed coefficient congruence, isomorphic smooth projective surfaces with boundary triangles over Q, and integral point sets respectively a prescribed singleton and empty. Compatible local analytic bijections preserve complete value counts at every modulus, and the manuscript's cohomological argument supplies integral adelic Brauer–Manin and finite étale descent survival. These are written arguments, requiring specialist review; no Lean proof of the full paired claim is known. The source includes the six-point lemma and topological meridian argument needed by the extracted section. Background references into the private manuscript are retained as provenance, not links that public readers need to open for the elementary construction.

## A large family inside one local isomorphism class

[Read the thirteen-page PDF](local-models.pdf) · [TeX entry point](local-models.tex) · [proof chapter](integral.tex) · [finite checker](integral.py).

Chapter 6 of *Recovery, Realization, and the Cost of Distinction*: the scalar integral presentations on one rational surface give exactly 2^(k−1) pairwise nonisomorphic global classes for k specified primes, all isomorphic over Q and every Z_p, and precisely one has an integral point. The cohomological assertion is nonempty integral étale Brauer–Manin sets. The same chapter includes an exact classification within the stated presentations, an exact marked comparison cost, and the extension using divisors of every positive genus. The rational surfaces are affine-smooth; the displayed projective cubic closure is singular. This is distinct from the smooth projective pair above.

The earlier [public split cubic paper](https://github.com/eidetic-arithmetic/split-cubics-and-integral-points) contains the inherited finite arithmetic and simpler local obstruction. Its Lean proof does not certify the new scheme classification, Brauer argument, or high-genus results. The draft chapter keeps that distinction.

Both finite scripts replayed successfully (see VERIFICATION.md); that evidence tests identities, selected examples and finite classification calculations, not every cohomological or global statement. No human independent referee review is claimed. TeX entry points can be compiled separately in this folder.

### Source identity

Private Math snapshot `5a0e2c706b2da6f1413477364ae533e7dff721fe`:
- descent/triangles.tex `ef69489e6a586d350a335fcc8326002d3e9b49b0` (sections 13–14); added the underlying cubic lemma from digitgaps.tex, and an explicit explanation of the cited meridian argument in the entry point. Removed an internal section reference to that argument. The proof is otherwise extracted without mathematical alteration.
- descent/check_triangles.py `1808f7a47dfc9edbeb7ba51f6a1f64ae905c5b53`
- recovery/volume-ii/parts/integral.tex `5e8887faca849dc72596488d42dc448aa3b6139d`, whole chapter 6; local-models.tex wraps the exact chapter.
