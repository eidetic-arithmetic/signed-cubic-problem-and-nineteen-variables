# The Signed Cubic Problem: Nineteen Variables and the Cubic Wall


**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Current research-draft credit edition](CREDIT-EDITION-2026-12-27.tsv); original public source snapshot [`6079e4d5f9dd`](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/tree/6079e4d5f9ddc035b46cb32cdacf6b58131fb474) remains accessible. Earlier published papers and existing acknowledgments unchanged.

Jason Gray.

**Conditional research draft.** [Nineteen variables for the signed cubic problem](drafts/Nineteen-Variables-for-the-Signed-Cubic-Problem.pdf) studies a single cubic over the signed integers. The proposed reduction either decides the input or returns an equivalent input in at most nineteen variables. Feasibility for arbitrary cubics in nineteen variables remains open.

## New conditional research draft: reduction to eight variables

[Read the December 2026 eight-variable reduction and its two nine-variable companion manuscripts](research-drafts/eight-variable-reduction/README.md). The paper proof proposes a decision in active dimension at least nine, after deleting directions preserving the **whole polynomial**, and a reduction to at most one eight-variable oracle query. The three archived PDFs and source trees, selected dependency excerpts and numerical checker are included. The general eight-variable decision remains open. This is a new conditional research draft, not a Lean verification or a revision of the earlier nineteen-variable result below.

## Strengthened nonary Hasse principle (research draft)

[Read the standalone 28-page nonary review edition](research-drafts/standalone-nonary/README.md). This separate manuscript expands the proof of the proposed local-global criterion for homogeneous nine-variable cubic forms, including singular forms, with exact arithmetic regression scripts. It is an audited research draft pending independent specialist review; no Lean certification is claimed. The earlier public eight-variable package remains unchanged.

## Further arithmetic and geometry research drafts

- [Finite translation dissections in any dimension](research-drafts/finite-translation-dissections/README.md): terminating precision bound for bounded semialgebraic sets and supplied arithmetic translation groups, with exact finite fixtures. Written proof pending specialist review.
- [Locally indistinguishable integral cubic models](research-drafts/locally-isomorphic-integral-models/README.md): the prescribed singleton/empty pair, globally distinct locally isomorphic models, and a decision under the invariant larger-lattice condition, with proof sources and finite checks.
- [Small generator indices in a single cubic field](research-drafts/cubic-orders-local-genus/README.md): locally identical orders, simultaneous small generator minima and the joint Gaussian law for distinct represented indices; original proof chapter, finite checker and four SMT obligations.
- [Simultaneous local selection on integral cubic fibres](research-drafts/simultaneous-cubic-fibres/README.md): the general two-root inert-prime avoidance theorem and regular local Zariski density under the stated hypotheses, with the proof through §13 and finite checkers. Separate local witnesses do not give a common integral point; arbitrary three-shift avoidance remains open.
- [What the last record reveals: arithmetic observations and higher interactions in a sieve](research-drafts/arithmetic-records/README.md): an asymptotic arithmetic secret-sharing threshold, entropy of a missing pattern, and seven of eight cubic-field obstruction patterns. Separate written-proof research draft; the unrestricted clean three-shift lower bound remains open.

- [Three consecutive cubic norms](research-drafts/three-consecutive-cubic-norms/README.md): surface geometry, arithmetic sieve and divisor-history results, plus fixed-depth failed prime-replacement trees and collision constraints. Exact manuscript and finite checker; unrestricted three-shift matching lower bound remains open.

- [Pell contact primes and two signed cubic benchmarks](research-drafts/pell-contact-primes/README.md): nine simultaneous moving prime-support tests, an explicit empty level passing every tested prime, effective-abc simple-prime bounds, a shared approximate-root exactness criterion under effective Vojta, a sharp truncated nine-support sieve and conditional infinite false full passes under Schinzel H. Written-proof drafts; U3 first-witness and general height cutoff remain open, while Go's U4 point settles existence.

## December 25, 2026 — signed-cubic frontier research drafts

These snapshots preserve the original research dates and prior editions. The public draft release date for this group is **December 25, 2026 (UTC)**. Each guide gives the original dated proof checkpoints, exact source identities, and finite replay scope. None establishes unconditional arbitrary signed cubic feasibility or a reduction to seven.

- [Eight-variable frontier: tangent sections, prime denominators and integral lines](research-drafts/eight-variable-frontier/README.md), original research **December 23–25**. Three complete manuscript PDFs and source trees; residual local-everywhere negative inputs force many smooth ternary counterexamples in the stated class, including the conditional Theorem 47.6 lower count $E(H)\gg_F H^{193/24}$ (December 25 at 05:20 UTC). An opposing $O(H^8)$ upper bound would suffice for the remaining reduction. Not proved here.
- [Plane-cubic cones: a terminating test in every rank](research-drafts/plane-cubic-cones/README.md), **December 20**. Given the cited December 19 finiteness theorem for Tate–Shafarevich groups, this decides rational points and joint finite local images on smooth plane cubics, hence the smooth-base translated ternary cone class on lattice cosets. It does not decide arbitrary affine cubic surfaces.
- [Adjacent minima and sparse two-product obstructions](research-drafts/adjacent-minima/README.md), **December 16**, consolidated December 20. Strengthens the obstruction to retaining even one selected optimal lift per output under the stated finite auxiliary menu. It does not remove the Gram guard or prove bare signed cubic undecidability.
- [The fifth cubic: extended signed window through $10^{11}$](research-drafts/fifth-cubic-extended-window/README.md). Original corrected census **December 7**, independent exact replay **December 23**: no integral hit in the full extended signed window. Global existence was settled by [Go's December 20 point](research-drafts/fifth-cubic-extended-window/EXISTENCE-CORRECTION-2026-12-26.md).
- [Simultaneous local selection, continuation through §17](research-drafts/simultaneous-cubic-fibres/continuation/README.md), original research **December 22**. At-most-six large inert-prime exception count, positive proportion of varying extra shifts/constants with strict avoidance, fixed-spacing one-exception lower bound and signed discrepancy estimates. The strict general fixed-three-shift lower bound remains open. This is an exact-source continuation alongside the earlier PDF.
- [The simultaneous reduction of two integral quadratic forms](research-drafts/pell-contact-primes/fiber166/SIMULTANEOUS.md) · [PDF](research-drafts/pell-contact-primes/fiber166/SIMULTANEOUS.pdf), **December 24**. Exact complementary-scale rank-one conservation law, conditional joint height inequalities and sharp relaxation countermodels; finite searches with a supplied cap, but no unconditional first integral witness or uniform cap.


- [Rigidity of integral descent on two cubic surfaces](research-drafts/rigidity-integral-descent/README.md) · [complete manuscript PDF](research-drafts/rigidity-integral-descent/descent.pdf), original research **December 15–16**. Both the product (varying-base) and conic benchmarks: unconditional regular self-map rigidity and exclusion of translated-power polynomial families; under the cited Vojta input, effective count expansions for all points and for occupied base levels, with subpower errors, and restricted first-witness stopping tests. U3 varying-base existence and unrestricted effective search remain open; U4 has the cited point. The sharp degree-six computational appendix is provided but was not freshly replayed (python-flint missing).

## Correction to the fifth-cubic finite-window census

[December 23 correction notice](drafts/FIFTH-CUBIC-WINDOW-CORRECTION.md): the historical optional mod-53 fast screen used the wrong character. The unchanged public default-mode rerun through $10^{10}$ has zero hits on both signs and supplies the replacement finite-window evidence. Do not rely on the original optional `fast` mode for exhaustiveness. Global existence is settled by the December 20 point above.

## Where nineteen comes from

The essential dimension counts variables of the top form after removing its translation radical. The preliminary reductions treat singular local zeros, divisor constraints, and ternary quadratic blocks. Subject to the stated arithmetic inputs, at most two passive variables remain. For essential dimension at most seventeen this gives the bound directly.

The branch with at least eighteen essential variables also uses [Integral fibres of cubic quadric pencils](drafts/Integral-Fibres-of-Cubic-Quadric-Pencils.pdf) and [Semidefinite slopes and linear factors of a cubic](drafts/Semidefinite-Slopes-and-Linear-Factors.pdf). Searching for short decompositions certifies their existence only. The paper explains the parallel searches needed for termination.

The ternary representation and approximation inputs and the applications of the pencil and circle-method results still require independent review. No eight-variable bound or completeness claim for every rank at least nine follows from this argument. There is no Lean verification.

The final section of the nineteen-variable paper proves the coprime linear-block test (Theorem 26 of *What Forces Eid?*). [Semidefinite cubic quadric pencils](drafts/Semidefinite-Pencils-and-Dimension-Collapse.pdf) includes the local points and quintic calculation at x = −686.

The individual TeX files and PDFs are the current texts. The source ZIP preserves an earlier edition.

## Checks

With Python 3 and SymPy, run the following from the repository root.

~~~sh
python3 checks/test_reductions.py
python3 drafts/verify_fibre_quintic.py
python3 drafts/check_cubic_lift.py
python3 drafts/check_quadric_pencils.py
python3 drafts/check_semidefinite_slopes.py
python3 drafts/check_semidefinite_pencils.py
python3 drafts/check_dimension_collapse.py
~~~

These check identities and finite examples. They cannot certify the global arithmetic inputs.

## December 26, 2026 — dated research-draft continuation

**Correction:** [Eugene Go's December 20 integral U4 point](research-drafts/fifth-cubic-extended-window/EXISTENCE-CORRECTION-2026-12-26.md) settles existence on the fifth cubic. Earlier finite-window results are preserved.

- [Octonary Hasse principle and translated cones](research-drafts/octonary-hasse-and-translated-cones/README.md) — original dated source, exact proof notes, finite verification and scope limits.
- [Full-matrix honest Gram compiler obstructions](research-drafts/full-matrix-gram-obstructions/README.md) — original dated source, exact proof notes, finite verification and scope limits.
- [Weighted three-shift failure law](research-drafts/weighted-three-shift-failure-law/README.md) — original dated source, exact proof notes, finite verification and scope limits.

## December 26, 2026 — further dated research drafts

- [Signed cubic noncone decision frontiers](research-drafts/noncones/README.md) — exact original proof drafts, research dates and computational scope.
- [Large primes on three fixed cubic shifts](research-drafts/three-shifts-large-primes/README.md) — exact original proof drafts, research dates and computational scope.
- [U3 polynomial-image and narrow-strip obstructions](research-drafts/u3-polynomial-obstructions/README.md) — exact original proof drafts, research dates and computational scope.

## December 26 later continuation (02:43–03:02 UTC)

- [Restricted genuinely coupled octonary decision](research-drafts/noncones/README.md#december-26-continuation-0302-utc-a-restricted-genuinely-coupled-octonary-family): quinary, unary and binary blocks with the specified mixed term, critical Hessian rank and arithmetic input; general eight-to-seven remains open.
- [Full small-prime readings and adaptive last-prime controls](research-drafts/three-shifts-large-primes/README.md#december-26-continuation-02430300-utc-full-small-prime-readings-and-adaptive-last-prime-controls): weighted profile law and adaptive bounds, not a proof of strict simultaneous cleanliness.

## December 26 later continuation (06:05 UTC)

- [Four prime poles on the same rational cubic surface](research-drafts/marked-rational-pair-prime-poles-2026-12-26/README.md): a new written argument for integral-at-finite-primes density and changing integral presentations with the same rational marked pair, exact denominators and prescribed congruence; the residual octonary consequence is conditional and the general eight-to-seven reduction remains open.

## December 26, 2026 — further dated research drafts (08:42 UTC)

- [Two structured coupled eight-variable decisions](research-drafts/noncones/coupled-octonary-2026-12-26/README.md) — exact sources, provenance, earlier public inputs and scope limits.
- [Prime repairs and multiplicative tests beyond the square root](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md) — exact sources, provenance, earlier public inputs and scope limits.

## December 26, 2026 — further dated research drafts (10:42 UTC)

- [Arbitrary fixed-degree honest Gram compiler obstruction](research-drafts/full-matrix-gram-obstructions/README.md#december-26-continuation--research-checkpoints-08560911-utc) — partition-rank proof and chain-length counterconstruction; arbitrary verdict reductions remain open.
- [U3 all-degree bounds, elliptic sections and Cartier tests](research-drafts/u3-polynomial-obstructions/README.md#december-26-continuation--research-checkpoints-09451018-utc) — unconditional polynomial degree restrictions; integral counts use stated arithmetic input; global existence open.

## December 26, 2026 — further dated research drafts (11:55 UTC)

- [Two fully clean shifts and a growing third sieve](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-10501155-utc) — explicit asymptotic, independently labeled partition laws, conditional residue and shift profiles, two-height individual-prime repairs under the failed-triple hypothesis. Strict simultaneous cleanliness of all three shifts remains open.

- [Pooling cubic polynomial selections and forecasting large prime labels](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-15141631-utc) — conditional X^(1/3) asymptotic for the polynomial family, and a bounded-query inverse obstruction to strict triple failure. Strict three-shift avoidance remains open.

- [Actual split-prime prefixes, clean-row projections, and sub-square-root marginal tests](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md#later-continuation--26-december-2026-16571824-utc) — two prescribed actual field labels through X^.35; independent comparison and remaining actual tail estimates distinguished, and fresh seven finite checkers. Strict triple avoidance remains open.

## December 27, 2026 UTC — latest research draft continuation

[Growing path and prime-cycle reductions](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md) — the actual strict simultaneous three-shift lower bound remains open.

## December 27, 2026 UTC — further research draft continuations

- [Common-table and finite-witness arithmetic](research-drafts/full-matrix-gram-obstructions/README.md): c.e.-complete pair constructions, totally real finite-fold quartic definitions under precise arithmetic conditions; not a single-cubic decision theorem.
- [Forecasting kernels for three shifts](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md): strict simultaneous positivity remains open.

## December 27, 2026 UTC — small homogeneous quadratic guards and curved minimization

The related [curved-domain and homogeneous-guard working drafts](https://github.com/eidetic-arithmetic/cubic-minimization-arbitrary-rank/tree/04e51f6dc526ac047cae0645eb5a9bd091c89bd2/research-drafts/curved-domains-and-homogeneous-guards-2026-12-27) are available in the existing minimization repository rather than duplicated here. The new constructions claim hardness at homogeneous cubic level one with a fixed rank-four quadratic guard (rank five for a fixed cubic) and exact optimization at the one-square versus two-square convex-domain boundary. This is a pair of constraints, not a single unconstrained signed cubic. The package includes original finite checks and a fresh replay receipt.

## December 27, 2026 UTC — compressed gates and the three-shift Artin transfer

- [Gate-count compression](research-drafts/full-matrix-gram-obstructions/gate-columns-2026-12-27/README.md) — two coordinates per gate plus fixed overhead; fixed pair exact-image preservation. Not an unrestricted bare single cubic.
- [Short progression matching and ordinary variation](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md#27-december-2026-utc--artin-transfer-and-constant-accuracy-variation-criterion) — dependent on cited Artin theorem, remaining strict avoidance variation bound open.


- [Nonic determinant sieve, fourth-prime recovery (27 December 2026)](research-drafts/nonic-determinant-sieve-2026-12-27/README.md): >98.712% canonical-height uniqueness density with stated benchmark and companion inputs, direct local certificate >91.904%; exact prior source and finite verification files. Unrestricted uniqueness remains open.

## December 27, 2026 UTC — finite compatibility and anchor spacings

- [One cubic per item: finite compatibility complexes](research-drafts/cubic-compatibility-complexes-2026-12-27/README.md). Prescribed simultaneous integral-solubility family, not a general single-cubic decision result.
- [Divisor separation and many anchor spacings](research-drafts/three-shifts-large-primes/neighboring-primes-2026-12-26/README.md#27-december-2026-utc--divisor-separation-and-many-anchor-spacings). Retained sparse-population one-anchor resampling; strict three-shift positivity remains open.

## December 28, 2026 — prescribed arithmetic holes in eight variables

- [One missing local ball and prescribed residue exclusions](research-drafts/noncones/one-ball-and-residue-exclusions-2026-12-28/README.md): exact rational-value classification and explicitly constructed split affine cubics whose integral image excludes one prescribed residue class per selected prime. Includes exact source/checkers and a scope-limited quadratic-window excerpt; no general integral feasibility decision or reduction to seven. Dated research draft, with earlier public proof inputs and formalization limits stated.
