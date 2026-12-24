# The Signed Cubic Problem: Nineteen Variables and the Cubic Wall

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

- [Pell contact primes and two signed cubic benchmarks](research-drafts/pell-contact-primes/README.md): nine simultaneous moving prime-support tests, an explicit empty level passing every tested prime, effective-abc simple-prime bounds, a shared approximate-root exactness criterion under effective Vojta, a sharp truncated nine-support sieve and conditional infinite false full passes under Schinzel H. Written-proof drafts; first integral witness remains open.

## Correction to the fifth-cubic finite-window census

[December 23 correction notice](drafts/FIFTH-CUBIC-WINDOW-CORRECTION.md): the historical optional mod-53 fast screen used the wrong character. The unchanged public default-mode rerun through $10^{10}$ has zero hits on both signs and supplies the replacement finite-window evidence. Do not rely on the original optional `fast` mode for exhaustiveness. The full surface remains open.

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
