# Removing the Gram inequality

## Handoff, 25 December 2026

The objective is to represent an arbitrary system of quadratic
equations by one unguarded cubic over the signed integers. The usual
cubic uses a product matrix and one lower bound on a reported height.
See [the formulation](active.md#the-question) and the
[program map](../../../research/cubic-transfers/Proof-map-2026-12-25.md).

**Can a checker use the whole matrix and change any cubic terms away
from truthful reports?** [Theorem 1](active.md#pulling-rank-back)
excludes every computable such compiler, even with extra quadratic
coordinates. Any positive definite weighted residual score works.
The decisive dimension is that of the pullback's critical locus.
Seventeen independent equations ensure that any cubic with this
score belongs to the decidable range.

**Can it change even the truthful scores while keeping their zero
test?** [Theorem 2](active.md#keeping-only-the-honest-zero-test)
only needs the test on a quadratic graph above a positive input.
A pair of opposite reports agrees in every active coordinate of a
low-dimensional cubic and disagrees on multiplication.

**Can one false instance defeat every honest correction?** [Yes,
with every proper sublist soluble](fixed.md#statement). The
[44 equations](fixed.md#a-chain-of-quadratic-characters) combine
quadratic characters at one common signed integer. [Exact
checks](check_fixed.py) include a second example with an explicit
integer witness after each deletion. The proof works even for
noncomputable choices of correction.

**When does local solubility suffice for a cubic with arbitrary
lower terms?** A [quadratic parametrization](fixed.md#a-local-to-global-theorem-for-cubic-pullbacks)
spanning the ambient space and pulling the cubic back to degree
four with critical codimension at least 43 suffices given smooth
integral local points at every prime. [Differentiating the top
cancellation](fixed.md#the-rank-cannot-collapse-along-a-divisor)
excludes every divisorial collapse to fibre rank two. In the
remaining [linear-factor case](fixed.md#the-graph-of-the-quotient)
the image itself supplies the leading real point for two quadrics.

**What would still settle undecidability?** A computable verdict
reduction from an undecidable family without that honest test would
suffice. Allow preprocessing, restricted source families and changes
of witness. A route through honest multiplication must explain how
it avoids the opposite reports. For the fixed-instance method the
open problem is to force the same conclusion with only the honest
zero set prescribed. Specify the field of the test. The integral
honest test on a fixed negative input alone would allow a nonzero
constant.
