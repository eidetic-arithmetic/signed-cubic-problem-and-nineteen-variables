# Pell orbit compatibility on the conic

**[What the nine supports cannot see](PARITY.md)** · [PDF](PARITY.pdf) · [Sharp truncated count](PARITY.md#8-sharpness-before-the-large-prime-factors) gives $\asymp_L B/(\log B)^{9/2}$ balanced candidates on empty levels passing contacts through $B^\alpha$ and any fixed prime list. [Transporting all nine signs](PARITY.md#5-transporting-the-empty-example) gives unbounded full passes on empty levels under Schinzel's Hypothesis H. [Branch descent](PARITY.md#7-a-cutoff-for-every-direction-and-norm) proves separability for every rational direction and nonzero norm. With the effective line input, the squarefree part of $H$ pays for the height up to the direction and norm cost. [The sharp one-third cost](PARITY.md#9-where-a-stopping-proof-would-have-to-act) explains why the determinant alone does not force a cheap enough direction. The unrestricted first hit remains open.

**[A shared approximate root is exact](SHARED.md#two-moduli-with-losses).** Above an effective cutoff, one integer within a small power of $|x|$ of the target root suffices even with a small power lost from each of $3x-1$ and $q$. This includes large common factors. [The remaining step](SHARED.md#what-this-bounds) is to locate such a representative across the moving companions.

**[Nine simultaneous prime tests](CONTACTS.md#a-bound-before-the-square-test).** The surviving Pell triples in a dyadic level range number at most $O(X/(\log X)^{9/2})$. [An empty level](CONTACTS.md#an-empty-level-passes-all-nine-tests) passes all nine at every precision, including both cubic supports. The convergent reciprocal sum leaves the first hit open.

**[A38 seed-uniform poles & paired balance](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Uniform-Poles.md)** prove exact $\Delta_{\min}(E_t)=-2^8 3^4 t_{\mathrm{sf}}^6 Q_5(t)$, odd-multiplier coprimality to $p\mid t$ ($p\ne 53$), seed-uniform return cost $\sum_{i>1}\log|n_i|\ge c_0 n^2\log|t|$ via `VojtaConjecture` (#24) + `LangSilvermanConjecture` (#31), and polynomial balance $|t_+|\asymp_{\mathrm{poly}}|t_-|\asymp_{\mathrm{poly}}|M|\asymp_{\mathrm{poly}}|x|$ without isolation.

**[Two boundary chords](TRANSFER.md)** give a denominator-two starting point and a Zariski dense family avoiding any finite prime set with at most three denominator prime factors. The output level still has poles. Integral existence remains open.

**[Prime denominator test](DENOMINATORS.md)** converts each integral level into a simultaneous representation by two quadratic forms. [Mixed signs](DENOMINATORS.md#composite-failure-and-the-exact-cost-of-guessing-signs) explain the false hit at 5986. Uniform existence remains open.

**Boundary probes.** [Joint raw cuts and determinant mass](RAW.md) compute the leading finite charge under V. [Two invariant values recover the level](TANGENT.md#1-the-pair-remembers-the-level) even under separate unimodular reductions. [Chord separation](TANGENT.md#2-how-many-probes-can-save-height) bounds the number of cheap directions. [Continued fractions](TANGENT.md#3-exact-search-for-every-cheap-direction) find every exceptionally cheap probe at a supplied point. Open first-hit problem. Find a way to exploit the quartic values jointly beyond the [repeated determinant ratio](TANGENT.md#5-what-survives-of-the-shared-determinants).

**Which primes can we name before seeing a conic witness?** [Exact local floor](PRIME-STREAM.md#2-the-exact-floor) · [Three independent odd-order prime divisors modulo 24](PRIME-STREAM.md#9-three-different-primes-forced-without-height-hypotheses) · [Candidate generator](prime_catalogue.py). [Sparse auxiliary windows](PRIME-STREAM.md#3-a-prime-stream-with-no-input-level) eventually capture every genuine level. [Full reciprocity and real phase imitation](PRIME-STREAM.md#5-simultaneous-imitation-on-the-entire-stream) explain why their prime counts alone cannot certify an integral point.

**Open crown jewel.** Under V, [the second largest private cubic prime bounds the first](PRIME-STREAM.md#the-second-prime-already-bounds-the-first) and gives a finite level search after decidable exceptions. Bound that remaining index from the equation, or force an occupied finite prefix. [The spacing distinction](PRIME-STREAM.md#8-a-spacing-test-which-the-imitations-can-fail) · [Local checks](prime_stream.py).

**First conic search, both signs and unrestricted height.** Every hit requires [absolute companion above 500 million](POLAR.md#2-entire-pell-orbits), [absolute M above 100 million](POLAR.md#3-the-opposite-end-of-the-conic) and [primitive direction weight $3A^2+B^2$ above two trillion](POLAR.md#4-a-centered-residue-for-the-entire-ratio-fiber), with $A/B=|y/z|$ reduced. [Counts](polar-run.txt) · [Reproduction](POLAR.md#5-reproduction-and-limits). No V input for these searches.

**Open crown jewel.** Generate sufficient prime overlap without a point. [Pool eight unlabeled supports](MIXED-LINES.md#2-proof) into one exact hyperplane at overlap product above $8(x^2+2)$. Under V a fixed fraction above one sixth of the combined log mass suffices at a large first point after decidable exceptions. [Cut generator](mixed_lines.py).

**What every optimal program reveals on the conic.** Under V at sufficiently large isolated points with the stated prime budget, [all thirteen normalized additions are forced](GATES.md#2-proof-for-individual-gates). Count primes occurring in [six or seven triples](GATES.md#3-an-anonymous-prime-count-suffices) to recover candidates despite [errors in both lists](GATES.md#4-a-shared-error-budget-for-two-lists). [Two tables sharing seeds](GATES.md#7-two-tables-force-the-labels-at-the-input) force an invertible monomial encoding of the matched pair up to paid units. [Incidence checks](check_gates.py) · [Blind decoder](blind_gates.py).

**Crown jewel still open.** Find a computably bounded list of those prime sets before seeing a witness. Generic optimality fixes the operations, leaving their numerical inputs unknown.

**One pair now realizes all four local losses.** [Injective encoding up to signs](FOUR.md#1-an-injective-encoding-with-the-prescribed-jacobian) · [sharp degree for prescribed orders](FOUR.md#2-arbitrary-multiplicities-and-a-sharp-degree-theorem) · [exact local counts](FOUR.md#3-exact-finite-precision-on-all-four-branches). The pair $(x,M^2(3x+1-6M))$ works simultaneously. Its local losses do not automatically pay the global Newton charges.

**Open crown jewel.** Force [two sufficiently accurate integers](FOUR.md#both-labels-corrupted) for one hit. Either matched pair of supports suffices even with quantified errors. [Rigidity under V](FOUR.md#6-rigidity-of-approximate-labels-made-with-powers-and-roots) limits adaptive multiplicative formulas with unbounded powers and roots. [Checks](check_four.py) · [Certified lattice decoder](noisy_four.py).

**Conic first witness · crown jewel still open.** [Pool Newton discounts before clipping](NEWTON.md) across arbitrarily many presentations. [Two blocks can jointly cost zero](NEWTON.md#8-strict-saving-over-the-best-single-block) in a test example. On the conic, under V at large isolated points, [the two determinant identities](NEWTON.md#5-the-two-exact-determinants-on-the-conic) still cost $(2-3/K+o(1))\log|x|$ with all coefficient primes, even after optimizing shifts and weights.

[Joint reading formula](JOINT-WINDOWS.md) · [all ten determinants and the remaining gap](JOINT-WINDOWS.md#5-changing-charts-and-testing-the-proposed-discount). Every generically independent original pair loses rank on log prime mass $(2+o(1))\log|x|$ under the same hypotheses. Three readings suffice everywhere. The pairs $(M,y),(q,z)$ cover the leading charges between them. Can a single admissible comparison actually use both savings to bound the first occupied companion? [Cut checks](check_newton.py) · [Window checks](check_joint_windows.py).

**[Local lifting on both cubic surfaces](SPARSE-LIFTS.md#1-a-local-lifting-theorem).** Under effective truncated Vojta, at a large isolated witness every rational auxiliary solution of bounded term and variable count with bounded coefficient prime product extends over an entire surface neighborhood. Exponents and auxiliary heights are unrestricted. [Coupled sparse systems](SPARSE-SYSTEMS.md#1-what-can-be-selected-for-free) also give a first conic search bound without an isolation assumption on the integral point if a comparison is produced with bounded additions and initial prime product. Multiplication, division, integer powers and rational root extraction are free.

**What can be tested without knowing the witness height?**

* [Addition count and multiplicative groups](ADDITIONS.md#1-count-additions-alone) permit boundedly many finite algebraic choices of rational generators with arbitrary multiplicative reuse. [One-prime elimination](ADDITIONS.md#3-a-pivot-at-one-prime) removes a generator even when earlier valuations cancel almost all of its order.
* [Sparse real systems](SPARSE-SYSTEMS.md#2-the-transferable-statement) compress constructible relations over a group generated by initial units and a rational tuple isolated in a real sparse system of arbitrary degree. The replacement has bounded algebraic degree and small height. The result extends to integral bases with a nonzero log pluricanonical section outside a computable proper subset under the same height input.
* [Testing a rational lift](SPARSE-LIFTS.md#5-preserving-the-specified-rational-branch) allows positive-dimensional auxiliary fibers. A failure of tangent surjectivity suffices at an isolated integral point. The conclusion gives an étale lift of bounded generic degree and rational local power series. [A quantifier warning](SPARSE-LIFTS.md#6-a-sharp-warning-about-quantifiers) shows why allowing one universal real test would change the problem.
* [Addition tests](check_additions.py) · [Rotation tests](check_sparse_systems.py) · [Local branch tests](check_sparse_lifts.py)

**Crown jewel still open.** Force one of these certificates at a first conic hit with budgets computed from the equation alone. Integer isolation leaves two real directions free, so it does not by itself supply the [local obstruction](SPARSE-LIFTS.md#1-a-local-lifting-theorem).

**[Moving comparisons by prime support, §1](PRIME-COMPARISON.md#1-first-comparison-theorem).** Under effective truncated Vojta, a bound on the product of distinct primes in a single projective comparison gives a computable first search budget, even for unbounded entries and singular matrices. [Section 8](PRIME-COMPARISON.md#8-a-free-set-of-primes-of-unbounded-product) charges only primes exhibiting a small nonzero valuation gap. The central open question is how to force a comparison with bounded charged product whenever a witness exists.

**Which auxiliary choices can be compressed?** With the same height input the following results apply to balanced integral conic records above an effective cutoff at isolated points, or outside finitely many computable decidable curves and points for first search.

* [General integral bases, §9](PRIME-COMPARISON.md#9-transfer-beyond-cubic-equations) extend the relative unit and constructible compression estimates to integral points on any smooth geometrically integral variety over the rationals with a nonzero log pluricanonical section on a smooth normal crossings compactification, outside a computable proper closed subset under effective V.
* [Relative unit equations, §2](PRIME-COMPARISON.md#2-a-relative-estimate-for-a-nondegenerate-sum) bound the projective height of a minimal vanishing sum’s rational multipliers by an arbitrarily small multiple of log witness height plus a constant times one plus the log of their joint prime product. No initial multiplier height bound is required.
* [Polynomial constraints and finite algebraic outputs, §5](PRIME-COMPARISON.md#5-compressing-an-entire-system-at-the-same-record) preserve a fixed constructible relation over the same record while shrinking rational inputs. This gives first bounds for comparisons selected by any fixed family with finite geometric output fibers.
* [Arbitrary radical inputs, §6](PRIME-COMPARISON.md#6-arbitrary-radical-orders-before-additions) permit complex roots of unbounded orders before bounded arithmetic on inputs of bounded joint prime product. [Nested rational roots, §7](PRIME-COMPARISON.md#7-unbounded-nested-rational-roots-even-after-additions) permit arbitrary rational root choices even after additions in a bounded circuit. These are separate results. [Exact finite checks](check_prime_comparison.py) cover the algebra.

**[Both exact Gram bases](ANGLES.md).** Under effective Vojta, a power saving in one fixed invertible mixed determinant at a large isolated point forces a finite lift or a shared quadratic direction of small height. Two nonproportional successes for the same bases force a common finite cover of even degree at least four and a finite list of simultaneous growth exponents. This applies even without a gap between successive minima. Finding a successful comparison with a bound independent of witness height remains open.

**[Exact second diagonal](DIAGONAL.md).** Under effective Vojta, a fixed power saving over fourth-root comparison cost at a large isolated point forces a rational lift to one of finitely many computable non-Galois covers of degree at least three. Section 5 constructs false records with both diagonals exact and full comparison cost at every modulus. The first occupied companion remains unbounded by this method.

**[One isolated witness](./ONE.md) · [Arbitrary mixed matrices](./MIXED.md) · [Sharp partial records](./RIVALS.md)**. Bounded arithmetic with small rational constants and arbitrary rational roots cannot lower a sufficiently large isolated first companion under V. A fixed mixed comparison budget now gives a finite search without any determinant restriction except that the matrix be nonzero. No uniform first budget is known.

For balanced first columns $v,w$, minimize $\max(\|Q\|_\infty,|\det(v,Qw)|)$ over all nonzero integral matrices. The automatic bound is $O(|x|^{1/4})$. Two exact Gram determinants and the shared first diagonal still allow this full cost at every fixed congruence precision. A successful bound must exploit more of the second diagonal or another feature such as minimality. [Matrix checks](./mixed_check.py) · [Polynomial family generator](./mixed_rivals.py).

**[All seeds at one companion](./PENCIL.md) · [Separation across companions](./SEPARATION.md)**. Using effective truncated Vojta, a computable constant bounds all signed integral hits per $q$. For isolated points, every fixed polynomial relation between two sufficiently large companions forces the same point up to signs of $y,z$. The cutoff depends on the polynomial. A last occupied companion is still unknown.

[Finite unit readings](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Finite-Readings.md) decide supplied families of seeds with a hidden square. The companion results need no unit formula. They constrain multiplicity and spacing, while a single isolated hit outside every supplied family remains possible. See [the exact checks](./check_pencil.py).

**[Two primes before finding a witness](./BLIND.md) · [Independent Pell square classes](./WINDOW.md)**. Using effective truncated Vojta, only boundedly many shifts in a sufficiently short logarithmic window per balanced seed can pass. Near a genuine hit outside decidable exceptions, the square classes have nearly full rank. There is still no last companion bound.

For every sufficiently large balanced seed, two primes chosen for an interval of length at most $\sqrt{\log|k|}/10$ in that window reject all but boundedly many positions. Run `python3 -B check_blind.py` and `python3 -B check_window.py`. [Critical Galois boxes, §§7 and 9](../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/three-tools/Critical-A.md) handle fixed norm budgets and polynomial equalities on critical blocks. Here the norm $k^2-24$ grows, and the square root is a further variable without a supplied critical block.

**[Private primes and short Pell exponents](SUPPORT.md)** · Under effective truncated Vojta, after decidable exceptions, each of $x,M,3x-1,q,y,z$ has private simple prime product $>|x|^{1-\eta}$ and the balanced exponent satisfies $|n|<\eta\log|q|$ for any fixed rational $\eta>0$ beyond an effective cutoff. The companion remains unbounded in this reduction. The proof applies the surface inequality twice. Scalar Roth alone stops at the critical exponent. Run `python3 -B check_support.py` for the affine intersection checks.

[Growing prime menus](MENU.md) strengthens the fixed-prime obstruction. Even after seeing the exponent-zero candidate, choosing among all primes through $\log B\,\log\log\log B/2000$ and all prime divisors of $q$ can miss a rejection at a prime dividing $3x-1$. The unrestricted orbit question remains open.

[Paper 10](../README.md) · [Original sieve](ORBITS.md) · [Tangent Tensors §§25–29](../../../research/tensor-galois/diophantine/README.md)

**Open.** We have neither an integer point nor an exclusion of the entire surface $(3x-1)y^2+xz^2=x^3-2$. We can rule out one proposed uniform solution. No fixed set of prime tests on the common exponent works, even if one adds the primes dividing the moving companion $q$ and tests to unlimited precision.

## The two moving divisors

Start with the exact first determinant $xM=y^2-2$. Set
$$
 k=x-3M,\quad q=3k+1,\quad u=3x-1,\quad H=xk+M-6.
$$
Then $uq=9H+53$ and $F=(3x-1)y^2+xz^2-x^3+2=x(z^2-H)$. The Pell equation $(x+3M)^2-3(2y)^2=k^2-24$ preserves $k$. It gives a sequence of candidate values of $H$. An actual point needs a square in the integers.

| Given information | Consequence | Source |
|---|---|---|
| $0<\lvert q\rvert\le5\cdot10^8$ | No integral point, at any height | [Orbit intersection and sign](POLAR.md#2-entire-pell-orbits) |
| $q=166$ | No rational point, despite local integral points | [Polar descent](README.md) |
| Bounds on exponent and seed difference | Effective finite search without a supplied $q$ bound | [Quartic and parity proof](CUTS.md) |
| Primitive $(a,b)$ with $b^2-3a^2$ a positive square | Explicit $\lvert x\rvert<10002 b^6\lvert a^2x-2aby+b^2M\rvert^3$ | [Moving split directions](SPLIT.md) |
| Fixed primes and all primes of $q$ | One exponent can pass at every precision, with a nonsquare elsewhere | [First family](ESCAPE.md) |
| Also require every reindexing to have large seed difference | False candidates still exist and pass the split bounds | [Second family](MOVING.md) |
| Also require an integer $z$ matching the whole $q$ and fixed conductor, with small real error | Zariski dense false triples exist in a regime with $x$ much larger than $q$ | [Shared root](JOINT.md) |

## What would have to change?

One sufficient positive result would force a direction with $b^2\lvert a^2x-2aby+b^2M\rvert\le C\lvert x\rvert^{1/3-\eta}$ at a first point, for computable $C,\eta>0$ in the split family. Another would give a computable ceiling on $|q|$ there. The quartic argument recovers the earlier fixed determinant search in orbit coordinates. Its elementary even-index estimate and the split estimate are independent of height conjectures.

The most demanding examples here pass a moving $q$ test. Requiring $u\mid 9z^2+53$ as well would force $xu\mid F$ since $\gcd(u,9x)=1$. In the subquadratic error range at large height this gives $F=0$, exactly as in Tangent §25. Thus a proof explaining how to **obtain** this second divisibility at a sufficiently close candidate would be substantive. Merely imposing it leaves a search. The order-index recovery of Tangent §26 starts from a global pair of determinant forms. It does not produce a bound on that index.

## Reproduction

Run in this directory with Python 3 and SymPy, assertions enabled.

~~~sh
python3 check.py
python3 orbits.py
python3 check_cuts.py
python3 split.py
python3 escape.py
python3 moving.py
python3 joint.py
~~~

The last three construct examples. The first two reproduce the polar arithmetic and the finite divisor exclusion. The middle two verify polynomial identities and residue calculations. The infinite assertions use the written arguments. These are research notes without Lean verification or independent review.
