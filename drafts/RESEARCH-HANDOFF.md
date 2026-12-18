# Resume the cubic-wall investigation

**Objective.** Given one polynomial of total degree at most three with integer coefficients, decide whether it has a zero over the signed integers, or prove that no such algorithm exists. The number of variables is part of the input. Our immediate goal is a theorem advancing one side of this question. A result for a specified subclass counts if its hypotheses are recognizable and its conclusion concerns actual integer witnesses. Keep track of every extra equation, inequality, domain restriction, and externally checked computation.

**Starting point.** Use the current `main` of `jasongray1649/Math`. The last research revision used for this handoff is `2910ec1ddaf49553a6feab80e2eb09cfb1f1ffce`. From `Arithmetic-Renormalization/`, the working folder is `foundations/what-forces-eid/eisenstein-divisors/`. The links below are relative to this handoff so they work in a checkout or on GitHub.

Read [The Cubic Wall](The-Cubic-Wall.pdf), especially §§5–6 for the divisor theorems, §9 for the four cross-program propositions and their research assignments, and §10 for the implications for the unrestricted problem. Its editable text is [The-Cubic-Wall.tex](The-Cubic-Wall.tex). Read [Eisenstein Divisors](Eisenstein-Divisors.pdf) for the underlying reciprocity calculation and the full-lattice norm algorithm. The parent manuscript is [What Forces Eid?](../What-Forces-Eid.tex). Go directly to §130 for the secant machine, §138 for the limits of refutation procedures, §153 for the Brauer-trivial negative example, and §§159–163 for the Gram guard, divisibility and tower results. The [benchmark supplement](../Benchmark-Fibres-After-the-Brauer-Test.md) contains the equations, surviving cases and existing witnesses. The [active register](../../../planning/Eidetic-Arithmetic-Active-Research-Plan.md) locates the broader campaigns. [sources.tex](sources.tex) links the individual papers at the inspected versions.

## Even inputs after §12

For each eligible prime below one million the certificate provides an x with D(x)=p d, 31·43 dividing d, and an actual cube root of 2 modulo the entire cofactor d. Run `python3 check_even_primes.py`. At arbitrary eligible p, both exponents e=1,2 must be considered; the exact replacement is a primitive norm from the pure cubic field, with all local conditions soluble. Section 12 proves that at any c with 3 not dividing its 2-adic valuation, each fixed horizontal algebraic curve on the surface has only finitely many integral points. A polynomial or Pell curve repeatedly giving new bases for the same c cannot extend the odd-input section. The uniform problem is still to produce even one successful base for every p. The almost-prime argument can force arbitrarily many selected good factors, but can leave two unwanted factors with inverse characters.

## Subsequent results in §11 of The Cubic Wall

Read §11 before repeating the two starting experiments. Every honest additive cubic correction reading the trace alone has infinitely many false signed symmetric reports, even with both trace and height reported as one. The equal-to-honest-trace slice itself can be protected. Whether more general report readings or circuit-specific terms suffice remains open. On the divisor side, a polynomial section provides infinitely many composite witnesses at every nonzero input with exponent of two divisible by three. Concentrate on the other even inputs, particularly arbitrary eligible primes in the shared-prime case.

Section 11 also gives an exact norm-progression algorithm for the discriminant-49 example, a counterexample to the proposed generic-flat multiplicity rule, exact ranks for two visible Pell registers, and a fixed-slice decision for the tower discriminant when the two indicated coefficients are nonzero. General kernel decidability and a universal tower collision theorem remain open. Run `python3 check_wall_audit.py` alongside the three baseline programs.

## First choice on the undecidability side: eliminate one Gram guard

Write \(s=v^\top v\). The known universal construction has a cubic score
\[
 B=\|Y-vv^\top\|_F^2+\sum_a\ell_a(v,Y)^2+z^2-s^2.
\]
On expansion the two quartic terms cancel. On the region \(z\ge s\), a zero certifies every quadratic gate in the source circuit. A computable replacement of this *entire guarded test* by one bare signed cubic, preserving both yes and no instances, would prove undecidability.

Start with §9.4 before devising a correction. For the free product table in dimension at least four, every degree-three additive correction depending only on \((v,z)\) and vanishing at honest reports still has false zeros at \(z=1<s\), even with positive semidefinite, entrywise nonnegative integral reports. Four adjustable diagonal errors absorb a prescribed squared length. Circuit constraints that see those errors are outside this obstruction.

**First experiment.** Give a proposed checker one actual reading of the report matrix, beginning with its trace. Write down precisely how that reading enters the single equation. On the slice where the reading agrees with the honest report, compute the integral symmetric error lattice. Determine which squared Frobenius lengths occur there, including off-diagonal errors. Can those lengths still absorb the underreporting discrepancy on an infinite sequence of inputs? A collision theorem for a specified larger class of checkers is a useful result. A construction that passes this experiment must still rule out all other false reports and give lifts of all true computations. Charging a second equality to certify the reading would restore the original problem.

The alternative universal source is already concrete: five fixed secant centers on one smooth cubic simulate two counters under a fixed regular language. The missing theorem would turn existence of an executable accepting word of unbounded length into existence of one integer point on a computably produced cubic. Use two histories with distinct legal suffixes to test any proposed summary for false splices. The starting surface already has integer points.

## First choice on the decision side: make a prescribed-trace divisor with good factors

Put \(D(x)=27x(x+1)+7\). Determine for arbitrary fixed \(c\in\mathbb Z\) whether \(wD(x)=y^3-c\) has an integer solution. The Eisenstein integer giving \(D=N(\alpha)\) satisfies \(\operatorname{Tr}\alpha=1\). The existing full-rank lattice-coset theorem cannot enforce that exact trace by choosing a ray class.

The conditional answer is precise. Assuming prime values for admissible irreducible quadratics, the rejected inputs are exactly \(c=2^a m^3\), \(a=1,2\), \(m\ne0\), where no prime \(p\mid m\) has both \(p\equiv1\pmod3\) and \(2^{(p-1)/3}\not\equiv1\pmod p\). Every rejection in this rule is proved unconditionally. The general positive direction is open here. The rule is proved for all \(|c|\le10{,}000\) by actual witnesses and the rejection theorem. The earlier paper also gives the exact simultaneous answer on seven specified input primes. The density-one theorem for fixed-length lists leaves individual exceptional inputs unresolved.

**First experiment.** Attack the positive direction for one nonexceptional cube class on a prescribed progression. Construct a value of \(D\) all of whose factors allow a cube root. A composite value suffices. The almost-prime theorem can supply at most two factors, but at \(D(5)=817=19\cdot43\) the two nontrivial characters of 6 cancel, although 6 is a cube at neither prime. For unit inputs on a fixed support, §9.1 proves that the exact observable is the span of the individual character rows. Determine which row spaces actually occur on the progression; a finite list of abstract possibilities does not prove realization. For split primes dividing the input, retain their valuations separately. A solution for one new infinite family is worth writing up even if uniform realization remains out of reach.

Two shortcuts have already failed. Every finite menu of values of \(x\) misses some soluble input. Conversely, replacing the fixed \(c\) by a freely varying nonconstant polynomial \(C(z)\) of degree at most three makes existence automatic. A proposed counter encoding must actually constrain its state.

## Where the other programs can change the answer

**Cubic optimization.** The [canonical Lean ledger](../../../../Cubic-Integer-Optimization/Canonical-End-to-End-Lean/CANONICAL-LEAN-LEDGER.md) identifies the audited optimizer through recession rank five. §9.3 transfers it to exact levels on one-sided domains: if \(F\) has minimum \(m\le b\), restrict to residue classes with \(F\equiv b\bmod(b-m+1)\); on each such class a minimum of \(b\) decides occurrence. The next theorem is an effective cover of a genuinely sign-changing zero set by recognizable one-sided charts or other decidable terminals. For moving fields try to construct the two independent growing readings on the *same* lattice point required by [Threshold Descent and Planar Lattice Access](../../../../Cubic-Integer-Optimization/Single-Cubic-Inequality-Unboundedness/Complexity-Supplement/Threshold-Descent-and-Planar-Lattice-Access/Cubic-Threshold-Descent-and-Planar-Lattice-Access.tex). A theorem on bounded-below minima alone does not decide a level a polynomial can cross without attaining.

**Transcendentals and integral geometry.** Start with [Integral Carriers of Elliptic Period Families](../../../engines/E0-eid-category/transcendental-constitutions/elliptic-carriers/Integral-Carriers-of-Elliptic-Period-Families.tex) and §9.2. On benchmark 3, put \(N=6t^3+t^2+1\). For \(N\ne0\), integral solutions of \(yz(y+z)=N\) correspond exactly to integral points on \(Y^2=X^3+16N^2\) with \(X\ne0\), \(X\mid4N\), \(X\mid Y\), and \(4N/X\equiv Y/X\pmod2\). The geometric \(j\)-invariant is constant. Carry the two marked functions and parity through every reconstruction, section and base change. The next result should control *varying integer bases*. At the fixed base \(t=5\) every local test passes and the integral fibre is empty. On benchmarks 1, 2 and 4, known integer points serve as positive controls. In the numerical-period route the proposed transfer is an effective period name vanishing precisely on empty inputs, together with enumerable complete zero identities on its image.

**RG, memory and negative certificates.** The [marked RG paper](../../../flagships/physics-adelic-rg/dynamic-seam-unit-heights-and-brauer-histories/marked-coarse-graining-and-unit-rank/Marked-Coarse-Graining-and-Unit-Rank.tex) explains how to glue over one common hidden label. For the mass formulation in §3 of *The Cubic Wall*, an input-computable positive lower bound on nonzero native mass would decide the covered class; an approximation error alone leaves zero unresolved. For proof search, compare the smooth order-three surface with the smooth Brauer-trivial model of *What Forces Eid?* §153. The latter is empty by an elementary size inequality on the integral coset. A proposed complete refutation calculus must handle both and preserve positive controls. Path-memory bounds can falsify specified finite transcript interfaces; an unrestricted integer coordinate can hold unbounded information.

## Reproduction and repository workflow

Run these commands from the working folder. They need standard Python 3.

```sh
python3 verify_eisenstein.py
python3 check_range.py
python3 check_bridges.py
```

Expected baseline: all 729 character profiles verified; 9,975 witnesses and 25 proved exclusions among the first 10,000 positive inputs, with largest first successful \(x=64\); and passing checks on the block example, 91 elliptic fibres, residue-level transfer and explicit Gram collisions. These are finite regression tests. The general propositions have written proofs; the named Lean audit belongs to the optimizer.

For a substantive extension, record the precise statement and proof, supply a reproducible check when applicable, rebuild the affected PDF and source ZIP, and commit those and the editable source in this folder. Preserve concurrent changes elsewhere in the repository. Report which hypothesis was removed or which explicit family defeats it, what remains open, and the verified commit on `main`.
