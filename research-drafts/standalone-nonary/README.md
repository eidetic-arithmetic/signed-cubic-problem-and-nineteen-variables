# The Hasse principle for nonary cubic forms

**Research draft — 23 December 2026.** Strengthened standalone review edition (28 pages); not peer-reviewed or formally verified.

[Read the paper (PDF)](Hasse.pdf) · [LaTeX source](Hasse.tex) · [Earlier public nonary manuscript](../eight-variable-reduction/nonary/nonary.pdf)

The proposed main theorem is that a cubic form over the rationals in nine variables has a nonzero rational zero if and only if it has a nonzero zero over every `Q_p`. The statement includes singular forms. The real condition is automatic for an odd-degree homogeneous form. A consequence is a terminating algorithm for nonzero integral zeros of homogeneous nonary cubic forms. This is not a decision procedure for arbitrary affine cubics.

## What's new in this edition

This edition gives standalone arguments for the weight descent, determinant case, contact and rank bounds, finite-field estimates (including the finite-coefficient microlocal argument and subsequent lift), prime-power estimates, simultaneous progression sieve, mixed-modulus summation, marked-prime cancellation, and singular-series and real-integral limits. The December 23 proof audits reported no remaining specific gap after the revisions, including the final review of Sections 7–8. The estimates are delicate and independent specialist scrutiny is still needed. No claim of independent priority for all the methods, or of Lean certification, is made.

The original title and author credit in the supplied manuscript are preserved. This standalone edition is published alongside, rather than replacing, the earlier conditional eight-variable reduction. In particular, the general eight-variable signed integral feasibility problem remains open.

## Reproduction

Run the three arithmetic regression scripts with Python 3 and assertions enabled:

```sh
python3 check_endpoints.py
python3 check_progression.py
python3 check_high_powers.py
pdflatex -interaction=nonstopmode -halt-on-error Hasse.tex
pdflatex -interaction=nonstopmode -halt-on-error Hasse.tex
pdflatex -interaction=nonstopmode -halt-on-error Hasse.tex
```

The source is self-contained; the two companion TeX files preserve the separate derivations integrated into it. The earlier audit reports that the three regression scripts passed, including 370 endpoint profiles, 6,968 level comparisons, 50,568 pivot comparisons, 27,096 extra-digit exclusions and 765 two-variable shifts. These are finite checks of identities and arithmetic margins, not verification of the geometric proofs, analytical limits, or the main theorem. The archived PDF is reproduced unchanged.

## Source record

This package is a snapshot of the strengthened December 23 standalone edition. Git blob IDs of the original files:

| File | Git blob |
| --- | --- |
| Hasse.pdf | `18ad5ff21dcb3ffca4e6e110f1b601bbd9a2df15` |
| Hasse.tex | `b7e57c5b00e7e62a509aca788c4c363437c67519` |
| check_endpoints.py | `29131b5ca37e36fc5a8c219eef23b1feed2c0d9a` |
| check_high_powers.py | `0a54d8a325baddcb046e59aebabf97046685ffad` |
| check_progression.py | `3dc0130029774fc70bdde0d470d5e6496b63095c` |
| finite-field.tex | `a9736f64d72785496e1dcbff17050673486026e7` |
| flag-sieve.tex | `5d6624052a0d2e66558aa1fb41e415f1989a8ed0` |
