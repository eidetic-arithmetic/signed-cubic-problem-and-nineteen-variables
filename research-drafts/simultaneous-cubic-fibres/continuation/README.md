# Simultaneous local selection on integral cubic fibres — continuation through §17

**Research draft, source checkpoint December 22, 2026. Public draft release December 25, 2026.** Jason Gray, assisted by OpenAI. This exact-source continuation supplements the [earlier §§1–13 public edition and PDF](../README.md); that edition is preserved unchanged.

[Complete manuscript, §§1–17 (LaTeX)](Simultaneous-Cubic-Fibres.tex) · [Original proof and computation guide](Simultaneous-Cubic-Fibres/README.md) · [Exact source manifest](SOURCE-BLOBS.tsv) · [Checksums](SHA256SUMS)

## New results and limits

- **Theorem 14.1:** the predicted order of magnitude for the fixed-spacing problem if at most six distinct inert-prime divisors outside the fixed input support are allowed, all exceeding $X^{1/10}$. For products of rational linear factors the allowed primes may be required simple. This is not strict all-prime avoidance.
- **Theorem 15.1:** keep two of the original shifts fixed and vary the constants in the extra linear forms. When $k\beta<r_K$, a positive proportion of the tuples of constants have at least a constant times $(\log H)^{r_K-k\beta}$ common clean inputs; at equality the result gives existence for a positive proportion. This does not fix the third shift.
- **Theorem 16.1:** for a general fixed integral cubic polynomial $P$ with $P(0)=0$, an appropriate progression of constants $h$ has, outside an arbitrarily small exceptional fraction, clean counts of the order $T/(\log H)^\beta$ for inputs $t\le T\asymp H^{1/3}$. This also works after discarding reducible cubics.
- **§17:** exact symmetric finite counts through $10^9$ and a different population of dyadic progression experiments through $10^{10}$. The fixed-spacing one-exception estimate is $2C+S_1\ge .23385 H$ in the notation of the proof, hence $C+S_1\asymp X/\log X$. The strict clean lower bound is still open. The signed comparison gives an upper estimate $E_{\rm mid}+2K+\frac32 C+R+\frac12D_1\le .843897H$ while the target $.222H$ remains open.

The proof uses external analytic and geometric inputs with their stated hypotheses. The finite computations validate numerical margins, selected local identities and tables, not the full analytic arguments. There is no Lean formalization or independent full proof audit in this continuation.

## Dates and provenance

Original two-root/fibre work started in [44fcd836](https://github.com/Jason1649/Math/commit/44fcd8363dd461ac1c964a7a7c1bc91e15a3330c) (December 22, 06:24 UTC); the six-exception result was recorded at [0a229eaf](https://github.com/Jason1649/Math/commit/0a229eafde0d1b423a9db07a617fbe6c8e41c6f0) (08:30 UTC); varying-extra-shift and vertical-constant results at [81c6b2e0](https://github.com/Jason1649/Math/commit/81c6b2e07b06e9e42b2eccceca99dbaa2926d384) (08:48) and [fc5fe7b8](https://github.com/Jason1649/Math/commit/fc5fe7b811a63fdfea186dcd5ca9fdd3fe05a0f1) (08:50); consolidation [b2682d07](https://github.com/Jason1649/Math/commit/b2682d07ecd2ff2df0e4458b1fde4553291a7fe3) (18:40) and final source pin [2d7431e2](https://github.com/Jason1649/Math/commit/2d7431e2ba8e37dec2091ba7366f0bbd41367406) (23:29:02 UTC). The source commit links record original provenance and may require private repository access; all the selected proof-bearing source, small tables and scripts for the continuation are here. The original source dates, author credits and text are unchanged. The supplied private source directory does not contain a compiled main PDF for §§1–17; a new build was attempted but the available pdflatex installation lacked its format and cached tectonic lacked its LaTeX bundle. This is therefore a source-only public draft alongside the earlier PDF, not a newly compiled edition.

## Reproduction and fresh finite checks

Run from this directory with Python 3.11+, a C++17 compiler and assertions enabled:

```sh
sha256sum -c SHA256SUMS
python3 -B checks/simultaneous.py
python3 -B checks/moving.py
cd Simultaneous-Cubic-Fibres
for f in */*.cpp; do g++ -O3 -std=c++17 "$f" -o "${f%.cpp}"; done
(cd cubic && python3 -B verify.py && python3 -B certificate.py)
for f in advance/certificate switch/check line2/bounds tail/verify tail/check middle/check determinant/check group/check compare/test surface/verify direct/verify incidence/check; do python3 -B "$f.py"; done
```

All 16 Python entrypoints and seven C++ builds passed in the December 25 independent replay with Python 3.12.16 and GCC 14.2.0. In particular: 801 selector inputs, five prime-power image checks, 100 cyclic units, local images through 4096 and 6561, 100003 pointwise comparisons, signed counts through $10^4$, all stored totals and consistency checks, one-exception margin .2338545626904722, marked and direct coefficient tests, seven incidence intervals and seven determinant decompositions. Independent tail comparisons at $10^7$ and determinant trial checks through $10^6$ passed. Full historical large enumerations through $10^9$ and $10^{10}$ were not rerun. The underlying 73 original source/dependency files all matched their pinned Git blob identities locally and in the staged public Git objects. [See the original computation guide](Simultaneous-Cubic-Fibres/README.md) for full regeneration and TeX build instructions.

```sh
pdflatex -halt-on-error Simultaneous-Cubic-Fibres.tex
pdflatex -halt-on-error Simultaneous-Cubic-Fibres.tex
```

The new draft does not imply general three-shift avoidance; see [Three consecutive cubic norms](../../three-consecutive-cubic-norms/README.md) and [Arithmetic records](../../arithmetic-records/README.md) for later already-public advances.
