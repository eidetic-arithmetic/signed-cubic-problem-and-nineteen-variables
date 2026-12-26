# Fifth cubic finite-window correction — December 23, 2026

This notice concerns the optional `fast` screen in [check_benchmark_window.cpp](check_benchmark_window.cpp) and the census in [Two local obstructions on a column of the fifth cubic](Two-Local-Obstructions-on-a-Column-of-the-Fifth-Cubic.pdf), §2. The equation is

$$
(3x-1)y^2+xz^2=x^3-2 .
$$

**The historical fast run is not an exhaustive screening argument.** Its mod-53 test uses the character of $x$, whereas the necessary character in the proof must be that of $a=3x-1$. The separate unfiltered public default run at the same height reproduced zero hits; the finite-window statement through $0<|x|\le10^{10}$ retains this replacement evidence. The two real signs are included. The original PDF, source and computations are preserved as historical versions; do not use the original optional `fast` mode as an exhaustive search. No unrestricted nonexistence assertion is made.

## Correct necessary screen

Reduction gives $x\mid y^2-2$, so every odd prime dividing $x$ has $2$ as a square, and the signed odd part of $x$ is $\pm1\pmod8$. The possible residues of $(x,y\bmod4)$ at modulus 16 are $(2,2),(5,1),(5,3),(6,0),(13,1),(13,3)$. Combining with the odd-part condition gives $x\equiv2\pmod{16}$ and $y\equiv2\pmod4$. Modulus 9 forces $x\equiv1\pmod3$.

For $a=3x-1$ one obtains $(3z)^2\equiv-53\pmod{|a|}$. When $53\nmid a$ the Jacobi symbol of $-53$ modulo $|a|$ is 1. Because $a\equiv1\pmod4$, the sign of $(-1/|a|)$ is $\operatorname{sgn}(x)$. Quadratic reciprocity, using $53\equiv1\pmod4$ (and $-1$ a square modulo 53), therefore gives

$$
\left(\frac{3x-1}{53}\right)=\operatorname{sgn}(x).
$$

A safe inexpensive screen computes the residue of $3x-1$ in $0,\ldots,52$, accepts either sign if it is zero, and otherwise compares its nonzero quadratic character to the sign of $x$ (retaining the compulsory mod-3 condition). A source change to the older C++ file would accordingly replace `int m=(x%53+53)%53;` with `int m=((3*x-1)%53+53)%53;`, retaining the following `if(m && qr[m]!=(x>0)) continue;`. We deliberately leave the old source byte-identical for comparison with historical runs; the unfiltered invocation below is the supported replacement evidence.

## Concrete counterexample to the old screen

At $x=898$, the two characters are $(x/53)=-1$ and $((3x-1)/53)=1$. The primitive first row $(A,B)=(30,1)$ produces $y=-30$ after the required mod-4 condition; its square target $803705$ is a nonsquare. Thus the old screen discards an actual row before reaching the square test, not an exhibited integral point.

Nevertheless this fibre is locally soluble everywhere. Here $x=2\cdot449$, $a=2693$, $N=x^3-2=2\cdot5\cdot11\cdot6583189$. At 2, fixing $y=2$ makes the resulting $z^2$ a unit congruent to 1 modulo 8. For odd primes $449,2693,5,11,6583189$ one has nonsingular residue pairs $(y,z)$ respectively $(30,0),(0,423),(1,2),(1,4),(1,1650510)$. For any other odd $p$, the two value sets $ay^2$ and $N-xz^2$ each have $(p+1)/2$ members in $\mathbb F_p$ and hence intersect; since $axN\not\equiv0\pmod p$, an intersecting solution is nonsingular and lifts. The real fibre is nonempty.

## Replacement evidence

The public source [at the audited revision](https://github.com/eidetic-arithmetic/signed-cubic-problem-and-nineteen-variables/blob/fd6d009e20f3b788bc24809a0f34b9ebcc7c0fe9/drafts/check_benchmark_window.cpp) has SHA-256 `fc823612abcd080ad9542e691c3861a9a657778419e40e1028f31970d4a30b80`. The independently recorded December 23 replay of that exact source gives the following (rows count parametrizations with multiplicity):

| Range, mode | Primitive rows | Positive tests | Negative tests | Hits |
| --- | ---: | ---: | ---: | ---: |
| $10^8$, default | 10,511,910 | 5,256,255 | 5,255,661 | 0 |
| $10^9$, default | 105,112,183 | 52,555,456 | 52,556,733 | 0 |
| $10^{10}$, historical fast (incorrect screen) | 262,787,735 | 131,392,265 | 131,395,470 | 0 |
| $10^{10}$, default (replacement) | 1,051,139,309 | 525,567,649 | 525,571,667 | 0 |

The default mode uses neither optional screen. Reproduce the corrected evidence without changing the archived code:

```sh
g++ -std=c++17 -O3 check_benchmark_window.cpp -o census
./census 10000000000
python3 -I check_column53.py
```

The [public replay excerpt](fifth-window-public-replay.txt) records the actual counts and shifted control runs. The [finite checker](check_column53.py) was freshly replayed when preparing this notice; the 10¹⁰ run was not freshly repeated on this publication turn. Its source is preserved from the December 23 independent audit. The 4,716 residue figure in the small checker refers only to candidate `x` through 10⁶ off both divisibility cases; it is not a count of solutions or locally soluble fibres.

The separate local column rank and saturation calculations in §1 and the conditional signed-variable reductions do not depend on the obsolete fast screen. The original sparse checks beyond the window do not extend the covered range.


**Status update — December 26, 2026:** [Eugene Go’s December 20 point](../research-drafts/fifth-cubic-extended-window/EXISTENCE-CORRECTION-2026-12-26.md) settles global existence. The finite-window correction above remains valid.
