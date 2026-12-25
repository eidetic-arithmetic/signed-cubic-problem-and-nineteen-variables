# Fixed-spacing supplement

Read fixed-spacing.tex or the accompanying PDF for definitions and proofs.

## Reproduce the integer enclosures

Python 3.10 or later with its standard library suffices. From this directory run

```sh
python3 certificate.py > check.txt
diff -u certificate.txt check.txt
sed 's/^J=20000$/J=40000/' certificate.py > fine.py
python3 fine.py > fine.txt
diff -u fine-mesh.txt fine.txt
```

The finer check changes the integration grid and leaves the gamma-product truncation and fixed-point scale unchanged. A successful run has six strictly positive margins. For the first three cases a is three times the inert prime density, b counts linear factors and s sets the prime cutoff. For the last three cases a is three times the upper dimension k, b100 is 100 times B, and h is the lower bound h_0. The lower endpoint of each final margin is rounded down. Page 8 explains the recurrences. A grid comparison tests stability. The directed inequalities at either resolution suffice without extrapolation.

The integer script does not certify the cited analytic inputs, the limit arguments, or the full local lower bound. No parameter enumeration is used in this supplement.

## Compile

Run pdflatex fixed-spacing.tex twice with a standard TeX Live installation. No repository checkout or network connection is needed.
