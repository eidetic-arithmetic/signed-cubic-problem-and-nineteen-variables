# Verification and provenance

Research draft, not a formal proof certificate or independent full proof audit. The manuscript PDF and TeX are the original paired source artifacts from the December 23–24 development, with matching last-edit commit `8bebb63c58080bcbe84a98ea7af73b946f159f50`. No mathematical claims were changed in this export. Provenance source snapshot: `5f55c4b58c4c184373ffebab660592a9c71a0adb`. Original Git blob IDs are recorded in SOURCE-BLOBS.tsv.

The included standard-library Python 3.10+ script was independently run during export and returned exit code 0:

```
1 382711007762556
2 52426803073034
3 948519979946
All comparisons passed.
```

It checks the directed numerical inequalities described in the appendix, not all global analytic arguments, nor the clean eighth obstruction pattern. No Lean verification is claimed.

Run from this directory: `python3 checks/records.py`. To rebuild the TeX, run `pdflatex -interaction=nonstopmode -halt-on-error Arithmetic-Records.tex` twice with standard TeX Live packages. This export preserves the committed PDF byte-for-byte rather than substituting a newly typeset edition.
