#!/bin/sh
set -eu
cd "$(dirname "$0")"
for pass in 1 2; do
    pdflatex -jobname=Simultaneous-Cubic-Fibres -halt-on-error -interaction=nonstopmode '\AtBeginDocument{\date{22 December 2026\\Research draft, sections 1--13}\hypersetup{pdftitle={Simultaneous local selection on integral cubic fibres},pdfauthor={Jason Gray}}}\input{Simultaneous-Cubic-Fibres.tex}'
done
