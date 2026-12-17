#!/usr/bin/env bash
set -eu
for pass in 1 2 3; do
 pdflatex -interaction=nonstopmode -halt-on-error -jobname=MTI_Manuscript manuscript.tex > build.log || { tail -24 build.log; exit 1; }
done
grep -E 'Warning|Overfull|Output written' build.log || true
