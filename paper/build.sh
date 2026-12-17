#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
for source in manuscript supplement; do
 if [ "$source" = manuscript ]; then job=MTI_Manuscript; else job=MTI_Supplement; fi
 for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error -jobname="$job" "$source.tex" > "$source-build.log" || { tail -24 "$source-build.log"; exit 1; }
 done
 grep -E 'Warning|Overfull|Output written' "$source-build.log" || true
done
