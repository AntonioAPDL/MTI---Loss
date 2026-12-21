#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1797595200 FORCE_SOURCE_DATE=1
build=$(mktemp -d)
trap 'find "$build" -maxdepth 1 -type f -delete; rmdir "$build"' EXIT
job=MTI_Manuscript
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -jobname="$job" \
    -output-directory="$build" manuscript.tex >"$build/build.log" ||
    { tail -30 "$build/build.log"; exit 1; }
done
grep -E 'Warning|Overfull|Underfull|Output written' "$build/$job.log" || true
if grep -Eq 'Warning|Overfull' "$build/$job.log"; then exit 1; fi
cp "$build/$job.pdf" editorial/artifacts/
