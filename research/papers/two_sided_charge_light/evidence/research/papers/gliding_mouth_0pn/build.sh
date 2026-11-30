#!/usr/bin/env bash
# Typeset only. No physics or figure computation is launched by this script.
set -eu
cd -- "$(dirname -- "$0")"
mkdir -p build
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build manuscript.tex > build/pass1.log 2>&1
BIBINPUTS=.: BSTINPUTS=.: bibtex build/manuscript > build/bibtex-console.log 2>&1
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build manuscript.tex > build/pass2.log 2>&1
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build manuscript.tex > build/pass3.log 2>&1
cp build/manuscript.pdf manuscript.pdf
if rg -n '(^!|LaTeX Warning: (Citation|Reference)|There were undefined references|Overfull \\hbox)' build/manuscript.log; then
  echo 'Typesetting diagnostics require inspection.' >&2
  exit 1
fi
printf 'Built manuscript.pdf\n'
