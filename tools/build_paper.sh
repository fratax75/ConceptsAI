#!/bin/sh
# Compile the manuscript and the SI (pdflatex, bibtex), put the PDFs in paper/, the .aux files in docs/manuscript/,
# and regenerate docs/equations.dox. Run from anywhere; needs pdflatex and bibtex.
set -e
root=$(cd "$(dirname "$0")/.." && pwd)
build="$root/build/paper"
mkdir -p "$build"
cp "$root"/paper/games_of_concepts.tex "$root"/paper/games_of_concepts_si.tex "$root"/paper/references.bib "$root"/paper/fig_*.pdf "$build"/
cd "$build"
for name in games_of_concepts_si games_of_concepts; do
  pdflatex -interaction=nonstopmode "$name.tex" > "$name.log1" 2>&1 || true
  bibtex "$name" > "$name.blg1" 2>&1 || true
  pdflatex -interaction=nonstopmode "$name.tex" > "$name.log2" 2>&1 || true
  pdflatex -interaction=nonstopmode "$name.tex" > "$name.log3" 2>&1 || true
done
pdflatex -interaction=nonstopmode games_of_concepts.tex > games_of_concepts.log4 2>&1 || true      # the references to the SI
pdflatex -interaction=nonstopmode games_of_concepts_si.tex > games_of_concepts_si.log4 2>&1 || true   # the references to the main text, in a clean build
grep -c "undefined" games_of_concepts.log4 | sed 's/^/undefined references in the main text: /'
grep -c "undefined" games_of_concepts_si.log4 | sed 's/^/undefined references in the SI: /'
grep -o "Output written on [^(]*([0-9]* pages" games_of_concepts.log4 games_of_concepts_si.log4 | sed 's/.*Output written on //'
cp games_of_concepts.pdf games_of_concepts_si.pdf "$root/paper/"
cp games_of_concepts.aux games_of_concepts_si.aux "$root/docs/manuscript/"
python3 "$root/tools/eqlabels.py" "$root/docs/manuscript/games_of_concepts.aux" "$root/docs/manuscript/games_of_concepts_si.aux" -o "$root/docs/equations.dox"
