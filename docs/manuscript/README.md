# The `.aux` files of the manuscript

`games_of_concepts.aux` and `games_of_concepts_si.aux` are what LaTeX writes when the manuscript and the SI are
compiled; they hold every label with its number and page. `tools/eqlabels.py` reads them and writes
`docs/equations.dox`, from which the documentation gets the equation numbers. They are kept here so that the
numbers come from one source.

**When the manuscript changes:** whoever compiles it (pdflatex in Claude's workspace, by the standing rule;
on Overleaf the files are under *Logs and output files*, *Other logs and files*) puts the two `.aux` here, then

```
cmake --build build --target equations      # rewrites docs/equations.dox
cmake --build build --target doc
```

and commits the three files. Current version: the manuscript of 2026-12-10 (99 labels) and its SI (19 labels),
compiled with pdflatex (TeX Live 2023).
