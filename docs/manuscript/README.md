# The `.aux` files of the manuscript

`games_of_concepts.aux` and `games_of_concepts_si.aux` are what LaTeX writes when the manuscript and the SI are
compiled; they hold every label with its number and page. `tools/eqlabels.py` reads them and writes
`docs/equations.dox`, from which the documentation gets the equation numbers. They are kept here so that the
numbers come from one source.

**When the manuscript changes:** compile it (on Overleaf: *Logs and output files*, then *Other logs and files*,
download the two `.aux`), put them here, then

```
cmake --build build --target equations      # rewrites docs/equations.dox
cmake --build build --target doc
```

and commit the three files. Current version: the manuscript of 2026-12-10 (99 labels) and its SI (19 labels).
