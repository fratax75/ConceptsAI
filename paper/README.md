# The paper

The manuscript *Conceptual learning and its learner via nonlinear games of knowledge* and everything that goes with
it, moved into the code repository on 2026-12-12 (user's decision) so that one pull updates everything.

| | |
|---|---|
| `games_of_concepts.tex`, `games_of_concepts_si.tex`, `references.bib`, `fig_*.pdf` | the manuscript, the SI, the references (each with a `comment` that says how much of it was read), the figures |
| `games_of_concepts.pdf`, `games_of_concepts_si.pdf` | the last compiled versions |
| `handover_summary.md` | the plan of the paper and where the work stands, by date |
| `equation_check.md` | the notes, one section for each topic (§41 points to the theory notes of the code, `docs/theory/`) |
| `literature_*.md`, `numerical benchmark tests.md`, `polynomial_concepts.md`, `writing rules.md` | the reading, the tests, the note on polynomials, the rules of the manuscript |
| `theory_figures/` | the check scripts, one formula one script, with their results, and `fig_memory.pdf` with its script; the scripts of the old Section 4 stay here uncited |
| `game/` | the Python prototype of the first step: the reference for the numbers of `Game`, not code to keep |
| `archive/` | dated copies of the manuscript before each edit, and `figures_dropped_2026-12-12/`, the figures dropped from the core manuscript with their scripts and data (kept, though git now holds the history as well) |

**Rules (standing).** The manuscript changes only when the user decides, and is archived in `archive/` before each
edit. Every number comes from a script. Every reference is read before it is cited. After every edit of the manuscript
or the SI, compile and commit the `.aux` files to `docs/manuscript/` with the regenerated `docs/equations.dox`:

```
tools/build_paper.sh          # pdflatex + bibtex into build/paper, the PDFs back here, the .aux to docs/manuscript, equations.dox
```
