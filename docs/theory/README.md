# Theory notes

Notes that explain the formulas and the derivations behind the classes, kept beside the code; what is settled in them is
summarised in the paper later. They are written in Markdown with LaTeX formulas (`$...$`), read on GitHub or in an editor,
and they are not part of the Doxygen pages. Every number in a note comes from a check script next to it, with its results
file committed (standing rule: every number from a script; statements quoted from memory are marked, and none enters the
paper before it is checked on a source).

| note | what it holds | checked by |
|---|---|---|
| `concepts_algebra_skills_memory_game.md` | a working paper (12-12): the ladder of algebras as the stages of learning (learning a concept demotes an invariant to an amount; the index as what a stage must learn; closure as the criterion), skills as implementations supplied by the body, memory as the representation of Heisenberg, the fixed points of a transformer, software against humans, the question of the best complete set of concepts; what it asks of the code later | `check_ladder_of_algebras.py` → `check_ladder_of_algebras_results.txt` |
| `text_in_transformers.md` | where text is encoded in a transformer, part by part, from the literature; one vector per word and shared operators (the field, and our own §8 test); the dictionary from the transformer to our equations; the educated guess of where text sits; the tests that decide, and test 1 run on GPT-2 small (§7a) | `check_word_algebra_gpt2.py` → `check_word_algebra_gpt2_results.txt` (needs the model in `models/hf`, 526 MB, not in the repository) |
| `generators_and_laws.md` | one concept, three objects (12-12, from the user's question): the implementation (a matrix on points), the generator (the vector field on functions, the `Concept` of the code) and the law (a polynomial in the generator set to a value, the Casimir with its value, whose kernel is the family); the law is derived from the generator as the minimal polynomial of its implementation; the sign between matrices on points and vector fields; where the manuscript (3.1, 3.2) and `polynomial_concepts.md` mix the roles, with the rewriting proposed and not applied; the two classes `PolynomialOperator` and `Concept` (composition), the law normalised with its unit, active alignment | `check_generators_and_laws.py` → `check_generators_and_laws_results.txt` |
| `algebra_primer.md` | a primer for reading the class `Algebra` and §2 of `algebra.md`: why commutators, the adjoint matrices, Killing and its signs, the derived algebra, ideals, derivations, invariants, a change of alphabet; worked by hand on Heisenberg, the plane, the turns of space and degree two | `check_algebra_primer.py` → `check_algebra_primer_results.txt` |
| `algebra.md` | the algebra of a set of concepts (constants, closure, invariants, words, dictionaries) for the class `Algebra`; records as representations of the algebra, the game in the record space, a background that is not Gaussian, the split between the record space and the pixels (for `Record`, `Implementation`, `Potential`, `Closure`) | `check_algebra_note.py` → `check_algebra_note_results.txt` |

The notes of the paper's package (`polynomial_concepts.md`, `equation_check.md`, the reading lists) stay with the paper;
these notes refer to them by name and section.
