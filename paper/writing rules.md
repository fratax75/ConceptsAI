# Writing rules — "Conceptual learning and its learner via nonlinear games of knowledge"

Kept up to date. Last change: 2026-12-15 (the SI pointed to by paragraph at each use; the sections Introduction, The complexity of learning, The learner of the game of concepts).

## 1. How the work is conducted

- **Trust region.** Assume, go as far as possible, see what was learned, restart. Slowly, step by step, pruning: a step is taken only when it is seen to be the only choice.
- **Bottom up.** The work goes up the tree of the problem to its root and comes down from there. Basic mathematics tied to physics; the answers are in the past, to be adapted,
  generalised, and then simulated. Theory first, numerics after.
- **Who does what.** The user reads and decides. I write, check and test.
- **The manuscript changes only when the user decides.** Everything else goes into `equation_check.md`: one section per topic, each with the equations as they stand, the question,
  the check (a derivation or a script), the verdict, and proposals that wait for a decision.
- **Before any edit** the file is copied to `archive/<name>_before_<what>_<date>`.
- **Every number comes from a script** in `theory_figures/`, with a docstring and a results file beside it.
- **Every reference is read before it is cited**, and the `comment` field of its entry in `references.bib` says when and how much of it was read. A reference given from memory is
  marked as such until it is verified.
- **What stays out of the paper:** the conjecture that the mind runs these operators.

## 2. Writing the manuscript

- One new idea per sentence. No symbol beyond those defined. A quantity is introduced by what it is made of, at its first use.
- Steps are shown in equations, not as instructions in prose. General first, special cases after.
- No forward references (figures excepted) and **no anticipation**: a section is not named by its outcome.
- **Positive language.** What exists is the enabler of what comes next. A limit is written as a requirement for the next step, never as a failure of what was done.
- **Names flow from the discussion**; they are not announced.
- The number of lines given to a point is the importance given to it. One equation among many gets one sentence.
- Derivations go to the SI, one SI section for each section of the main text, cited in order.
- **Section 3 has subsections only**, no paragraph heads (user, 2026-12-07): a new move is opened by its first sentence. The minimum number of equations: several statements that
  belong together go in one numbered equation, and what can be said inline is inline.
- Each use of the SI points to the paragraph that supports it, by name: `(\SIpar{key})` renders "(SI, *The name of the paragraph*)"; the paragraphs of the SI carry `\label{si:par:key}`. A whole SI section is pointed to with `\SIsec{label}` where an equation rests on all of it (Section 2). No pointer at the head of a section.
- The paper will be shortened considerably once the theory is complete: only what is needed stays.

### Words

- The three kinds of concept (user, 2026-12-07): **unitary** (changes nothing of what the record holds), **invertible** (changes the background and not the hidden concepts),
  **selection** (changes both, as a measurement in quantum mechanics). Not used any more: "symmetry" for a kind of concept, "reversible", "concept that loses information"; and it
  is not stressed that a selection cannot be undone, since with its outcome and its generator it is read the other way.
- **Hidden** concepts of a record, not "latent" (a latent variable is, in machine learning, a quantity of each sample: our description).
- The game is the **self-consistent game of knowledge**; in the title, **nonlinear** games of knowledge.

- **Concept, implementation, description** (2026-12-06). The *concept* is the operator, defined in the form of Lie by the functions its transformation does not move
  ($p^2+\omega^2$ for the sine); it is the same in every representation. Its *implementation* is the transformation that carries those functions into one another, written in a
  representation: the generators, matrices, numbers. The *description* is the position $s_k(t)$ of a sample along the concept, and along a stream a path. Finding the generators of the
  transformations of a set of records is finding an implementation, not the concept: this is what separates the work from the discovery of symmetries.
- The language of quantum mechanics where it applies: population, probability, pure and mixed state, density operator, observable, eigenvalue. A **selection** is our word for a
  concept that loses information (in quantum mechanics, a measurement).
- Not used: "context"; "footprint" for a probability.
- $\tilde{\ }$ marks a true value ($\tilde F_o$, $\tilde z_i$) and what belongs to the concepts not yet known ($\tilde Q^a$, $\tilde s_a$).

## 3. Citations

**Why.** What the papers of machine learning show is the leaves of a tree: a model is assumed, tried on datasets, and compared in a table. A table compares leaves; it does not say
what makes them differ. To see that, one goes up from a leaf along its branches to the point where the paths part. This work starts from the root and comes down. A theory at the root
reaches every leaf: put under special conditions, its equations resemble what is done in machine vision and elsewhere. That resemblance is a sign that the root is the right one; it
is not a debt.

**The rules.**
1. **No equation of the paper is original, and each is cited to its source**: the rule of Bayes; quantum mechanics (the density operator of von Neumann and Landau, the pair of
   Schrödinger, the two states of Aharonov, Bergmann and Lebowitz); the solitons and the pairs of Lax; the spin glasses and the directed polymer; the conditions of Nishimori; the
   mean field of Hartree. What is new is the setting in which they are used.
2. **A later work with a similar equation in another problem is not cited.** A resemblance of formulas is not a reason.
3. **A work of machine learning is cited for what we use of it, where we use it:**
   - a *method* — when we compute with it. In particular, a work that computes the implementation of a concept (the generators of a transformation, as matrices) is cited when
     we compute an implementation that way;
   - a *test or a dataset* — in the table where we make the comparison.
4. **One sentence for the field**, when the implementations are computed, of the kind: "the computation of the implementation of the concepts related to the affine
   transformations of images has brought significant advances in the classification of images [the one to three main papers]". Not before.
5. **Who computes the operator from the data.** When the learning of $R$ is studied, the works that compute *the operator, and not its matrix*, are searched and cited there. The
   works that learn a generator as a matrix and then classify with fixed points solve another problem; their references are kept in `references.bib` and in the notes for that time.
6. **The defence against any referee** is the pair: the equations are cited to their old sources, and the tests of the last section show that the learner built on them does better.
7. Prior work is brought in positively and plainly, in as few lines as its place deserves, never defensively. **Accuracy of each attribution is a hard rule.**
8. The trimming of the citations now in the text is the user's, later.

**The paper** has three main parts: the problem (Section 2), the cure (Section 3), and the final tests.

## 4. Files, build, checks

- `games_of_concepts.tex` (main), `games_of_concepts_si.tex` (SI; it reads the labels of the main text as `M-eq:…`), `references.bib`, `fig_*.pdf`, `theory_figures/` (scripts and
  results), `archive/` (dated copies).
- Build: `pdflatex games_of_concepts; bibtex games_of_concepts; pdflatex` twice; the same for `_si`; when labels move, main, SI, main.
- After every edit: no undefined references, no overfull boxes, no forward references in the main text, every SI citation also in the main text, SI sections cited in order.
- Line numbers quoted to the user are those printed in the PDF.
- Working documents: `handover_summary.md` (the plan and the state), `equation_check.md` (the checks and the proposals), `literature_evidence_operator.md` and
  `literature_learning_a_concept.md` (the reading notes), `numerical benchmark tests.md` (ideas for comparisons and tests), this file.


**Section 3.6, Text (from 2026-12-08).** The principles first, with their credit (Harnad 1990; Vong et al. 2024). Text is part of the description of a record of the senses. Transformers and the other works reached from our equations are not discussed in the paper; they give the tests. A learner keeps fixed points in the wider sense of Section 2; say what is kept.

**Section 3.1, the algebra (from 2026-12-10).** The relations among the concepts, the constants $f$ of $[R^k,R^l]=f^{kl}{}_mR^m$, are their **algebra**; an implementation carries it in its numbers, a learner of concepts keeps it. For text the weak form is used and stated as a working assumption: the concepts of the records with their algebra are common, a language is one reading of them, and its grammar is the algebra in that reading. "Grammar" is used in this sense only. Whether languages share more than this is not claimed.
