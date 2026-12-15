# Handover — "Conceptual learning and its learner via nonlinear games of knowledge" (title until 2026-12-07: "Learning from first principles via self-consistent games of concepts")

Rewritten 2026-12-06 on the user's instruction: this file now holds the plan of the paper and, briefly, where the work stands. The rules are in `writing rules.md`. The full record
up to this date (every round, reading and check) is `archive/handover_summary_until_2026-12-06.md`; the checks and proposals, section by section, are `equation_check.md` (§1–§26).

## 1. The plan (user, 2026-12-06)

**The paper** has three main parts: the problem (Section 2), the cure (Section 3), and the final tests, which are to show that this is not "Bayes for physicists": a learner built
on these equations does better than what exists. The equations are cited to their old sources, and the tests carry the novelty.

**The order of the work.**
1. *Now:* address the six points below (done on 2026-12-06 as far as section 26 of `equation_check.md`; the user's ideas on the packet are awaited).
2. *The user collects the papers* (the list is in `equation_check.md`, 25.4 and 26.6) and we read them. The literature is then closed.
3. *When the theory is complete:* shorten the paper considerably; then numerics with **pure states**, for images and for text. At that time, collect and read the papers on text
   (linear orthography; the mathematics in linguistics).
4. *Then mixed states*, with tests on what current models cannot do, and on what they do, showing that this system does better.

**The six points.**
1. One more iteration on the packet (the user has ideas). Pieces on the table: the action with a phase for a stream (§25.2); the family $\psi_0=1/\theta$ (§26.4); the caution that
   the closure $\ell=g\psi_0^2$ has a solution only for one frame parameter (§26.4).
2. Close the literature at the same time.
3. The rules on citations: in `writing rules.md`, section 3. Ideas for comparisons and tests found while reading go to `numerical benchmark tests.md`.
4. Concept and symmetry are different things. The concept is the operator ($C=p^2+\omega^2$), defined in the form of Lie by what its transformation does not move; its
   implementation is the transformation in a representation, numbers; $s(t)$ is the description of the implementation in one case, and the place of text. A summary is now in 3.1.
   To develop: the physics of $s(t)$; text.
5. Eq. 9 read the other way makes records from a held record, the generators and a path of frames. A short paragraph is now in 3.2. To develop.
6. The biorthogonal structure and more: $\pi$ and $\beta$ as the Jost functions of an inverse scattering problem in which $\ell$ is the potential and the soliton the posterior; a
   representation that extends to several frame parameters and gives the packet from first principles. See §26.4.

## 1b. The packet theory, first step (2026-12-06) — `equation_check.md` §27–§28; DRAFTED in the manuscript as Section 3.8 (Eqs. 45–54, lines 953–1027) for the user's pass

The user's direction: one linear equation for $\pi$ and $\beta$ together as the wave function, with $\ell$ in it; in one frame parameter it gives the hierarchy; in several, build the
mean field from it and compare with Eqs. 35–36 and with what the literature did. A new subsection at the end of Section 3 will hold it; then everything is shortened.

What was found (checks: `theory_figures/check_packet_stream.py`):
- **The action** $\mathcal A[\beta,\pi]=\int d\tau\langle\beta|\partial_\tau-\mathcal L|\pi\rangle$, $\mathcal L=D^{kl}p_kp_l+\ell$: its two equations are the rule of Bayes forwards and
  backwards; $\langle\beta|\pi\rangle$ is the evidence; $d\langle M\rangle/d\tau=\langle[M,\mathcal L]\rangle$ exactly. It is quantum mechanics in imaginary time with a pair of functions
  (Zambrini); one complex function would obey a nonlinear equation.
- **The bound for a stream** (27.2): $\ln Z\ge\int d\tau[\langle\ell\rangle-D\!\int|\partial\psi|^2-\langle v^2\rangle/4D]+\frac12(H_T-H_0)-\mathrm{KL}_0$, for a posterior $\psi^2$ and a
  velocity $v$ tied by continuity; the bound of the manuscript is its case at rest. Checked: 5.1027 against 5.1018.
- **The frame of the packet along a stream obeys Ehrenfest** (27.3); at rest it is Eq. 35. Centre: Newton's law, mass $1/2D$, potential $+\ell$. Gaussian packet: (27.4), which is
  Kalman–Bucy for a quadratic record. Checked on a moving bump: 1.35 % of the evidence missed, mean within 0.04.
- **The profile**: a product in the packet's coordinates gives for each coordinate a problem of one frame parameter with a record that changes (27.5): Eq. 36 with time; Eq. 37 applies
  to each.
- **Literature on the mean field in several dimensions**: Halperin–Lax and Zittartz–Langer 1966 (read): Hartree's equation for chance structures, the evidence given and the coupling
  found — this settles the caution of §26.4. Mézard–Parisi: another question (the average over backgrounds). For a given potential: the quantum dynamics of molecules (Dirac–Frenkel,
  Heller, time-dependent Hartree, sums of products) — from memory, PDFs listed in §27.7.
- **Verdict given to the user:** Eqs. 35–36 are what the first principle gives; no better single mean field known; the systematic improvement is a sum of a few products.
- **Drafted (user's instruction, 19:23):** Section 3.8 "The wave function of the frame" with paragraphs The pair (45–46), The action (47–49), The bound (50, tied to Eq. 14),
  The frame of the packet along a stream (51–53), The profile along a stream (54), The record made of the pair; SI S4 paragraph with derivations and numbers. Before:
  `archive/games_of_concepts_before_wave_function_subsection_2026-12-06.tex` (and `_si`). Main 34 pages, SI 21.
- **User's decisions (19:23):** if Eqs. 35–36 come out of the equations there is no better approach — settled; next, shorten everything (30+ equations) around this theory; BEFORE
  shortening, read papers on text, which may refine the ideas; then numerics.
- **Awaiting:** the user's pass on Section 3.8 (points to look at: §28.1); the user's own ideas on the packet; the user's PDFs on text (§28.3, items 10–19). I read items 1–9 myself.
- **Text, first thought (§28.2):** a symbol $w$ as an operator $\mathcal T_w=e^{\ell_w}e^{D^{kl}p_kp_l}$ on the frame, a sentence as their ordered product; known as the series of
  Schützenberger / hidden Markov / observable operator models (from memory); the matrices fixed up to a change of basis = implementation; limits: power-law correlations need a tree
  (Lin–Tegmark), and binding (Harris, Lambek).

**The sixteen PDFs of 2026-12-06 are read** (how much of each: `references.bib`; digests: `literature_evidence_operator.md` §9). Not obtained: Landau 1927, Madelung 1927 (not
essential, §27.6); list C of §25.4 (classics). Correction: Widder 1944 is not the theorem on mixtures of exponentials.

## 2b. 2026-12-10 to 12-12: the code, and one line in the manuscript

The code ConceptsAI is built in the user's repository (`fratax75/ConceptsAI`; plan and state in `conceptsai_plan.md` of the claude.ai project): `Concept` and
`Algebra` written, tested and merged. The theory notes written beside the code are in `docs/theory/` of the repository (`equation_check.md` §41 lists them).
**Manuscript edited on 2026-12-12** (user's decision): one addition of three sentences in Section 2 naming the fixed points of a transformer (feed-forward keys and
values, read by a gate; attention over the context; an orbit stored point by point), reference `geva2021` added. Archived before the edit. Equation numbers unchanged.

## 2a. Where the work stands (2026-12-07): the new Section 3

**Plan of the day (user).** A: shrink Section 3 to a minimal section with the streamlined theory, derivations in the SI. B: the literature on text.

**Done (A).** New Section 3 "Learning by concepts" (pages 5–11, Eqs. 6–20, four subsections, no paragraph heads): 3.1 Concepts, implementation, and description; 3.2 The hidden
concepts of a record (new Fig. 2 from the video, script `theory_figures/make_fig_concepts_tree.py`); 3.3 The self-consistent game of knowledge; 3.4 The evidence as a concept for
pure states. New SI Section S4 "Learning by concepts" with the steps behind each equation. The earlier Section 3 is kept whole as Section 4 (SI: S5) until the new one is agreed,
then archived. New title applied. Main 40 pages, SI 26. Record and open choices: `equation_check.md` §29. Next, in the user's order: rounds of polishing of Section 3; then
numerics; later a subsection on text.

**Done (B), first pass.** The ten text PDFs of 12-07 read in part and twelve papers read from the web (abstract and opening): notes with links in `literature_text.md` (new);
the overview of text, the answer on "linear games", the table of who did what, what the reading asks of the theory, and the PDFs wanted: `equation_check.md` §30. Bib entries
added (not cited). Closest in mathematics: Jaeger 2000 (observable operators; equivalence up to a change of basis). Closest in concept: Harris 1957 (kernel sentences and
transformations defined by what they keep). Open for the theory: the gap (one frame of fixed size gives correlations that fall exponentially; text asks for the ladder of
descriptions of descriptions), types, text as a description. Still to read in full: Vaswani 2017, Harris 1976, Jackendoff, Gärdenfors–Warglien 2012, Friston 2010, Dayan 1995.

**First round of polishing (12-07, afternoon; `equation_check.md` §31).** The user's fourteen points applied: the linear orthography in 3.2 with Chen 1957 (read in full; check
`check_chen_series.py`); the answer to a new record back as Eq. 11; π and β defined by their probabilities; ζ, τ = t, the order (sample, frame) of the arguments; the action with
$\psi_0(\tau,\mathbf s)$ and $\sigma(\tau,\mathbf s)$; frame coordinates and the maps $M_\mu$ of the packet; sources for all names. **To do: verify the fourteen bib entries
written from memory** (marked FROM MEMORY in `references.bib`). Main 41 pages, SI 27. Next: the user's further passes on Section 3; bring back what was left out (the closure, mixed
states) in the right sequence; text.

**Reading of 12-07, evening (`equation_check.md` §32; `literature_text.md` §4).** Read in full: Friston 2010, Dayan et al. 1995, Gärdenfors–Warglien 2012, Harris 1976, and
three papers of Marcolli and co-authors on Lie algebras of grammars. Where we stand with Friston: the same quantity and the same two moves; ours exact, forwards and backwards,
with a structured model; his has action, a law of motion for the hidden states, and evidence integrated over the parameters (the idea to take: evidence over the generators to
count the concepts). The grammar Lie algebras are of trees, not of generators on records: complementary; bridges noted (trees for maps as words for matrices; a selection as a
term of a coproduct). Verbs as generators: a dictionary in §32.3. **Still to do: verify the fourteen bib entries from memory; read Vaswani 2017, Baroni–Zamparelli 2010.**

**Second round (12-07, evening; `equation_check.md` §33).** Added to Section 3: the count of concepts by the evidence integrated over the unknowns (3.3; check
`check_model_evidence.py`); the bound of a stream as Eq. 22 with the link to Friston's accuracy and complexity (end of 3.4); new subsection 3.5 "The game, step by step" with the
closure of Nishimori as Eq. 23. SI S4 has the three derivations. Main 43 pages, SI 28. Vaswani 2017 read (pages 1–7). To do: the count of concepts on our own game when numerics
resume; verify the fourteen bib entries from memory; bring back mixed states in the right sequence.

**Text, first theory to brainstorm (12-07, night; `equation_check.md` §34; check `check_text_operator.py`).** A symbol is the outcome of a selection, a text a stream of told
labels; with the log-linear potential (the model of Arora et al. 2016) the commutator of two words is the shift of the frame along the difference of their vectors (exact); a text
to second order is the sum of its word vectors and their sum weighted by position; the harmonic limit is the Kalman filter (Belanger–Kakade 2015) and has a gap; the memory of the frame is the inverse of the gap of L, 1/sqrt(2Dc) symbols (checked), and a ladder of gaps is the thought for the power law; kinds of words
as degrees in (s, p) (conjecture; Baroni–Zamparelli read); the pair term of the series against attention (a thought, §34.9). Four points to decide with the user in §34.7. Wanted, with links in §34.8: PDFs of Arora et al. 2016, Belanger–Kakade 2015, Mnih–Hinton 2007, Chapoton–Livernet 2001, Gubinelli 2010.

**Self-attention in our model (12-07, night; `equation_check.md` §35; check `check_attention_selection.py`).** User's line: learn the transformer first; what it has is
self-attention. Result: attention is Eq. 8 with the held record selected among the records of the context; the weights are the posterior of that selection (softmax, exact), the
query-key matrix the implementation Q of the concept on the record over the noise, the output-value matrix its implementation R on the answer, the answer Eq. 11; the weight is
the element of the step exp(Dp^2) between two records; heads as amounts; a walk that restarts from a selected record has correlations that fall as the law of the selection
(no gap). The posterior-of-a-mixture reading is known (Movellan-Gabbur, Ramsauer, Singh-Buckley, Agarwal et al.); ours is its place in the triad. Scaling: Kaplan's exponents
read with the law of the samples give 42 to 53 components for nu = 2 (a reading). Reading list with links: `literature_text.md` §6 (eight marked first). Bib entries for
these to be added when read.

**12-08: the tree and its leaves; where the text sits (`equation_check.md` §36; check `check_text_field.py`).** Manuscript edited (archive
`games_of_concepts_before_fixed_points_2026-12-08.tex`, script `work/polish3.py`; 44 pages): Section 2 closes with the paragraph on fixed points in the wider sense and the search for
the fewest; Section 3.1 says that an implementation holds for its records and representation and that the concept alone is carried over. Two lines proposed and not applied (after
Eq. 11; opening of Section 3). User's rules of the day: the other works are leaves reached by fixing things in ours, the connection is not discussed in the paper; a transformer
learns implementations, not concepts; text is part of the description of a record of the senses, not a record of its own. Results: Movellan-Gabbur read in full (their Eq. 4 is the
EM bound, their attention the posterior of a selection, as our Eq. 11; no frame, free tables, no test); no Bayesian reading has given a better transformer (table in §36.3); a word
as a reading of the description (selection and frame), Eq. 8 with the answer a word; attention as what is left when the frame is integrated out (exact in the harmonic model).
Next: the model of §36.4 on the video of Fig. 2. Reading: `literature_text.md` §7 (read), §8 (wanted, with links).

**12-08, afternoon: Section 3.6 on text, first developed version (`equation_check.md` §37).** Manuscript 45 pages, SI 28 (archives `..._before_text_section_2026-12-08`; script
`work/polish4.py`). New `sec:C-text` with `eq:C-text` (24), `eq:C-word` (25), `eq:C-pairs` (26); SI paragraph "Text" at the end of S4; the two sentences on fixed points replaced
(after Eq. 11; opening of Section 3). To come, in the user's order: iterate on 3.6, then shrink it. Tests proposed in `numerical benchmark tests.md` part F (F1 word and referent,
after Vong; F2 number of tellings, after Kaplan; F3 known posterior, after Agarwal; F4 order; F5 a word made of words, after Harnad; F6 implementation and concept). Read today:
Harnad in full; Vong, Wu-Tu, Free Energy Mixer in part.

**12-08, noon: the line of Vong et al. (`literature_text.md` §10; `equation_check.md` §38).** Two wordings changed on the user's request (after Eq. 11; opening of 3.6; archive
`..._before_polish5_2026-12-08.tex`). Search of the follow-ups done; shortlist of three to read: EgoBabyVLM 2026 (the standard recipes near chance on BabyView; a fixed benchmark),
Orhan-Lake 2024 (vision alone, no word), Silva et al. 2026 (objects before words). Test F7 added (words told out of step). User's order: sharpen the theory of text, then numerics;
the user's answer on the order term (commutator of words) is pending.

**12-08, 14:34: THE PLAN (user). Numerics resume, for pure states first.** Order: (1) numerics of Section 3.5 for pure states: a readable Python code of the game and a dataset,
runs until right; (2) mixed states: theory shrunk into a subsection after 3.5, code upgraded, tested; (3) text: 3.6 sharpened, tests F1 to F7. The plan, the datasets (a controlled
stream in colour first; TUM RGB-D fr1/rpy and fr1/xyz; 3D Shapes for stage 2), the proposed layout of the code and the shortlist of papers are in `literature_text.md` §11. Open
points put to the user: the first set of concepts; exact grid against the packet for more than three frame parameters.

**12-08, 15:00: first step of the game in readable code (`game/`; `equation_check.md` §39; benchmark part G).** Exact grid over two shifts and the turn; controlled colour stream
with truth; four measures agreed with the user (path, held record, evidence gained by a concept, closure). Results at coarse 4: path exact, held record 0.05 of the contrast, the
turn gains 1.5e5, a turn that is not there costs ln 17, D and drift exact. Finding: a linear interpolation makes the turn non-unitary and biases the game; cubic is the default.
Our video in colour at coarse 2 gives the path of the earlier pipeline (19.5 degrees). NEXT: the packet (Eqs. 19-21) against the grid on three parameters; then the dilation;
then the colour; the user runs full resolution (commands in `game/README.md`).

**12-09: THE CODE IS TO BE REBUILT BOTTOM UP IN C++ AS "ConceptsAI" (user). Read `conceptsai_plan.md` first.** One code; classes from the most basic up, each with
its own test and Doxygen documentation linked to the equations of the manuscript; structure discussed before any code; then one class at a time, reviewed by the user. The
Python `game/` is the reference for the numbers only. Agreed 19:05: the class plan; standard C++ (suggested: own `Array`, PocketFFT, stb, Eigen when needed; no MPI now). Open theory: whether a polynomial in x and p is
enough for a concept (plan §4a: the user's question, Claude's reaction, a test for text). The user's reasons and the theory still open (learning R as a concept; parts as pure states; support from the data; the
status of text) are in §2 of the plan. Prior work to read: Frey and Jojic 1999-2003 (plan §6).

**12-09, 19:15: `polynomial_concepts.md` written** (is a polynomial in x and p enough for a concept: seven statements with examples, all checked by
`theory_figures/check_polynomial_concepts.py`; the rule of the product for the class `Concept`; text left open with a test, the dimension of the algebra generated by the
operators of the words). The build of ConceptsAI starts in a new chat from `conceptsai_plan.md`.

**12-09, 19:23: the algebra is the grammar (user).** How a set of concepts commute and which products vanish are the rules that make text compact; the baby learns
matrices, the adult learns the rules with a teacher. Class `Algebra` added to the plan after `Concept`, with eight small languages of known grammar as its examples
(`polynomial_concepts.md` §8a).

**12-10, 09:47: the argument on the algebra closed before the build (user).** Two questions, answered in `polynomial_concepts.md` §8b and §8c with examples checked by
`theory_figures/check_grammar_maps.py`. *Why the motions needed no stated grammar:* it was told (the chart, the function that turns a picture) and an implementation carries
its grammar in its numbers; small steps hide the order (0.026 pixel for one step of the grid); the 4913 frames can be visited; a motion has an inverse. The grammar is
stated when the concept is kept in abstract form. *Can the algebra map one language on another:* yes, with stated limits: the order of the words, entirely (G9); the
alphabet, up to the symmetries of the grammar, and words told fix the rest (G10); the implementation, up to a number (G11); different grammars, only with letters lost
together (G12). The user's assumption (one structure under all languages) is kept as an assumption, in the form "the frame is common, a language is a reading of it".
Four papers to read listed in `literature_text.md` §13.

**12-10, 10:09: the weak form goes into Section 3.1 (user's decision).** "We are in the right direction with the weak form"; one or two paragraphs in 3.1 with the word
algebra, as a reminder in the main text of where this part goes. Done by `work/polish6.py` (archives `archive/*_before_algebra_2026-12-10.*`): two paragraphs close
Section 3.1, **lines 225 to 254** of the PDF (now 46 pages). First: the constants $f$ of $[R^k,R^l]=f^{kl}{}_mR^m$ are the algebra of the concepts; an implementation carries
it in its numbers; a concept kept as an operator keeps it as a part of what is learned; relations found from the records or told. Second: what the algebra fixes of the map
between two languages; the working assumption for text (the concepts of the records with their algebra are common, a language is one reading of them, its grammar is the
algebra in that reading, mathematics is the reading in which every relation is stated); its test. SI (now 29 pages): new paragraph "The algebra of the concepts" in S4
with the numbers of `check_polynomial_concepts.py` and `check_grammar_maps.py`. One reference added and read in part: `hall2000` (arXiv:math-ph/0005032). No numbered
equation was added, so the equation numbers are unchanged; line numbers after 224 moved by 30. **For the user's pass:** the sentence on mathematics; whether "grammar"
stays in 3.1 or moves to 3.6.

**12-10, 10:20: can the game leave the grid of the pixels? (user's question; added to the notes at 10:26, nothing in the manuscript).** As in Section 2, where the grid was
removed and the work is done in the space of the records. Answer in `polynomial_concepts.md` §8d, checked by `theory_figures/check_record_as_table.py`: yes for the motions.
In the basis of the harmonic oscillator $x$ and $p$ are of band one and the turn is exact (there and back $10^{-16}$; on pixels 5.7% with linear interpolation, 0.09% with
cubic). With a Gaussian background and unitary concepts the first step runs on the correlations of pairs of records alone ($3\times10^{-14}$ against the pixels), and for
small steps these are a table of moments $\langle z|x^ap^b|z'\rangle$ with the index of the table of a concept. What stays: a cut in degree; steps small against the finest
detail; the selections, simple on the pixels; a background that is not Gaussian. To discuss when the class `Implementation` is reached (plan §4, point 4).

**Labels.** New section: `sec:concepts`, `sec:C-triad`, `sec:C-hidden`, `sec:C-game`, `sec:C-pure`; `eq:C-sine` (6), `eq:C-response` (7), `eq:C-setting` (8), `eq:C-evidence` (9),
`eq:C-F` (10), `eq:C-prediction` (11), `eq:C-operator` (12), `eq:C-ground` (13), `eq:C-hf` (14), `eq:C-limit` (15), `eq:C-action` (16), `eq:C-lax` (17), `eq:C-solitons` (18),
`eq:C-hartree` (19), `eq:C-kp` (20), `eq:C-packet` (21), `eq:C-bound` (22), `eq:C-closure` (23); new subsection `sec:C-steps` (3.5); `fig:C-tree`; SI `si:concepts`. The earlier section keeps `sec:game`, `sec:G-…`, `eq:G-…` (now Eqs. 21–69) and `si:game`.

## 2. Where the work stood before the new Section 3 (2026-12-06; equation numbers are those of the 34-page PDF)

**Manuscript.** Main text 34 pages, SI 21, both build clean (with the draft of Section 3.8). Section 3: 3.1 A function as an orbit (Eqs. 6–8; now ends with *Concept, implementation, description*); 3.2 What a
record holds (Eq. 9 the setting, *Read the other way*, Fig. 2 the tree, Eq. 10); 3.3 The game; 3.4 The evidence as a concept (Eq. 17 the recursion, with Bayes cited; Eq. 19 the
operator; Eq. 21 the symmetric form; Eq. 24); 3.5 The first way (Lax 29, KdV 31, solitons 32, trace 33, the packet 35–36, records that change 37); 3.6 The game, step by step
(the closure, Eq. 40, with Nishimori cited); 3.7 Mixed states (Eqs. 41–44, with von Neumann and Landau cited; *Classification*). The SI still uses the word "context" and the
symbol $\tilde x$ in the descriptions of the November tests.

**Numerics are paused** until the theory is complete. Then: pure states first (the packet in the place of the grid on the video, with three and then six frame parameters; the
loop that finds one more concept), then mixed states.

**Proposals that wait for a decision** (all in `equation_check.md`): two paragraphs on the wave function in two pieces, in 3.4 and 3.5 (§25.2); the third paper of von Neumann for
Eq. 42 (§25.3); rewording "three kinds of concept" as three kinds of action when 3.2 is restructured (§26.2); the two rules, product and sum, on the tree (§22.2); the rules for a
test (benchmark file, part D).

**Open questions of theory.** The packet along a stream from the action $\mathcal A[\psi,\sigma]$ (by hand only). The closure in several frame parameters. What a learner
classifies with when there is no list of invariants. The order of selections that do not commute. An operator for records without geometry (text). The learning of $R$: who
computes the operator, and not its matrix, from the data.

**Reading.** Done as far as can be reached without the PDFs. Not read and cited: the list of §25.4 (A, C). To add: §25.4 (B) and §26.6.

## 3. Files

`games_of_concepts.tex`, `games_of_concepts_si.tex`, `references.bib`, `fig_*.pdf`; `theory_figures/` (scripts with their results); `archive/` (dated copies of every earlier
state); `equation_check.md`; `literature_evidence_operator.md`, `literature_learning_a_concept.md`, `literature_text.md` (reading notes); `writing rules.md`; `numerical benchmark tests.md`; this file.
Package: `paper_handover_<date>.zip` of all of these.

## 2c. The core manuscript (2026-12-12)

Section 4 and SI S5 cut to the mixed states (now Section 3.7 and an SI paragraph), all figures but Fig. 1 dropped to `archive/figures_dropped_2026-12-12/`,
Sections 1 to 3 read once with equations and claims untouched: `equation_check.md` §42 has every cut and every remapped reference. Main text 22 pages, SI 16.

## 2d. Generator, law, implementation (2026-12-12, 19:30)

The user's analysis: the concept is the generator $Q_{\rm op}$ with its law $Q_{\rm law}$; $Q_{\rm mat}$ is an implementation. Applied to 3.1
(Eq. 6 rewritten in three parts, the paragraph of the four things), 3.2 (the kinds), Section 2 (symmetry discovery finds matrices), the SI,
every note, and the code (`Concept::is_generator`, `implementation`, `law`). `equation_check.md` §43; `docs/theory/generators_and_laws.md`.

## 2e. The turn of the Casimir (2026-12-14)

The user's analysis: a concept is a letter of an algebra, the law is the algebra's Casimir with a value, learning follows the invariant
being built (the turn is the unique next letter that keeps the shifts' Laplacian), teaching is a fixed temporal sequence, there is no
response and no label. Applied to Sections 1, 2 (the predictor reads a record as key and value), 3's opening, 3.1, 3.2, 3.3; Olver §1.3 read
and cited; 3.4 to 3.7 kept for the library game. `equation_check.md` §44; the working paper `docs/theory/concepts_algebra_skills_memory_game.md`
§10; the code's `Concept` without the law.

## 2f. One game (2026-12-15)

Eqs. 6 and 7 reconciled (the frame given, the frame hidden; the game carries one into the other); Section 3's opening says the game is the
constant of the theory; 3.1 to 3.3 are one subsection, *The game*; selections are the parts of a record (mixed states); the invariant is what
makes the game worth playing, with the counts 6, 2, 1 in the SI. `equation_check.md` §45; working paper §11.

## 2g. The introduction (2026-12-15)

The paper is now Introduction (WarGames; AI at the frontier with three reviews read in part; the means; the goal), *The complexity of learning*, *Learning as a game of
concepts* with the setting inside it. The three reviews (jordan2015, lecun2015, wang2023) are to be read in full before submission. `equation_check.md` §46.

## 2h. Section 2 without noise (2026-12-15)

Section 2 rewritten to the user's logic: Turing's definition, fixed points, the field equation and the evidence with exact targets (no $s_o$, no $\beta$; checked by
`check_noise_free_predictor.py`), the law unchanged, the observations, two ways open; no simulations in the text or the SI. Section 3 *The learner of the game of concepts*, records
defined at Eq. 7. `equation_check.md` §47.
