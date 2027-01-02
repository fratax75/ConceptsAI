# ConceptsAI: plan for the code, and where everything stands (2026-12-09; last addition 2026-12-15, 13:30)

This file is the starting point for a new chat. **From 2026-12-12 everything is in the user's repository `fratax75/ConceptsAI` on GitHub:** the code, the theory
notes (`docs/theory/`), and the paper's package (`paper/`: manuscript, SI, references, figures, notes, reading lists, check scripts, the Python prototype, the
archive). A new chat attaches the repository (`add_repo fratax75 ConceptsAI`, push access), clones it, and reads this file (it is `paper/conceptsai_plan.md` there and
`claude/conceptsai_plan.md` in the claude.ai project; the two are kept identical). No upload is needed.

## 1. Decisions of the user (2026-12-09)

1. **One code, built bottom up.** Classes that need nothing come first; each later class uses only the ones built before, as with inheritance in C++.
   No more separate versions for separate tests: one code that grows, in which classes are added, cut and improved.
2. **Each class has its own test**, a small main that uses only what the class needs, made from scratch or from more basic classes.
3. **C++.** Readability first, optimisation at the end. Parallel runs later, on CPUs with MPI by preference.
4. **Doxygen** for the documentation: every member commented, with formulas, and linked to the equations of the manuscript.
5. **The structure is discussed first** (which classes, in which order, how they are related). Then one class at a time: Claude writes it with
   its test and its documentation, the user goes over it, then the next.
6. **Name:** ConceptsAI. A first simple version is completed, then theory and code go on together; the code is optimised when the theory is closed.

## 2. Why now (the user's reasons, to keep in view)

- **Learning a concept as a concept.** To make the pure states work, the response side $R$ has to be learned in its differential form, and kept in
  memory in that form; matrices are implementations, made when needed. How to learn the differential form is open, and comes before the mixed states.
- **Parts.** A held record means that a pure state is one object with concepts applied to it. In a video of a person walking, different parts move,
  turn and dilate differently. Each part is a pure state: the records have to be decomposed into several held records, each with its own concepts.
- **The support has to come from the data.** The disc about the centre of a record (Python prototype) will not serve in general.
- **Text.** Whether text is a description, as Section 3.6 now says, or something more, is left open until the pure states are understood.
  **12-11 (user, 10:22):** before `Algebra`, the best educated guess of where text sits in a transformer, so that the algebra of the words is interpreted in the right place:
  `docs/theory/text_in_transformers.md`. The answer from three sides (the field's history from "a matrix per word" to "a vector per word and shared operators"; the transformer's
  own structure; our §8 test, dimension four for any number of words): a word is a vector in the frame, the concepts are shared and few; the dictionary transformer → our equations
  (residual stream = frame; embedding = $\mathbf u_w$; unembedding = the word as a told label, Eq. 24; QK = the posterior over the past; OV = a step of the frame; feed-forward = the
  potential as a Hopfield sum of bumps; depth = turns of the loop); the width needed grows as the logarithm of the number of facts (Basareh et al. 2026). `Algebra` is the same class
  for vision and text; the guess is data for it, not its structure. The first tests of `Algebra` on data not ours: the size of the algebra of the Jacobians of the tokens of a small
  trained model (§7 of the note).
- **Grammar (19:23).** The algebra of a set of concepts, how they commute and which products vanish, is what is called a grammar: the rules that make
  text compact. A learner of matrices is the baby, with no rules and a great amount of data; the adult learns the rules, from examples and with a
  teacher. To have a concept is also to have its algebra, and the code has a class for it, built on controlled examples first.
- **Grammar, two more points (12-10, 09:47).** (i) The motions of the plane did not ask for a stated grammar because it was told (the chart, the function that turns a
  picture) and because an implementation carries its grammar in its numbers; small steps hide the order, and the frames can all be visited. The grammar has to be stated
  when a concept is kept in abstract form, so `Algebra` serves vision from the second step of the game. (ii) The algebra says what of a map between two languages is
  fixed (the order, all of it; the alphabet, up to the symmetries of the grammar; the implementation, up to a number) and what is free; the free part is fixed by words
  told or by the records. Whether languages share a grammar, or the frame they read, is an assumption to test. `polynomial_concepts.md` §8b, §8c.
- Mixed states and text are expected to follow once this part is right. The order of the stages stays: pure states, mixed states, text
  (`literature_text.md` §11).

## 3. Structure (class plan agreed by the user, 2026-12-09, 19:05)

**The idea that organises it:** the paper separates the concept, its implementation and its description. The code has one class for each.
A concept is stored as what it is on the left of Eq. 6: a polynomial in the coordinates $x$ and the derivatives $p=\partial_x$ (a short table
of coefficients), with, for colour, a small matrix on the channels. Examples: a shift $p_x$; the turn $x p_y-y p_x$; the dilation $x p_x+y p_y$;
the sine of Eq. 6, $p^2+\omega^2$; a blur $p_x^2+p_y^2$. Commutators and what a concept does not move are computed on the table, exactly, with no grid.
A learned concept is then a few coefficients of such a table.

| level | class | what it is (in the words of the paper) | needs | its own test |
|---|---|---|---|---|
| 0 | `PolynomialOperator` | any polynomial in $x$ and $p$ (later times a matrix on the channels): sum, product, commutator, adjoint, the action on a polynomial function; no meaning attached (12-13) | nothing | $[p,x]=1$; turn with shift gives shift; $p^2+\omega^2$ sends $\cos\omega x$ to zero; the adjoint |
| 0 | `Concept` | a generator $Q_{\rm op}$ with its law $Q_{\rm law}$ (composition: `op()`, `law()`); the kind by the adjoint; the implementation $Q_{\rm mat}$ on a family of functions and the law from it, normalised, with its unit and roots (12-13) | `PolynomialOperator` | the turn on $\{x,y\}$ gives $J^2+1$; the sine from the matrix of Eq. 6 gives $p^2+1$ with unit $\omega$ |
| 0 | `Algebra` | a set of concepts with its grammar: the constants of structure, whether it closes and its dimension, the standard form of a string of concepts; rules found or told (user, 19:23: the algebra is the grammar; `polynomial_concepts.md` §8a); what does not depend on the alphabet (signs of the form of Killing, number of commutators, freedom of a dictionary), the letters that go together, and the map between two alphabets (12-10; §8c) | `Concept` | the small languages G1 to G5 of `polynomial_concepts.md` §8a first; then G9, G10, G12 of §8c (G6 to G8 and G11 once `Implementation` exists) |
| 0 | `Lattice`, `Support` | where a record lives: pixels, channels, spacing; the weights that say which values of a record count (now a disc; later from the data) | nothing | sizes, centres, sums of weights |
| 0 | `Record`, `Stream` | the values on a lattice; an ordered set of records | `Lattice` | norms, inner products, coarsening by blocks |
| 0 | `Density` → `GaussianDensity`, `HistogramDensity` | a density with its logarithm and its closure (fit from weighted samples): the background $p_e$, the step $p_\xi$ | nothing | samples in, parameters out; normalisation |
| 1 | `Implementation` | a concept on a lattice: $Q\mathbf z$, $e^{sQ}\mathbf z$, its inverse; how far it is from unitary | `Concept`, `Record` | group law, inverse, the loss of norm against the order of interpolation, commutators against those of `Concept` |
| 1 | `Frame` → `FrameGrid` (later `FramePacket`) | a distribution over the amounts $\mathbf s$: multiply by a potential, one step of the diffusion, moments | `Density` | the step against a Gaussian in closed form; later the packet against the grid |
| 2 | `HeldRecord` | $\bar{\mathbf z}^0$ on its own lattice, with how much each place was seen | `Record`, `Support` | a window in, the same window out |
| 2 | `StreamMaker` | a controlled stream with its truth, Eq. 8 read from right to left | `Implementation`, `Density` | carry forward then back returns the scene |
| 2 | `Potential` | $\ell(\mathbf z_t,\mathbf s)=\ln p_e(\mathbf z_t-e^{s_kQ^k}\bar{\mathbf z}^0)$ over a frame | `Implementation`, `HeldRecord`, `Density` | largest at the true frame, with the true scene |
| 2 | `EvidenceOperator` | Eq. 12 applied along a stream, forwards and backwards: posteriors, pairs, evidence | `Frame`, `Potential` | a small case against the sum over all paths; the Gaussian case against Kalman |
| 3 | `Closure` | Eq. 23: the held record, the background and the step from the posteriors | all above | no turn lowers the evidence |
| 3 | `Game`, `Measures` | the loop of Section 3.5 and the four measures | all above | the numbers of the Python prototype (below) |
| later | `ConceptLearner`, `FramePacket`, `Parts` | the second step (Eq. 14) on the coefficients of a `Concept`; Eqs. 19 to 21; several held records with their supports | | |

**Order of building:** `Concept` (`Array` cut on 12-10: libtorch, §4 point 1); `Algebra`; `Lattice`, `Support`, `Record`; `Density`; `Implementation`; `StreamMaker`; `FrameGrid`; `HeldRecord`, `Potential`;
`EvidenceOperator`; `Closure`; `Game`, `Measures`. One step at a time, each reviewed by the user before the next.

**Documentation.** Doxygen with formulas. Equations of the manuscript are referred to by their label (`eq:C-setting`), and a small script reads the
`.aux` file of the manuscript and writes the page that gives each label its present number, so that the links stay right when the paper changes.

### 3a. Items from the user's message of 2026-12-17 (the straightened game; the algebra from its invariants), by class

Discussion in `docs/theory/algebra.md` §11. Placed where they will be tested:

- **Theory first (scripts, before any class):** A, the order $\gamma^2$ of Eq. 10 (`eq:C-limit`): $\mathcal L_3$ by the symmetric BCH, the Liouville
  reduction to Schrödinger, the corrected soliton and eigenvalue relation; B, the order $\gamma^4$: the normal form of Kodama at second order,
  integrable or an obstruction. C, the one-parameter "field equation": in the 1D game with $D$ unknown, the stationary $D$ of the evidence against the
  stress of the posterior $\langle p^2\rangle$ (algebra.md §11.1e).
- **`Algebra`:** `symmetries(law, degree, weak)`: the letters derived from the law (the Killing fields of a quadratic law; Olver Ch. 2 determining
  equations as linear algebra on polynomial coefficients); test ladder in algebra.md §11.3. After `centralizer()` and the library game, or before, as the
  user prefers.
- **`Implementation`:** the straightened chart of each letter as the grid of its pure-state game; the change of chart between letters as a finite map;
  periodic letters (turns) as the game on a circle (finite-gap, not solitons).
- **`Game`/`Closure`:** second-order trust region with autograd for the maximisation of the evidence (gradient exact from Eq. 9), in place of gradient
  descent; few unknowns.

- **`Game` (from the user, 12-17 14:37):** start the numerics from the soliton series at the best order we have (Eq. 14, $\ell_0-\frac D{12}\ell_0'^2$, and the
  second-order shape of the SI), then a solver better than Gauss–Newton (a multigrid on the frame grid, as in the archived predictor); first a cheap test, an
  extension of script D: the distance of the series shapes from the exact record against $D\kappa^2$, to know the order the numerics need. The kicked map as the
  frame of the theory (KAM, diffusion, chaos): the game is integrable to the second order in $D\kappa^2$ and its records exist beyond.
- **The law of the step (closure), from the user's question of 12-17:** estimate the whole kernel $K(\xi)$, not $D$ alone, by the same self-consistency: the
  kernel equals the posterior distribution of the steps over the pair marginals (the EM fixed point, script C in one parameter); the Gaussian is the case that
  keeps the second moment only, and the cumulants are its parametrisation in the operator, $e^{Dp^2}\to e^{V(p)}$ with $V(p)=\ln\hat K(p)=\sum_n\kappa_np^n/n!$,
  the cumulant generating function. The KdV invariants constrain the record, not the step: a Gibbs density on them is a prior on records (the invariant measures
  of KdV), parked. To be written into 3.2 when it is rewritten in 1D.
- **`Density`:** the McMillan maps (kick $2aq/(1+bq^2)$, i.e. $\ell=(a/b)\ln(1+bq^2)$, the log-likelihood of a heavy-tailed background) are the integrable kicked
  maps classically; the quantum version to look up (mcmillan1971, not read).

## 4. Choices still open

1. **The numerical base: standard C++** (user, 19:05: "ok for standard c++"; what he wanted from libtorch is a NumPy and SciPy in C++ with tensors
   and linear algebra on any architecture; he asked for a minimal library). *Claude's suggestion, to confirm at the start of the build:* C++20;
   one small class of our own, `Array` (shape, values, indices), the first class written and tested, of which `Concept` needs nothing;
   **PocketFFT** for the Fourier transforms (one header, the transform that NumPy and SciPy use); **stb_image** and **stb_image_write** for pictures
   (two headers); **Eigen** (headers only, its own linear algebra on any architecture) brought in at the first class that needs a decomposition or
   a matrix exponential. Nothing to install; everything visible. If readability suffers, libtorch stays the fallback, confined to `Array`.
   No MPI for now (user): at the end.
   **12-11 (user): the DVR/FFT faces, the Heisenberg balance and the multigrid ladder of `algebra.md` §10 are kept for `Implementation` and `Lattice`, not before.**
   **Decided 2026-12-10, 10:55 (user): libtorch alone, the lean CPU build (`libtorch-cxx11-abi-shared-with-deps-<version>+cpu.zip`), in place of `Array`,
   Eigen and PocketFFT.** One library for tensors, linear algebra and Fourier transforms; autograd for the derivatives of the evidence (Eq. 14) when `ConceptLearner`
   comes; the same numerics as the Python prototype. `Array` is cut: `torch::Tensor` is the array, and `include/conceptsai/tensor.hpp` makes `double` the type of every
   tensor and states the house rules. The tables of `Concept` and `Algebra` stay exact (`std::map`, no tensor). Tested on 2026-12-10 with torch 2.15.0 in C++20 (CMake,
   `tests/test_setup.cpp`): commutators, `linalg_matrix_exp`, `linalg_eigvalsh`, `linalg_matrix_rank`, `linalg_lstsq`, `fft::rfft`, all in double. stb_image is
   probably not needed either (the data preparation stays in Python and the C++ reads the tensors it saves; to check at `Record`). The user builds without CMake by
   pasting the compiler arguments: each class note carries the plain `g++` line. The code lives in a local git repository (`ConceptsAI/`), one commit per reviewed
   class. **12-10, 15:05: the repository is on the user's GitHub, `fratax75/ConceptsAI` (private, `main`), connected to the Claude organisation (Organization
   settings > Git providers) and attached to the session with `add_repo`; cloned to `/home/claude/conceptsai`, which is the working copy from now on. Workflow: one
   branch per class, pushed for the user's review, merged by him into `main`; at the start of a step, pull `main`.** (A new chat: `add_repo fratax75 ConceptsAI`
   with push access, then clone.) **Changed 12-12, 10:18 (user): one branch, `main`, for both.** Claude pulls `main` at the start of each step and pushes to it at the
   end of each step (a class, a note, a fix); the user pulls, works, pushes. No more class branches.
   **Rules for writing with libtorch, from the user's Mac (Apple silicon, 12-10, 14:25), to keep:** (i) a number leaves a tensor by `.item<real>()` or
   `.item<int64_t>()`, never `.item<long>()` or `.item<int>()`: libtorch instantiates `item<T>` for its own scalar types only, and `int64_t` is `long long` on macOS,
   so `item<long>` is an undefined symbol at link time there (it links on Linux, which hides the error); (ii) the shared libraries are `.dylib` on macOS
   (`CMAKE_SHARED_LIBRARY_SUFFIX` in `cmake/LibTorch.cmake`), and `_GLIBCXX_USE_CXX11_ABI` is Linux only; (iii) every class is compiled here with g++ and clang++,
   and `-Wall -Wextra -Wpedantic` must be clean with both, since the user compiles with Apple clang.
2. **What Claude's workspace had on 2026-12-09:** g++ 13.3, clang 18, CMake 3.28, make, pdflatex, ffmpeg; 2 cores, 7 GB. Not installed: Doxygen,
   MPI, libtorch, Eigen, FFTW. The CPU index of PyTorch could not be reached; libtorch through the ordinary package index was not tried.
   A new chat starts with a fresh workspace: check again.
   **2026-12-10:** the same, plus Doxygen 1.9.8 and graphviz (`apt` works), sympy (`pip`), and libtorch: the PyPI wheel of torch 2.15.0 (4 GB, carries CUDA) works for C++
   through `cmake/LibTorch.cmake`, which links `libtorch_cpu` and `c10` directly; the lean zip needs `download.pytorch.org` **and** `download-r2.pytorch.org` allowed
   (Organization settings > Capabilities > Additional allowed domains); both allowed by the user on 12-10, 11:15. **The lean build is in:** `libtorch-shared-with-deps-2.15.0+cpu.zip`
   (130 MB; the name no longer says `cxx11-abi`, the only ABI left is the C++11 one) unpacked in `/home/claude/libtorch`; the wheel was removed. `test_setup` passes
   with CMake and with the plain `g++` line; configure 0.3 s, one file with `<torch/torch.h>` about 15 s.
3. **Whether a polynomial in $x$ and $p$ is enough for a concept:** open, see §4a.
4. **The representation of a record (user, 12-10, 10:20): can the game leave the grid of the pixels?** *To discuss when `Implementation` is reached; the order of
   building does not change.* The user's idea: as in Section 2, where the grid was removed and the work is done in the space of the records, take the data on a grid to an
   abstract representation in the space of the concept and its algebra, work there, and project only the predictions. Claude's reaction (`polynomial_concepts.md` §8d,
   checked by `theory_figures/check_record_as_table.py`): yes for the motions. (i) In the basis of the harmonic oscillator $x$ and $p$ are of band one, a concept of degree
   $d$ of band $d$, and the turn is exact (there and back $10^{-16}$, against 5.7% on pixels with linear interpolation). (ii) With a Gaussian background and unitary concepts
   the first step needs the records only in the correlations of pairs, $\langle z_t|g|z_{t'}\rangle$, and for small steps these are a table of moments
   $\langle z|x^ap^b|z'\rangle$ with the same index as the table of a `Concept`. What stays: a cut in degree in place of the grid; steps small against the finest detail;
   the selections (supports, parts), which are simple on the pixels; a background that is not Gaussian. So `Record` is a vector in a representation, with the lattice of
   pixels as the first, and `Implementation` is where the representation is chosen: the lattice first, a basis second, compared by G7 and G11.
   **12-10, 16:30 (user): the note `docs/theory/algebra.md` of the code repository takes this up** (§5 to §7, checked by `docs/theory/check_algebra_note.py`): unitarity is a
   property of the representation, not of the cut (the oscillator basis keeps $Q^\dagger=-Q$ exactly on any cut; the turn and the degree-preserving concepts, $\mathfrak u(2)$,
   are exact there; shifts and dilations cost at the top degree only; no finite cut is exact for the whole group of the plane); the rule "assemble the table on the cut plus the
   degree of the concept, then restrict"; the table is the implementation (a sparse band matrix assembled when needed, no second object to keep); the first step through the
   kernel on the group holds for every background that is a function of the norm and for no background independent pixel by pixel that is not Gaussian; the closure with any
   background is a weighted least squares iterated, and **the weights are a support that comes from the data** (Eq. 23 as it stands); a smooth weight field is absorbed in the
   index of the table of moments; a real picture needs a third of its pixel count in functions as it is and 900 to 1300 functions at 1 to 2% once smoothed by two pixels
   (coarse first); the frame of a compact concept in Fourier modes of the group. The split, made precise: motions, kernel, moments and gradient off the grid; selections,
   residuals and weights, edges, and the projection of a prediction on it. §9 of the note lists what might enter the paper, to discuss.

## 4a. Is a polynomial in $x$ and $p$ enough for a concept? (discussion of 2026-12-09; open)

**The user's question.** For images the unitary and the invertible concepts are known to be polynomials. Is what a body of data has in common
always expressible so, and compactly? In the form of quantum mechanics, $p^2+L(q)$, or with a general function of $p$? A face may need a nonlinear
change of coordinates. For text it is not known. The user sees the value of the work here: a concept, where the others (Frey and Jojic, symmetry
discovery, transformers) have matrices.

**Claude's reaction** (standard results quoted from memory; to be checked on sources before any use in the paper).
1. *Completeness is not the issue.* On a lattice of $N$ points the coordinate and the shift generate every $N\times N$ matrix: every implementation
   is a polynomial in them, with $N^2$ coefficients. The question is whether the concept is a *short* polynomial, and in which variables.
2. *One concept, a finite number of channels: always a polynomial in $p$, of degree at most the number of channels.* A response
   $F(s)=e^{sR}F(0)$ is carried to zero by the minimal polynomial of $R$ taken in $p=d/ds$; Eq. 6 is the case of two channels. Its roots are the same
   in every representation. This is Prony's method in its operator form (`literature_learning_a_concept.md` §1). The three kinds of concept are
   three kinds of roots: imaginary (unitary), real (invertible), zero and one (a selection, $P^2=P$).
3. *Several concepts.* What every representation shares is how the generators commute (the constants of structure) and the values of the invariants
   built from the generators. For the compact groups, which are the unitary concepts, these invariants are polynomials in the generators, of degrees
   fixed by the group: two for the turns of space, up to $n$ for $su(n)$. Polynomial, then, but beyond the quadratic. With dilations the
   invariants can be rational or absent (the shifts and the dilations of a line have none); the constants of structure then carry the concept.
4. *Which variables.* One reversible concept is a plain shift, $p$, in its own coordinate, and that coordinate is the frame of the paper. What can
   be far from a polynomial is the map from the frame to the pixels (a face). Hence two objects in the code: `Concept`, a polynomial in the
   variables of the frame, where the algebra is exact; and, inside `Implementation`, the field on the lattice that carries it: of low degree for
   the motions of the plane, free in form later.
5. *Degree.* Polynomials of degree up to two in $(s,p)$ close under the commutator: the case that is solved. A commutator of degrees $m$ and $n$
   has degree $m+n-2$, so that from degree three on the algebra does not close and has to be cut: the place of the packet.
6. *A function of the coordinate.* Our own model of text (`equation_check.md` §34) has $X_w=Dp^2+\ell_w(s)$ with $\ell_w$ not a polynomial in $s$.
   `Concept` should allow coefficients that are functions of the coordinate, in a chosen basis; monomials first.
7. *Text learned as matrices.* With one matrix for each word, what all implementations share is the set of the traces of the products of the
   matrices along words: as many numbers as strings, unless the matrices close under the commutator on a small algebra. **A test, on a trained
   model or on operators fitted to text:** the dimension of the algebra that the matrices of the words generate under the commutator. Small: text
   has concepts in our sense. As large as the space: it has implementations only.

**For the build:** `Concept` general in degree, with the exact algebra; begin with degree up to two.

**The full note, with the mathematics and worked examples: `polynomial_concepts.md`** (every example checked by
`theory_figures/check_polynomial_concepts.py`, those of §8b and §8c by `theory_figures/check_grammar_maps.py`, those of §8d by `theory_figures/check_record_as_table.py`). Its §1 has the rule of the product on which the class `Concept` rests, and a prototype of it in
Python is at the top of that script.

## 5. What exists to build on

- **The Python prototype** (`game/` in the package; `equation_check.md` §39; `numerical benchmark tests.md` part G). It is the reference for
  the numbers that `Game` must return, not the code to keep. Controlled stream, 36 colour records of 40 × 56, two shifts and the turn on an exact grid:
  every frame the true one; held record at 0.05 of the contrast of the scene; the turn gains $1.53\times10^5$ in $\ln p$; a turn that is not in the
  data costs $\ln 17$; $D$ and drift those of the true path. Our own video at half resolution: $(-8,2)$ pixels and $19.5°$ from first record to last.
- **A finding to keep:** a turn read with linear interpolation is not unitary (it blurs) and biases the game; with a cubic spline the path is exact.
  This is why `Implementation` reports its distance from unitary.
- **The Python check scripts** (`theory_figures/check_*.py`, more than a hundred) stay as they are: one formula, one script. ConceptsAI is the one
  code that grows.

## 6. Prior work

**6.1 Operators found as concepts, with no free matrix** (read earlier in this chat; table and notes in `literature_learning_a_concept.md` §1 to §5).
Prony's method in its operator form (Peter and Plonka 2013; Stampfer and Plonka 2020): the polynomial of a known operator that carries a function to
zero. Principal differential analysis (Ramsay 1996): the differential operator that carries a set of curves to zero. A Hamiltonian from one
eigenstate (Qi and Ranard 2019; Bairey, Arad and Lindner 2019): the coefficients of a list of local terms. Equation discovery (Brunton et al. 2016;
Rudy et al. 2017): the few terms of an equation from a library. The generator of Koopman (Klus et al. 2020). Guessing in computer algebra (Salvy
and Zimmermann 1994). In all of them the unknown is a combination, with a few numbers, of operators already known, found as the direction that the
data carry to zero. None has a record with a background and frames to be undone inside one evidence. Questions left there (§4): which operators and
to what order; the potential as a function; from the least direction to the evidence; scattered samples; the two sides of a concept.

**6.2 The first step on a grid** (found 2026-12-09; abstracts only). The user's note: these works hold matrices, and may serve as a method when a
new concept is learned. In what was read the transformations are a given list, and what is learned is the appearance.

The first step on an exact grid, with Gaussian densities and a list of given transformations, is close to work of Frey and Jojic, 1999 to 2003.
It is the nearest leaf, and should be read before the code is described in the paper.
- Frey, Jojic, "Transformation-invariant clustering using the EM algorithm", IEEE PAMI 25, 1 (2003).
  https://courses.cs.washington.edu/courses/cse577/04sp/readings/jojicfrey.pdf
- Frey, Jojic, "Fast, large-scale transformation-invariant clustering", NIPS 2001.
  https://proceedings.neurips.cc/paper_files/paper/2001/file/95f6870ff3dcd442254e334a9033d349-Paper.pdf
- Jojic, Frey, "Learning flexible sprites in video layers", CVPR 2001 (objects in layers, each with a mask: near the user's "parts").
- Jojic, Petrovic, Frey, Huang, "Transformed hidden Markov models", CVPR 2000 (the transformations along a video).

## 7. Where everything is (in the package)

| file | what |
|---|---|
| `handover_summary.md` | the state of the paper and of the work, by date |
| `games_of_concepts.tex`, `_si.tex`, `references.bib` | the manuscript (46 pages) and SI (29 pages); Section 3 is the new theory, 3.6 the first version on text. Section 3.1 closes with two paragraphs on the algebra of the concepts and the working assumption for text (added 12-10; PDF lines 225 to 254; SI S4, "The algebra of the concepts"): the class `Algebra` is documented against them |
| `equation_check.md` | the notes, one section for each topic; §34–§39 are text, attention, the tree and its leaves, Section 3.6, the line of Vong, the first runs; §40 points to `polynomial_concepts.md` |
| `literature_text.md` | the reading on text and transformers with links; §10 the line of Vong; §11 the plan of the stages and the shortlists; §13 maps between languages (to read) |
| `literature_learning_a_concept.md` | the reading on operators found as concepts (Prony, principal differential analysis, Hamiltonian learning, equation discovery), and the discussion on invariants and the Lax pair |
| `numerical benchmark tests.md` | the tests; part F for text, part G the four measures |
| `polynomial_concepts.md` | whether a polynomial in $x$ and $p$ is enough for a concept: seven statements with examples; the algebra as a grammar (§8a), why the motions did not ask for one (§8b), maps between languages (§8c), leaving the grid of the pixels (§8d); what is open |
| `writing rules.md` | the rules of the manuscript |
| `theory_figures/` | the check scripts and the figures |
| `game/` | the Python prototype of the first step |
| **in the code repository** `docs/theory/` | the notes written beside the code from 12-10 on (user's decision, 16:32): `algebra.md` first; each with its check script and results; summarised in the paper later |
| `archive/` | the manuscript before each edit |

## 8. Standing rules (short)

The manuscript changes only when the user decides, and is archived before each edit. **After every edit of the manuscript or the SI, Claude compiles it and
commits the two `.aux` files to `docs/manuscript/` of the code, with the regenerated `docs/equations.dox` (user, 12-10, 15:48: the `.aux` come from Claude's side
only, so that the equation numbers of the documentation have one source).** Every number comes from a script. Every reference is read before
it is cited. The other works are leaves reached from our equations; the connection is not discussed in the paper. Positive language; one idea in
each sentence. More steps, each one under control.

## 9. Build log

- **12-10, 11:25.** Layout, CMake on the lean libtorch 2.15.0+cpu, Doxygen (every member must be documented; `\eq{C-closure}` renders "Eq. (23)" from the
  generated page `docs/equations.dox`, 118 labels of the manuscript and the SI), `tools/eqlabels.py`, `tests/check.hpp`, `test_setup`. Commits `7e21fdc`, `6d4f990`.
- **12-10, 12:30. Class `Concept` written, test passes, awaiting the user's review** (commit `b6cedaa`; `ConceptsAI_Concept_2026-12-10.tar.gz`). The table
  `std::map<Monomial, real>` over $n$ coordinates, no cut in degree, no libtorch (compiles in 3 s with plain g++); product by the rule of §1 of the note, applied
  coordinate by coordinate; commutator, powers; named concepts (shift, turn, dilation, shear, blur, sine); `act` on a function given as a concept with no $p$ (the
  product, with the terms in $p$ dropped); `adjoint` with the flat measure ($x^\dagger=x$, $p^\dagger=-p$) and the kind: unitary if $A^\dagger=-A$, selection if
  $A^2=A$ (only 0 and 1 on the table alone), invertible otherwise, so the dilation is invertible and $D+n/2$ unitary; `p_left`/`from_p_left`, the two orders of writing
  (G9 of §8c is covered here). Test: §1 ($[p,x]$, $[p^2,x^2]$, $[p^3,x^3]$ exact), the plane ($[J,p_x]=-p_y$ etc., the invariant), the sine on the series of
  $\cos$ and $\sin$ ($3\times10^{-17}$, $4\times10^{-16}$), degree two closes and the chain 3,4,4,5, the kinds, G9 there and back. Not yet: the channel matrix,
  coefficients as functions of the coordinate, a dense tensor of the table. Next: `Algebra` (G1 to G5, then G10 and G12).
- **12-10, 17:30.** The `.aux` files in `docs/manuscript/` (Claude's side refreshes them); the user's makefile (`test_fratax75/`); the note `docs/theory/algebra.md`
  with `check_algebra_note.py` (commit `6aee7f6`, on `main`). The user has reviewed nothing of `Concept` yet in writing; he compiles and plays with it. **Next:** his
  review of `Concept` and of the note; then `Algebra` on the branch `class/Algebra` (members and tests in §8 of the note).
- **12-10, 17:50.** §10 of `algebra.md` (commit `85f10c1`): the user's questions on quantum mechanics (the rule of the product is a star product; the shift, the dilation and
  the turn are the displacement, squeezing and rotation of quantum optics, with closed-form matrix elements in the Fock basis; the DVR and the split-operator method are the
  split of §7 as a numerical method), angular momentum (compact: exact finite representations; Wigner–Eckart as G11 in theorem form), multigrid (coarse first as a ladder,
  as in Section 4.1 of the paper) and a basis from the data (the ladder of the algebra on a window fitted to the data: the free part of the basis is the freedom of the
  dictionary of the plane). **Three checks to run** (listed in §10): the closed-form group elements against part A; part E with a window fitted on the second moments;
  the PCA bound.
- **12-11, 11:20.** `Concept` approved by the user ("perfect, all tested"). The note `docs/theory/text_in_transformers.md` written and pushed (`74bbd19`), from a search and
  reading of the morning (sources listed in its §8, with how much of each was read). **Next:** the user's OK on the guess, then `Algebra` on `class/Algebra`.
- **12-11, 12:10. Class `Algebra` written, test passes (88 checks), on the branch `class/Algebra` (commit `733f918`), awaiting the user's review.** Letters as
  concepts; `constants` by least squares on the tables; `close` by rounds of commutators with the letters (an independent subset first; cuts in degree, dimension,
  rounds); `killing`, `signature`, `commutators`, `derivations`/`freedom`, `ideal_of`, `is_invariant`/`invariants` (null space of the ad map on the words up to a
  degree, with the exact product); `word`, `same`, `from_rule`, `in_alphabet`; `dictionary` by `torch::optim::LBFGS` from several starts. Every number of the
  §8c table matched (Killing signs, commutators, freedom for G2, G3, so(3), degree two). Two corrections to the prototype, recorded in `algebra.md` §1 and §8: the
  cubic text model gives dimensions 3,5,6,7,8 (the prototype's 3,4,5,6,7 came from its truncation of singular vectors at 1e-9); the dictionaries of G10 agree on the
  first column up to the mirror sign. G5 by hand: 3,5,7,10. Doxygen clean; g++ and clang++ clean. **Next:** the user's review and merge; then `Lattice`, `Support`,
  `Record`, with the discussion of §8d / `algebra.md` §5–7 before `Record` and `Implementation` (plan §4 point 4, the user's task c).
- **12-11, 19:10. Test 1 of `text_in_transformers.md` §7 run on GPT-2 small** (`docs/theory/check_word_algebra_gpt2.py`, 18 min on 2 cores; the model in
  `/home/claude/models/hf`, 526 MB, downloaded after the user allowed `huggingface.co`, `cas-server.xethub.hf.co`, `us.aws.cdn.hf.co`; torch 2.15 CPU and
  transformers 5.27 installed by pip). Result (§7a of the note, on `main`, commit `14b1f6a`): the span of the Jacobians of a block over n tokens has dimension n up to 200
  at layers 0, 5, 11; six tokens generate the free Lie algebra (6, 21, 91), as six random matrices do: **implementations only**, as `polynomial_concepts.md` §8 predicted
  for a learner of matrices. But the spectrum is not random: 16 to 33 directions above a tenth of the first against 200 for random. Reading: the feed-forward part is a
  sum of 3072 rank-one memories gated by the token; the per-word part of the operator is a **selection of the memories**, not a generator; the hypothesis "one concept
  and a vector each" is to be tested on operators fitted in our form (tests 2 and 4), not on the Jacobians of a trained net. `Algebra` unchanged; letters as matrices
  (G7) deferred to `Implementation`.
- **12-12, 10:30. The user's thesis of the morning** (09:27): the closure and the dimension of the algebra set the stages of learning; skills (eyes, hands, memory)
  are what performs the game; images before text because the eyes align without memory; the natural classification of concepts is by the algebra in which they are
  invariants; software (one skill, gradient descent, everything in memory) against humans (many skills, time); the question of the best complete set of concepts given
  an algebra and its closure. **Opened the working paper `docs/theory/concepts_algebra_skills_memory_game.md`** (on `main`, `76ba1cc`) with the ladder computed by
  `check_ladder_of_algebras.py`: the invariants up to degree two fall 6 → 2 → 1 → 1 along shifts → +turn → +dilation → affine (learning a concept demotes an invariant
  to an amount); the index (the number of invariants a stage must learn) 2, 1, 0, 0, Heisenberg 1, degree two 2; the order within a rung (commuting part first); closure
  as the criterion. Claude's refinement: *grounding before meaning* rather than images before text (hearing is learned as a flow at 8–10 months, from memory, to
  check); memory for a 1-D flow is the representation of Heisenberg, optimal as a bump with a wave (Gabor), redundant by Balian–Low. Correction of fact: the stored
  (key, value) fixed points of a transformer are in the feed-forward layers, not in the attention. **A line for Section 2 of the manuscript is drafted in §5 of the
  working paper; to apply only on the user's word, after the archive, with the reference Geva et al. 2021 added to the bib.** No change to `Concept` or `Algebra`;
  later additions listed in §8 of the working paper. `Algebra` still awaits the user's review on `class/Algebra`.
- **12-12, 11:00.** `Algebra` merged into `main` (`4af50a2`), three tests pass. **Manuscript edited** (user's decision): one line of three sentences in Section 2 naming
  the fixed points of a transformer, reference `geva2021` added (read in part, recorded in the bib's comment); archived as
  `archive/games_of_concepts_before_fixed_points_line_2026-12-12.tex`; equation numbers unchanged; the `.aux` committed to the code (`a1f8a18`); `equation_check.md` §41 and
  `handover_summary.md` §2b record it; the changed files sent to the user as `manuscript_edit_2026-12-12.zip`. **The manuscript lives in the package on both sides, not
  in the repository:** the user has the zip; Claude's copy is `/home/claude/handover/`.
- **12-12, 11:15 (user): the package moved into the repository as `paper/`** (`aa5f4f8`, 22 MB, 459 files; `paper/README.md` lists it and restates the rules);
  `tools/build_paper.sh` compiles the manuscript and the SI, puts the PDFs in `paper/` and the `.aux` in `docs/manuscript/`, and regenerates `docs/equations.dox`
  (run on 12-12: 46 and 29 pages, no undefined reference, the `.aux` unchanged). The manuscript is edited in `paper/` from now on, still archived in `paper/archive/`
  before each edit; `/home/claude/handover/` is no longer used.
- **12-12, 12:30 (user's decision of 10:39): the core manuscript.** Archived first (`paper/archive/*_before_core_2026-12-12.tex`). Section 4 cut to its
  subsection *Mixed states*, now Section 3.7 after *Text*, its references mapped to Section 3 (every one listed in `paper/equation_check.md` §42); SI S5 cut
  to the two paragraphs the mixed states quote, now a paragraph of S4; all figures but Fig. 1 (`fig:memory`) dropped, the files, scripts and figure-only data
  moved to `paper/archive/figures_dropped_2026-12-12/` (41 files, nothing deleted); Sections 1 to 3 read once, Section 2 shortened where it repeated the law
  of the memory, one merge in 3.1, every equation, number, label and citation untouched (equation numbers 1 to 26 unchanged; the mixed states' are 27 to 30).
  Main 46 → 22 pages, SI 29 → 16, no undefined reference, no overfull box; `tools/build_paper.sh` now recompiles the SI after the main text (needed in a
  clean build); `.aux` and `docs/equations.dox` (56 labels) regenerated, Doxygen clean. The ~120 check scripts of the old Section 4 stay in
  `paper/theory_figures/`, uncited, for the user to keep or archive. The mixed states are not read, by his instruction; next is his review of the diff.
- **12-12, 19:30 (user's analysis of 18:14, decision of 18:41): generator, law, implementation.** The concept is the generator $Q_{\rm op}$
  (a vector field, exponentiated: Lie) with its law $Q_{\rm law}$ (a polynomial in the generator set to a value, which moves nothing: the
  Casimir with its value, Prony's minimal polynomial); $Q_{\rm mat}$, the matrix of a generator on a family, is an implementation, what
  symmetry discovery and a trained network keep. Note `docs/theory/generators_and_laws.md` with its checks. Applied with the notation to the
  manuscript (archived first: Eq. 6 in three parts, 3.1 with the four things, 3.2 the kinds, Section 2, the SI; equation numbers unchanged),
  to every note, and to the code: `Concept` documents the roles and gets `is_generator()`, `implementation(family)`, `law(matrix)`,
  `law(family)` (the law belongs to the concept, user); `Algebra` says its letters are generators and its invariants laws, no assertion. Test
  §7 of `Concept`, 81 checks in all; every test, Doxygen, g++ and clang++ clean. `equation_check.md` §43. **Next:** the user's review; then
  `algebra.md` §5–7 before `Lattice`, `Support`, `Record`.
- **12-12, 19:05 (user).** 3.1 cleaned of how others compute $Q_{\rm mat}$ (symmetry discovery, trained networks); $Q_{\rm mat}$ stays. Archived. The
  connections to the literature are for the end. **He reads `Concept` and `Algebra` next; no more today.**
- **12-12, 20:05 (user).** Section 2: the clause on symmetry discovery cut (they learn generators inside supervised predictors; the bib notes of 11-27 agree);
  the sentence on fixed points rests on the transformer, which our test supports. **Standing rule for the narrative (user):** the leanest core of what we do; cite
  at the base of the tree what we take; the leaves (every related method) addressed only at the end, politely, as particular cases, not as a review.
- **12-13, 13:00 (user's review of 11:21 and 11:39): `PolynomialOperator` and `Concept`.** The old `Concept` became `PolynomialOperator`, the
  general polynomial in $x$ and $p$ with no meaning attached (`polynomial_concepts.md` §1; `act` renamed `apply`; no kinds, no named
  concepts, no `is_generator`). The new `Concept` holds a generator and its law by composition (`op()`, `law()`), one constructor from the
  generator, `shift()` and `turn()` by name, `kind()` by the adjoint (no selection), the bracket as the one operation kept, and the law from a
  family or a matrix, **normalised with its unit** (user: a scaling of the frame scales the roots; the sine's law is $p^2+1$ with unit
  $\omega$); the roots by libtorch, the one call. `Algebra` takes concepts and computes on their generators; no assertion. Tests: 63, 46, 96
  lines of checks, all pass; Doxygen clean; plain g++ for the base test without libtorch; clang++ clean on our files. Note
  `generators_and_laws.md` §4 rewritten. **Next:** the user reads `Algebra`.
- **12-13, 13:30.** `docs/theory/lie_primer.md` with `check_lie_primer.py` (user's request): one source for generators, flows, brackets, invariants and laws, with the dictionary to the code. The user's question on a geometric picture (general relativity, a curved space in which the held record is the same) answered in the chat and kept for later: the fibre-bundle reading (records = total space, orbits = held records, group = frames, the step = a connection, the structure constants = the curvature), Wigner's labels (laws = Casimir values), and the metric that a record puts on the frame space (Fisher; the Jacobi form of the motion of the frame in the potential $\ell$), all from memory, to read when the time comes.
- **12-13, 13:45 (user, 12:33).** `docs/theory/roots_of_the_tree.md`: the unifying ideas of other fields that the tree rests on, each with how it enters and what to read before citing (status read / from memory); the leaves stay in the literature notes for the end. **Standing aim (user):** a base of ideas other fields hold as unifying makes the tree firmer and brings their readers in; the picture to make precise is one theory of learning combining what humans and machines do best.
- **12-13, 18:00 (user, 17:42): tensors everywhere a matrix or a vector may meet one.** `Concept::implementation()` returns a `torch::Tensor`, `set_law()` takes one, `roots()` is a complex tensor, `coefficients()` a tensor; the hand-written elimination replaced by `torch::linalg_lstsq`; the `Matrix` alias removed. `PolynomialOperator` keeps its exact map and no libtorch. What stays `std::vector`: lists of operators, names, indices and exponents, which never meet a tensor. All tests pass, Doxygen clean. **Standing rule (user):** every numeric matrix or vector is a `torch::Tensor` from the start.
- **12-14, 18:30 (user's analysis of 16:16, "the turn of the Casimir").** A concept is a generator, a letter of an algebra; the law is the Casimir of the
  algebra with a value on a family, shared by every letter (the correction of 12-12's attribution); the next concept to learn is one that keeps the
  invariant already built, and the turn is the unique affine letter after the shifts that keeps the Laplacian (`check_casimir_as_pheromone.py`);
  the harmonic oscillator is the Casimir of the translations with its value; teaching is a temporal sequence fixed by a teacher, from which the
  letters are chosen from a library (the alphabet of the algebra of the invariant) and the frame learned; no labels, no response. Working paper
  §10 has it all with the precisions. **Code:** the law out of `Concept` (a letter: `op()`, `kind()`, the bracket, `implementation()`); the invariants
  stay in `Algebra`. **Manuscript** (archived): Sections 1, 2, 3's opening, 3.1, 3.2, 3.3 rewritten to the core in the new logic, Olver §1.3 read and
  cited; 3.4 to 3.7 kept, with their stale sentences listed in `equation_check.md` §44 for the library game. **Next:** the user reads `Algebra`; then
  the library game (the choice of letters from an alphabet over a stream) and `Algebra::centralizer()`.
- **12-14, 17:00 (user).** Eq. 9: one sum over teaching and practice, the teacher giving temporal continuity and no frame. The pheromone rule is the
  learning of the alphabet, on images and on text alike (working paper §10.10). **To assess at `Implementation`:** the game in the straightened
  coordinates of one concept at a time (active alignment, no memory) against a basis in which the generator is diagonal.
- **12-15, 13:30 (user's analysis of 12:20, "one game").** Eq. 6 (the frame given: the input of the function is the position on the orbit) and Eq. 7 (the
  frame hidden) are one equation in two situations, and the game carries the first into the second: order the samples in time, learn the step of the
  frame and the held record from the outputs alone, predict by the flow. The game is the constant of the theory. 3.1 to 3.3 merged into one subsection
  *The game* (all three labels kept on it); selections are the parts of a record, the mixed states; the invariant is what makes the game worth playing
  (the orbit spans the sector of the Casimir; the counts 6, 2, 1 of the ladder in the SI, script `check_invariants_ladder.py`); "description" and
  $Q_{\rm mat}$ out of the text, the frame is what is learned. Working paper §11, `equation_check.md` §45. **Code unchanged** but for the Doxygen wording;
  `Concept::implementation()` kept for `Implementation`. **Next:** the user reads `Algebra`.
- **12-15, 13:50 (user).** Section 3 is *Learning as a game of concepts*, its body the game (no numbered subsection), 3.1 *Solving the game for pure states*;
  the anticipating paragraph dropped. **The user: the base is solid; he continues on `Algebra`; the code is next.**
- **12-15, 14:40 (user).** The paper restructured: 1 *Introduction* (WarGames opening; AI at the frontier, three reviews read in part and marked to be read in full before
  submission; the means; the goal), 2 *The complexity of learning* (positive pass: inclusive, "all of us"), 3 *Learning as a game of concepts* with the setting and Eq. 1
  moved into it. `equation_check.md` §46. **Standing rule (user):** positive and inclusive; the complexity is everybody's, nobody is told they were wrong.
- **12-15, 14:50 (user).** The Notation section removed; the summation convention stated at Eq. 3. **On the people (user):** the reviews cited are the critics of the field with questions we answer, the friends; those who boast improvements are kept out, to be competed against quantitatively later, and named to the editors as competing. **He goes to the code.**
- **12-15, 15:10 (user).** The setting trimmed into the opening of Section 2 (records, Eq. observation, the two stages, labels); Section 3 straight to the game; the background defined at Eq. 7; the paragraph on the problem met before parked for the end. **Editing closed for now; the user is on the code.**
- **12-15, 17:30 (user, 16:18): Section 2 from scratch, without noise.** Turing's imitation game as the definition of learning; fixed points bind every learner; the field
  equation and the evidence with exact targets (sources with strengths set by the fixed points; the scale of the prior profiled in closed form; unknowns $m$, $\lambda$), checked
  by `theory_figures/check_noise_free_predictor.py`; the law of the samples unchanged; the observed exponents; two ways open. Simulations out of the text and the SI (scripts
  stay uncited). Section 3 *The learner of the game of concepts*; records defined at Eq. 7; teaching and practice defined in the game. `equation_check.md` §47.
- **12-15, 17:45 (user).** The SI pointed to by paragraph at each use (`\SIpar{key}`, labels on the S4 paragraphs), no pointer at a section's head; the introduction's first paragraph fixed; the user's revision of Section 3's opening kept. `equation_check.md` §47 (end).
- **12-15, 18:10 (user).** No channel index: targets $F_n$, $\mathbf F$ bold; SI S1–S3 in the index $n$; Eq. 1 with $\mathcal D$, Eq. 2 the argmax alone; the explanation to the core, the reader focused on Eq. 3.
- **12-15, 18:20 (user).** The channels kept: $\mathbf F_n$ bold per sample, $\mathbf P$ the field with the channels; the SI derives one channel with $\mathsf F$ the vector over the fixed points.
- **12-15, 19:10 (user, 18:41).** The introduction's close: the theory serves us as well as the machines; the path (the brain, the children, nature's self-organisation, Gibbs's simplicity). Three references added (vicsek1995 read in part; goss1989 to read in the original; gibbs1881's wording to check on the original page). `equation_check.md` §48. **Text closed for the day; the user goes to the code tomorrow.**
- **12-15, 20:30 (user, 20:07).** Section 2 to its core: the law of the samples needs only the count of modes against fixed points and the tail of the spectrum, so the field
  equation and the evidence (old Eqs. 1–2) are out of the main text, and SI S1 (the predictor as a field) and S3 (least oscillation) are out of the SI; the law is **Eq. 1**,
  Section 3's equations shift by two (labels unchanged). The attainment of the bound cited to kernel regression (spigler2020); the Bayesian-field base cited at Section 3's
  opening, where it is taken; nadler2009, zhou2011, bishop1995, chapelle2001 no longer cited (in the bib). `check_noise_free_predictor.py` stays uncited. `equation_check.md`
  §49. **References (user):** not to be read now; one item before submission, when the introduction is sharpened; the bib's reading notes are the record.
- **12-15, 20:50 (user, 20:21).** The attainment of the law shown in the SI by the same count (samples on a grid fix the aliased sums; the least-energy interpolant of order
  $m$ shares each sum among the aliases as $|k|^{-2m}$; error = tail left out + tail folded in + the share given away, of the order of the tail when $2m\ge\nu$): paragraph
  *The interpolation of least oscillation*, script `check_least_oscillation.py` (error/tail 1.6–1.8 constant, 2.00 band-limited; $m<\nu/2$ fails). Section 3's opening and
  Section 2's attainment point to it; the nine field-theory citations dropped (parked as leaves, `roots_of_the_tree.md`). `equation_check.md` §50.
- **12-16, 16:30 (user's commit `105acaa`, his message of 15:40).** Introduction streamlined by the user, with a last paragraph drafting the results (tests to come from the
  code; a red note in the PDF marks the place). His `<...>` resolved with sources read in part: jumper2021 and silver2016 (examples), thompson2020 and villalobos2024
  (the limits, friends), grace2024 (faster than expected), topol2019, rolnick2022, degrave2022 (the problems the field has set itself); the theories cited to the base of
  Section 3, the theory of filtering added. Precision edits to his sentences listed in `equation_check.md` §51. No handover update (his instruction). Next: iterate on the
  intro today; back to the code tomorrow (the user on `Algebra`).
- **12-16, 16:45 (user's commit `223d94c`).** Second pass by the user; his new note on teaching humans answered with the data of the classroom (freeman2014, roediger2006,
  read in part); three grammar fixes. `equation_check.md` §52.
- **12-16, 18:50 (user's commit `07fee2a`).** Third pass by the user; the teaching point now in three fields (STEM classrooms, a language, physicians; karpicke2008,
  larsen2009 read in part). `equation_check.md` §53. The text is closed for the day; back to the code next (the user on `Algebra`).
- **12-16, 20:45 (user's commit `42d3165`).** Last pass of the day on the introduction; one dangling "to" removed. `equation_check.md` §54. Text closed; the code
  tomorrow.
- **12-16, 20:50 (user's commit `72f51e5`).** Final pass on the introduction; two spellings kept British for consistency. `equation_check.md` §55. Closed for the day.
- **12-17, 12:30 (user, 11:15).** The user's two points on the straightened game and the algebra derived from its invariants: Claude's reaction in
  `docs/theory/algebra.md` §11 (theorems: one letter at a time the game is 1D and exact; the algebra is the obstruction to straightening together; the
  quadratic Casimir of the motions is the metric and its value the mass, Wigner; the letters derive from the law by its symmetries, Killing; Eq. 9 is the
  weak form of a field equation, the stress of the posterior sourcing the law; conjecture: a master equation with one constant). Items placed by class in
  §3a. Next, on the user's word: script A (order $\gamma^2$ of Eq. 10), then B, then `Algebra::symmetries()`.
- **12-17, 12:30.** Scripts A and C run (`docs/theory/`): A, the orders of Eq. 10: BCH verified, $\mathcal L_3$ Sturm–Liouville (integrable at
  $\gamma^2$), $\mathcal L_5$ of degree four, the evidence of a soliton $\lambda_0=\kappa^2+\tfrac{32}{315}\gamma^2\kappa^6$ (numerically 0.1015 vs
  0.1016; orders 4 and 16 confirmed); C, the weak field equation: at the maximiser of the evidence $\langle\Delta^2\rangle_{\rm post}=\langle\Delta^2\rangle_K$
  (1.8249 = 1.8249), Hellmann–Feynman along the stream to six figures. Results in `algebra.md` §11.2. Next: script B (the reduction at $\gamma^4$ and
  $\gamma^6$ by a local conjugation, the Euler-operator test), then `Algebra::symmetries()`.
- **12-17, 13:30.** Script B (`docs/theory/check_reduction_to_second_order.py`): the operator of the evidence at finite step is conjugate by a local
  operator to a second-order one at $\gamma^4$ ($W_4$, $R_4$ explicit; eigenvalue error $O(\gamma^6)$ numerically, ratio 67 vs 64), and meets an obstruction
  at $\gamma^6$ (a quadratic degree-4 coefficient with Euler residue $-\zeta^{(6)}/189$). The induction stops at its second step. Open: the direct local
  Lax-flow test (sufficient vs necessary). Consequence for the 1D game: exact to $O(\gamma^4)$ within the soliton machinery. `algebra.md` §11.2.
- **12-17, 14:30.** Script D (`docs/theory/check_finite_step_soliton.py`): the scattering of the finite-step operator computed exactly; the shapes from
  the Liouville map of the reduced operators, $\zeta_0-\gamma^2\zeta_0'^2/12$ (reflection $O(\gamma^4)$, bound level restored to $\kappa^2$) and with
  $\zeta_4$ ($O(\gamma^6)$); the exact record without reflection found at $\gamma=0.4$ ($|R|\to5\times10^{-8}$) and $0.8$ ($10^{-6}$), beyond the series.
  **The 1D game is closed:** the records fixed by invariants and places exist at finite step; the flows between them are local to $\gamma^4$ only.
  `algebra.md` §11.2. Next: the manuscript's rewrite of the game in 1D (the ND packet as the old formulation), then `Algebra::symmetries()`.
- **12-17, 15:40 (user, 14:37).** Section 3.1 rewritten in one dimension (the flow box; the kicked operator; Eq. 10 with its orders; Lax, KdV, solitons; the
  orders beyond the small step, Eqs. 13–14; the exact records at finite step; the bound in 1D); the earlier formulation parked in a last section; the SI
  paragraph *The orders of the small step* with the numbers of scripts A, B, D (copied to `theory_figures/`). `equation_check.md` §56. Next, on the user's
  word: his pass on the new 3.1; then `Algebra::symmetries()` (the letters from the law) and the field equation in the algebra.
- **12-17, 16:10 (user, 15:00).** The prior of the record as a Gibbs density in its invariants: the count checked (`check_record_invariants.py`: power sums
  of the $\kappa$'s, $N$ independent for $N$ structures, the places carry none); a red note at the closure of 3.2 to develop it with the game; `algebra.md` §11.4.
  The closure of 3.2 already estimates $p_\xi$ and $p_e$ nonparametrically.
- **12-17, 16:25 (user, 15:09).** The Gibbs prior of the record stated in a few lines at the closure of 3.2 (facts: $N$ invariants, power sums, uniform in the
  places, $2N$ numbers), a short red marker left; 3.1 approved by the user. `equation_check.md` §57. **Next: the algebra** (`Algebra::symmetries()`, the letters
  from the law; then the field equation in the algebra).
- **12-17, 17:00 (user, 15:18).** `Algebra::symmetries(law, degree, weak)` and `Algebra::from_law()`: the letters derived from the law (the null space of
  $X\mapsto[X,L]$, or $[X,L]-cL$, on polynomial coefficients). Test G13: $e(2)$, the conformal fields (4, 6), Helmholtz (3), the sphere ($so(3)$), the half plane
  ($sl(2,\mathbb R)$), none, $e(3)$; all pass, g++ and clang++, Doxygen clean. `algebra.md` §11.5, `polynomial_concepts.md` §8c (G13). Stopped for the user's
  review; his questions on the algebra go to `algebra_primer.md` from now on (his rule of 15:18), the results to `algebra.md`.
- **12-18, 11:40 (user, 11:07).** The user's first questions on the algebra answered in `algebra_primer.md`, in place under §0 (the axiomatic bracket
  of Olver 1.45 against the commutator: no restriction, the commutator realises every Lie algebra and is Olver's bracket of vector fields), §1
  (what the adjoint does: the generator of the change of the alphabet under a frame change, $e^{aQ}Xe^{-aQ}=e^{a\,\mathrm{ad}Q}X$; two spaces,
  one grammar, covariance) and §2 (the physics of Killing: what comes back after two moves; the sign tells turn, stretch, shift; the metric of the
  alphabet and the law as its inverse). His rule: questions in the primer, results in `algebra.md`.
- **12-18, 18:30 (user, 18:09).** 3.1: the paragraph on the two topologies of the 1D game (line for shift and dilation, circle for the turn; finite-gap
  potentials; the topology as what the game sees of a kind). Three references NOT READ. `equation_check.md` §58. The user's questions of 12-18 on the
  algebra (bracket, adjoint, Killing, coordinates, alphabets, words, topology) answered in `algebra_primer.md` §0–§2.
- **12-20, 11:30 (user, 10:47).** Brainstorm recorded in `algebra_primer.md` §9: the general law $L(s,p)F=0$ (holonomic functions), its non-unique
  factorisation in the Weyl algebra (the factorisations are the solution space, checked on $p^2$), the two algebras of a law (point symmetries =
  frames; the differential Galois group = the algebra of the superpositions; a law factors iff the group has an invariant subspace), Picard–Vessiot
  as the master equation in the weak sense. To read: Ore 1933, van der Put–Singer 2003, Kovacic 1986, Stanley 1980, Zeilberger 1990. Code items:
  right division and factorisation in `PolynomialOperator`; a scalar part in `symmetries()`. Tomorrow: the primer point by point.
- **12-20, 11:40 (user, 10:56).** The root below Lie: the Weyl algebra with $[p,s]=1$ (`PolynomialOperator`), from which the law of a function, its
  factorisations (solutions, frames), its Galois group (superpositions) and its point symmetries (Lie's letters) follow in order. Reading order for
  Claude before writing the next primer: Ore 1933; van der Put–Singer 2003 (first chapters); Kovacic 1986; Stanley 1980 and Zeilberger 1990. Then a
  primer on the law and its two algebras, worked on the sine and the Airy law, to go through point by point with the user. The external test: the
  alphabets built from streams against the order in which children learn.
- **12-20, 12:20.** Reading: Singer's LMS introduction READ in full (Prop. 1.3.28 right factors = invariant subspaces; Thm. 1.6.12 the law from the Lie
  algebra as a connection; 1.7.20 isomonodromy = complete integrability); Kovacic 1986 and Zeilberger 1990 READ IN PART; Ore 1933, Stanley 1980 and the
  van der Put–Singer book not reachable, to be sourced by the user. Log in `algebra_primer.md` §9.
- **12-22, 09:40 (user, 08:15).** The user sourced Ore 1933 (JSTOR), Stanley 1980 and the van der Put–Singer book; read: Ore and Stanley in full, the book's
  Ch. 1, 2, 4.1–4.3, 5.1–5.3, 11.1 and 11.7, and the reading of Kovacic 1986 and Zeilberger 1990 completed. Bib entries with status (ore1933, stanley1980,
  vanderput2003, singer2007, kovacic1986, zeilberger1990); the results in `algebra.md` §12: the ring of the law and Ore's similarity and decomposition
  theorems; the Galois group of a law, Prop. 1.31 / Remark 1.33(2) (its algebra is the minimal one in which a frame-equivalent connection can be written) and
  Thm. 11.30 (the law written from the letters, $Y'=(A_0+A_1z)Y$, $SL_2$ example); the algorithms (indicial polynomials, Riccati, Beke, eigenring, symmetric
  powers, Kovacic's cases); the holonomic class, with the point that the sech$^2$ law and its records are holonomic in $t=\tanh\kappa s$ (Legendre, checked)
  and not in $s$. Primer §9's log updated. **For the code (§3a):** right division, GCRD/LCLM, Ore's transform and the eigenring in `PolynomialOperator`;
  the Galois side of `from_law` (minimal algebra of a connection) later.
- **12-22, 15:40 (user, 14:39).** `docs/theory/law_primer.md`: the primer on the law and its two algebras, to go through point by point (§0 the cast,
  the sine and Airy laws, and the dictionary; §1 the ring of the law, right division, the Riccati remainder, factorisation and Ore's similarity; §2 the
  Galois group, worked on five laws, monodromy and Stokes; §3 factors = invariant subspaces, the reflectionless record as a law that factors at every
  energy in the chart $t$; §4 the algebra sourced from the connection, Prop. 1.31, the frame as the only freedom; §5 the law from the letters, Thm.
  11.30, the $SL_2$ law in scalar form $y''=(s^2+2)y$ with Kovacic's test; §6 point symmetries vs Galois, the bridge for constant coefficients, the code's
  `symmetries()` on the four laws; §7 the chart and the holonomic class; §8 what it suggests for the code and the paper, to settle). Checks:
  `check_law_primer.py` (sympy) and `check_law_primer_symmetries.cpp` (the library). The user's questions go in place. **Rule kept:** no change to the
  code or the paper until the primer is settled; then the code (division, GCRD/LCLM, transform, eigenring, the connection's algebra) and the rewrite of
  3.2–3.4.
- **12-25, 18:30 (user, 17:04).** The user's first questions on the law primer (rational vs polynomial coefficients; the D-finite class and the
  ways out; the comparison with networks; the kinds of factors and the theorems to keep; 1D vs $N$D). Appendix D of the book read (partial
  differential operators, integrable systems, (D.4) zero curvature, the PV theory for finite-rank systems; bib updated). `law_primer.md` §0 rewritten
  as the foundation (0.1 the proposition; 0.2 polynomial or rational coefficients, pseudo-division; 0.3 the class and the three ways out, the
  flows of the letters that keep the class; 0.4 networks, facts only; 0.5 the nonlinearity is in the coefficients; 0.6 $N$D to 1D along a commuting
  set of letters, the Casimir and the non-commuting letters as what is not 1D, the shifts' sine laws vs the turn's Bessel law; 0.7 cast and
  dictionary; the questions recorded with answers) and §1 polished (the shape (4.3) of a factor of order one; the three kinds of second-order laws,
  correcting "$p^2+1$ irreducible"; the theorems to keep (a)–(k)). Checks added to `check_law_primer.py` (0a clearing denominators and
  pseudo-division; 0b flows of $v(s)p$; 0c Helmholtz separated in Cartesian and polar charts).
- **12-25, 18:50 (user, 17:21).** `law_primer.md` §0 restructured at the user's request: 0.1 the proposition in $N$ coordinates (letters, Casimir with
  a value, the ring of partial differential operators; why it pushes to 1D: infinite rank of a single law, no common straightening of non-commuting
  letters); 0.2 the reduction in five steps (maximal commuting set, common chart, eigen-equations → integrable finite-rank system (D.4), separation
  with the Casimir tying the parameters, the game in 1D); what stays $N$-dimensional (the algebra as kinematics, the Casimir relation, non-separable
  records → numerics); 0.3–0.8 the 1D parts renumbered. **Agreed with the user: the theory is written in 1D; $N$ dimensions only in the algebra and
  in numerics.**
- **12-27, 09:20 (user, 12-26, 21:46).** The user's remark: in $N$D the object built is a transformer $\mathbf x\mapsto\mathbf x'$, so the primary
  unknown is a vector-valued flow fixed by a vector law. `law_primer.md` 0.1–0.2 rewritten: the transformer's generator is the vector field, its
  vector law is the determining system $[\mathbf v\cdot\mathbf p,L]=cL$ (linear, finite rank, Killing bound; the letters as solutions; App. D /
  Kolchin applies; `from_law` solves its rational solutions), the scalar law is the Casimir (infinite rank, from the stream); the reduction now in
  five steps from the scalar law to the vector law to the letters to the straightened chart to the 1D game. Check 0d added (the determining system
  of Helmholtz written out by sympy: conformal Killing + harmonic components, $c=0$, three letters of degree $\le1$).
- **12-27, 15:10 (user, 13:38).** The user's statement of the proposition: what is learned is a flow $\Psi(s,\mathbf x)=e^{sQ_{\rm tot}}\mathbf x$, a
  transformer keeping the dimension; the unknown is $\mathbf v(\mathbf x)$; no scalar function to learn (a network's notion); frame = the parameters
  $(s_1..s_k)$; probabilities are the only scalars; analogue theory, matrices last. `law_primer.md` §0 rewritten in his order: 0.1 the proposition
  (reversibility and completeness of the flow, dimension kept and mixed states, the point/operator duality), 0.2 the algebra of letters (expansion
  in letters = canonical coordinates of the second kind, BCH; the law as Casimir; the vector law = determining system with check 0d; `from_rule`),
  0.3 the reduction to one coordinate (the frame parameter = the coordinate along the letter), 0.4–0.9 the 1D parts. "Frame" now only in the
  paper's sense; the book's change of basis called a gauge in §4. Agreed: a few more iterations on §0 here, then a new chat for §1 onwards.
- **12-27, 16:10 (user, 14:38).** Second round on §0: the working statement on the held record and mixtures (0.1); "Casimirs, values and languages"
  in 0.2: one letter several values = the spectrum, the law of a superposition is the LCLM (check 0e), one value scales, ratios do not; Casimirs
  share the letters, more Casimirs = more labels; different algebras = languages (user's conjecture); mixing = closure; fewest letters in a fixed
  chart and degree, Prop. 1.31 as the Galois form; memory note §7; four ideas for the code (dictionary of letters, sparse fit, growth rule, the
  error-vs-letters test). Questions recorded.
- **12-27, 17:00 (user, 15:20).** Third round on §0: (iv) the game and the law on the example $\cos s+3\cos2s$ — the game moves, the law holds the
  family and is the spectral analysis done once (Prony, check 0f recovers $\pm1,\pm2$ from 12 samples); (v) curves, orbits and capacity — the
  orbit of a letter has constant invariants (helix, curvature and torsion checked), Casimir values label the family and commuting letters the
  modes, orbit dimension ≤ letters, capacity to be defined (two counts), word length as the open exponential count. Questions recorded.
- **12-29, 15:30 (user, 14:16).** Last round on §0 in this chat: (vi) of 0.2 — the two routes (Prony: frame known, values fitted; the game: law chosen,
  frame found by continuity alone), the game working in the family without a basis; the transform of an algebra as the decomposition over the
  orbit of a fixed function (wavelets = the affine algebra $\{p,sp\}$; Grossmann–Morlet–Paul 1985 and Daubechies NOT READ, from memory), in this
  theory the held record as mother function and the frame as the coefficients; the names of the values (torus and its circle, $\mathbb Z/n$ for
  discrete cycles, "mass" from Wigner, the user's rule: the name of a Casimir value is the name of what the law fixes); the pipeline stream → law
  (evidence) → letters and Galois group → game; capacity later. **Handover to the next chat:** start from `docs/theory/law_primer.md` as in the
  repository; first the practical steps of 0.3 (the chart of a letter from its flow, the law rewritten in it, orbit plots for the shift, the turn
  and the dilation), then §1 onwards point by point; the user's questions in place; checks in `check_law_primer.py`.
- **12-29, 15:45 (user, 14:29).** Closing question recorded in the primer (languages as algebras; surprise shaped by earlier training): a
  conjecture with its test — two learners, two initial algebras, one stream, compared on the law reached — for the code after the pure game.
- **12-29, 14:50 (new chat; user, 14:32).** `law_primer.md` 0.3, step 3: the practical steps of the reduction, (a)–(d), worked for the shift, the turn and the
  dilation of the plane, checks 0g and 0h of `check_law_primer.py`, figure `docs/theory/law_primer_orbits.png`. (a) The chart from the flow: the flow applied to
  a transverse section (Olver 1.29), $(x,y)$, $(\theta,r)$, $(\ln r,\theta)$; $Q\sigma=1$, $Q\eta=0$ and $\Psi_s\circ\Phi=\Phi(\sigma+s,\eta)$ exact. (b) The law in
  the chart: a letter is a strict symmetry iff the coefficients are free of $\sigma$, weak iff they are $e^{c\sigma}$ times functions of the invariants; Helmholtz
  strict for the shift and the turn, Laplace weak with $c=-2$ for the dilation, Helmholtz not even weak (the $\kappa^2c=0$ of check 0d). (c) The 1D law
  along each letter: $p^2+(\kappa^2-k_y^2)$, $p^2+m^2$ on the circle with the Casimir in the transverse Bessel law, $e^{-2\sigma}(p^2-m^2)$ with $r^{\pm m}$.
  (d) The orbits plotted: in the plane, in the chart (a translation), and the Gram matrix of the orbit (a function of $s-s'$ for the shift and the turn, the
  turn's wrapping round; for the dilation only under $d^2x/r^2$, the flat measure of its chart: a letter is unitary for the measures its flow preserves);
  the word $e^{s_1p_x}e^{s_2J}$ a surface, the parallelogram defect $2a\sin(b/2)=0.2474$ against $ab=0.25$, the Gram matrix of a word a function of the
  differences iff the letters commute. No change to the code or the manuscript. **Stopped for the user's review; next, §1 onwards point by point.**
- **2027-01-01, 20:50 (user, 20:39).** The user's point on 0.2: the game needs a set of letters, not the values of the law; the letters come from
  which Casimirs, so the learner's first part has to source the Casimirs (the algebra) from the evidence on the training sequence, where the frames
  are easy to get — the master equation's place (§5–§6); Prony not a step of the learner; whether the first part needs values as well is open.
  `law_primer.md` 0.2: the stale "Eq. 1" (the old field equation) corrected to Eq. 4 (the evidence), the count $L_n$ after Eq. 5, the closure
  Eq. 16, the record's invariants from the spectrum of the operator (Eq. 12); (iv) and (vi) reworded (the closure holds the record, the law is its
  spectrum read after the game; the learner's two parts are teaching and practice, the values an input of neither); new (vii): the strict letters
  of a Casimir do not see its value and only the scaling letters do (check 0d), so the alphabet needs the Casimir up to its unit; the paper's
  evidence selects letters within a given alphabet (Section 3, $L_n$, the prototype's numbers); the selection of the alphabet itself is the open
  strong form, with the facts towards it (the rule of the Casimir, the Casimir as a metric with Killing letters, Hellmann–Feynman sourcing a
  quadratic law's coefficients, the ladder of the invariants). Question and answer recorded under §0. No change to the code or the manuscript.
  **The user goes ahead with §1.**
- **01-02, 14:40 (user, 13:36).** Two points. (1) The working statement of 0.1 on mixtures replaced by a pointer to §5–§6 in the user's words:
  the two algebras of a law, point symmetries (frames, the pure game) and the Galois group (a superposition of solutions is a point of the solution
  space moved by the Galois algebra, not a mixture of concepts), to be developed when he reaches §5. (2) His question on (iv): the modes of the
  letters from the factorised law against the solitons of the game, the Lax from the algebra, and whether the hierarchy holding to an order only
  means the route is not the real one. Answered in `law_primer.md` 0.2 (viii) with check 0i (sympy, exact): the potential of the game is the
  autocorrelation of the held record along the letter and obeys the record's law (the law is the Fourier spectrum of $\ell$; no Prony; even about
  the frame); the invariants $\kappa_n$ are the scattering data of the same $\ell$, another transform, and the two spectra do not match (the
  soliton's Fourier spectrum $2\pi D\omega/\sinh(\pi\omega/2\kappa)$, continuous; a finite law has no bound level; Mathieu all gaps open); the first
  Lax operator is the letter, exact at every order, and the higher ones are the fractional powers of the law, $(\mathcal L^{1/2})_+=p$,
  $4(\mathcal L^{3/2})_+=$ the paper's $M$ with Eq. 11 recovered, which hold to $\gamma^4$ only and the algebra does not ask for; the one-soliton's
  commuting operator $M_3-\kappa^2p$ obeys $M^2=\mathcal L(\mathcal L-\kappa^2)^2$, the invariants for roots (the exact form of "the Lax from the
  algebra"; Burchnall–Chaundy, Novikov, Krichever, Gelfand–Dickey, Ince, Suris, NOT READ, flagged); what could regain integrability at finite
  step is a law of the step or a background other than the Gaussian (Suris's families, McMillan), open. Question and answer recorded under §0.
  No change to the code or the manuscript. **Stopped for the user's review (first iteration on this point).**
- **01-02, 17:10 (user, 15:45).** The user's second round. (viii) confirmed: the expansion of $C$ in modes needs no Gaussian (the Gaussian only makes
  the potential linear in the modes; other backgrounds add the harmonics of the $k_n$, check 0i (a')); points 2–5 of (viii) settled, no change to the
  paper for them. **Manuscript edited at his word** (archived `archive/games_of_concepts_before_modes_paragraph_2027-01-02.tex`): one paragraph after
  Eq. 10, the potential as a function of the modes of the concept, inline mathematics, equation numbers unchanged, 23 pages, logs clean, `.aux` and
  `equations.dox` regenerated; `equation_check.md` §59. §0.3 revised on his questions: step 2 needs the Casimir as an operator only, the value one
  more eigenvalue (the reduction needs no law in advance); the three letters are of two algebras ($e(2)$; the similitude algebra, no polynomial
  Casimir) and the chart needs the letter alone; (a) rewritten in his characteristic steps (invariants from $dx_i/dx_1=v_i/v_1$, $y_1=\int dx_1/v_1$,
  the two freedoms $f(I)$ and $y_1+g(I)$, the method local with the turn's two branches glued by atan2; check 0j); (b) restated around the Casimir,
  no value, with the one piece of information strict/weak carries: the weak letters belong to the Casimir without value and move the value between
  sectors ($e^{sD}$: $\kappa\to e^s\kappa$), a value fixed drops them. Questions and answers recorded under §0. **Stopped for the user's review.**
- **01-02, 17:30 (user, 16:11).** Clarification on (b), in place: the weak letters come from the determining system $[C,Q]=cC$ with $c$ unknown, in
  any coordinates (not from the chart, which only displays the criterion; not from $[C,Q]=0$, which has the strict solutions only); so $[C,Q]=0$
  never yields the dilation, and the alphabet of the bare Casimir that includes the paper's third kind is the weak system's; by Jacobi $c$
  vanishes on commutators, the strict letters contain the derived algebra. **Stopped for the user's review.**
- **01-02, 17:50 (user, 16:28).** Are the weak letters needed? In (b): weak letters belong to the law of value zero only ($cc_0=0$); not replaceable
  by strict letters as transformations (the norm changes under $e^{sD}$, strict letters are unitary; $D$ is a derivation of $e(2)$, not a member; the
  line topology is what the game sees, not what the letter does); whether a stream needs the dilation is a question about the data (no zoom in the
  paper's video; approach to a camera is a zoom). Recommended: source from the weak system, let the evidence keep or drop; $[Q,C]=0$ alone is a
  learner that cannot zoom. **Stopped for the user's decision.**
- **01-02, 18:10 (user, 16:41).** The user's reading confirmed with one rewording (in (b); check 0k): a weak letter acts on the family of laws,
  $e^{sD}(\Delta-c_0)e^{-sD}=e^{-2s}(\Delta-e^{2s}c_0)$, a letter of the member $c_0=0$ alone; strict and weak close into one algebra (Jacobi,
  $c_{12}=Q_1c_2-Q_2c_1$; the six conformal letters of the plane checked), the strict ones an ideal only for constant $c$; they are Olver's symmetries
  on solutions; the Killing form of $e(2)$ has signs $(-,0,0)$ and the dilation adds $+2$. Agreed: source from $[Q,C]=cC$, the value of the strict
  letters from the data, the weak letters with the bare Casimir, their use decided by the evidence. **Stopped.**
- **01-02, 18:20 (user, 17:06).** The notation $e^{sD}(\Delta-c_0)e^{-sD}$ explained in (b): the law read after the move (the adjoint action on
  operators, above points and records), by the chain rule; a turn leaves the law and its value, a zoom scales the value. **Stopped.**
- **01-02, 19:00 (user, 18:21).** In (b), with check 0l: the chain rule written out for the zoom and the turn; one zoom scales every sector of a
  record at once (the conjugation distributes over the factors; a word of letters scales all by $e^{2\sum s_i}$; no letter scales one sector
  alone); the commutators spelled out, $[Q,c]=Q(c)$ and Jacobi giving $c_{12}=Q_1c_2-Q_2c_1$, with the table of the six letters of the plane. Check 0j's
  invariant renamed (it shadowed the imaginary unit). **Stopped.**
- **01-02, 19:10 (user, 18:53).** What $c_{12}$ is for, in (b): closure of the algebra with every word's scale known, and whether the scale separates
  from the motions (constant $c$: the strict letters an ideal, the zoom movable to one end of a word, the normal form of `Algebra::word`). **Stopped.**
- **01-02, 19:45 (user, 19:18).** The user's point: the weak algebra of the Laplacian in the plane is the conformal one, $Q_f$ with $f$ holomorphic,
  the Witt ladder $z^{n+1}$; a way to build the library. `law_primer.md` 0.2 (ix) with check 0m: rung by rung confirmed ($c=-2\,\mathrm{Re}f'$,
  $[Q_m,Q_n]=(n-m)Q_{m+n}$, $2(N+1)$ letters at degree $\le N$); the correction that in $d\ge3$ the special conformal letters need a multiplier on
  the record (3, 7, 7, 7 without, 4, 8, 11, 11 with: Liouville's 10 plus the gain; 1D: the affine pair without, $sl(2)$ plus the gain with — the
  scalar part of `symmetries()`, code item of 12-20); the shear and the anisotropic zoom on no rung (no perspective from the Laplacian); the cut at
  degree 2 closed (Möbius), the rung $n=2$ opening the whole ladder. Virasoro from memory, NOT READ. **Stopped; the user's last point of the day.**

### Start text for the next chat (12-29)

> We continue ConceptsAI (repo `fratax75/ConceptsAI`, branch `main`; pull first). Read `paper/conceptsai_plan.md` (rules, build log, handover),
> then `docs/theory/law_primer.md` in full: it is the base for revising the theory of the paper and we go through it point by point; my
> questions are answered in place under the point they concern ("Question (user, date) / Answer"), every claim with a number comes from
> `docs/theory/check_law_primer.py` or `check_law_primer_symmetries.cpp`, results in the `.txt` files next to them. §0 is settled except the
> practical steps of the reduction to one coordinate (0.3, step 3): start there — the chart of a letter from its flow, the law rewritten in it,
> and the orbit of a record under one letter and under a word, plotted, for the shift, the turn and the dilation — then §1 onwards. Rules as
> always: one step at a time, stop after each and wait for my review; no change to the code or the manuscript until the primer is settled
> (then the code: right division, GCRD/LCLM, Ore's transform, the eigenring in `PolynomialOperator`; the algebra of a connection; then the
> rewrite of 3.2–3.4 in 1D); the manuscript is archived before any edit; references read before cited (status in the bib comments); plan
> copies kept identical (`paper/`, `/home/claude/`, project doc) with a build-log entry at each step; British spelling; facts, no conclusions.
