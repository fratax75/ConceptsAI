# ConceptsAI {#mainpage}

One code for learning by concepts, built bottom up from the equations of the manuscript *Conceptual learning and
its learner via nonlinear games of knowledge* (Section 3, *Learning by concepts*). Every class is documented against
the equations it implements: \eq{C-sine} is the concept of a sine, \eq{C-setting} the record, \eq{C-operator} the
operator of the evidence, \eq{C-closure} the closure of the game. The page \ref equations lists every label with
its present number.

## The idea that organises the code

The manuscript separates three things (\sec{C-triad}), and the code has one class for each.

- An **operator** is a polynomial in the coordinates \f$x\f$ and the derivatives \f$p=\partial_x\f$, kept as a short
  table of coefficients, on which sums, products and commutators are computed exactly by the one rule that moves a
  power of \f$p\f$ through a power of \f$x\f$. This is the class `PolynomialOperator`, with no meaning attached.
- A **concept** is a generator, \f$Q_{\mathrm{op}}\f$, the same in every representation: an operator that moves a function as
  a whole, in the sense of Lie: a shift is \f$p_x\f$, the turn \f$x\,p_y-y\,p_x\f$. It is a letter of an algebra, and what
  the letters share is the algebra's invariant, its Casimir, which with a value on a family of records is the law the family
  obeys (\f$p^2+\omega^2\f$ for the sines of \eq{C-sine}); the invariant belongs to the algebra, not to the letter. This is the
  class `Concept`.
- Its **implementation** \f$Q_{\mathrm{mat}}\f$ is the generator written in a representation, numbers: the matrix that turns the
  values of a record on a lattice, or in a basis (\eq{C-setting}); made from the concept when needed, not what is kept.
  This is the class `Implementation`.
- Its **frame** \f$s_k(t)\f$ is what the game finds for each sample: where on its orbit the sample is, and along a stream a
  path; a few numbers in the place of the \f$M\f$ of a record, and what a word reads of it.
- With several concepts there is the **algebra**, their grammar: the constants of structure
  \f$[Q_k,Q_l]=f_{kl}{}^m Q_m\f$, whether the set closes, the standard form of a string of concepts, what does
  not depend on the alphabet, and the map between two alphabets (the end of \sec{C-triad}). This is the class `Algebra`.

## The classes, in the order of building

Each class uses only the classes built before it, has one header and one source, one test (a small `main`), and
every member documented with its formula.

| level | class | what it is | needs |
|---|---|---|---|
| 0 | `PolynomialOperator` | a polynomial in \f$x\f$ and \f$p\f$ (later times a matrix on the channels): sum, product, commutator, adjoint, the action on a polynomial function; no meaning attached | nothing |
| 0 | `Concept` | a generator \f$Q_{\mathrm{op}}\f$, a letter: the kind by the adjoint; the bracket; the implementation \f$Q_{\mathrm{mat}}\f$ of the generator on a family of functions | `PolynomialOperator` |
| 0 | `Algebra` | a set of concepts with its grammar and its invariants (the Casimirs, the laws), computed on their generators: constants of structure, closure and dimension, standard form, invariants, maps between alphabets | `Concept` |
| 0 | `Lattice`, `Support` | where a record lives: pixels, channels, spacing; the weights that say which values count | nothing |
| 0 | `Record`, `Stream` | the values of a record in a representation (the lattice of pixels first); an ordered set of records | `Lattice` |
| 0 | `Density` | a density with its logarithm and its closure from weighted samples: the background \f$p_e\f$, the step \f$p_\xi\f$ | nothing |
| 1 | `Implementation` | a concept on a lattice or in a basis: \f$Q\mathbf z\f$, \f$e^{sQ}\mathbf z\f$, its inverse; how far it is from unitary | `Concept`, `Record` |
| 1 | `Frame` | a distribution over the amounts \f$\mathbf s\f$: multiply by a potential, one step of the diffusion, moments | `Density` |
| 2 | `HeldRecord` | \f$\bar{\mathbf z}^0\f$ on its own lattice, with how much each place was seen | `Record`, `Support` |
| 2 | `StreamMaker` | a controlled stream with its truth, \eq{C-setting} read from right to left | `Implementation`, `Density` |
| 2 | `Potential` | \f$\ell(\mathbf z_t,\mathbf s)=\ln p_e(\mathbf z_t-e^{s_kQ^k}\bar{\mathbf z}^0)\f$ over a frame | `Implementation`, `HeldRecord`, `Density` |
| 2 | `EvidenceOperator` | \eq{C-operator} applied along a stream, forwards and backwards: posteriors, pairs, evidence | `Frame`, `Potential` |
| 3 | `Closure` | the closure, \eq{C-closure}, the held record, the background and the step from the posteriors | all above |
| 3 | `Game`, `Measures` | the loop of \sec{C-steps} and the four measures | all above |
| later | `ConceptLearner`, `FramePacket`, `Parts` | the second step (\eq{C-hf}) on the coefficients of a `Concept`; the packet (\eq{C-hartree} to \eq{C-packet}); several held records | |

## The numerical base

One library, libtorch (the C++ core of PyTorch): tensors, linear algebra, Fourier transforms, and automatic
differentiation for the derivatives of the evidence (\eq{C-hf}). The header `conceptsai/tensor.hpp` makes
`double` the type of every tensor and states the house rules. The tables of `PolynomialOperator`, `Concept` and `Algebra` are exact and
need no tensor; the numbers appear from `Record` and `Implementation` on.

## Tests

Each test prints its numbers, one per line with the expected value and the tolerance, and returns the number of
failed checks (`tests/check.hpp`). `ctest --test-dir build` runs them all; a test runs alone as `build/test_Concept`.
The Python prototype of the game fixes the numbers that `Game` must return.
