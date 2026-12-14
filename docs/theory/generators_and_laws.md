# One concept, three objects: the generator, the law, the implementation

> **Corrected on 2026-12-14** (`concepts_algebra_skills_memory_game.md` §10): the mathematics below stands, the attribution does not.
> A concept is the generator alone, a letter of an algebra; the law is a Casimir of the *algebra* with its value on a family,
> shared by every letter, and it belongs to `Algebra`, not to `Concept`. Read "the concept is the generator with its law" below
> as "the letter, and the invariant of its alphabet". The code of §4 (law normalised with its unit) was removed from `Concept`
> on 12-14 and is in the history (`fd1095b`) for when the game needs it in `Algebra`.

*2026-12-12, from the user's question of 18:14 (the turn written as a matrix, as a polynomial, and as a vector field), and his
answer of 18:41, which fixed the names: the **concept is the generator with its law**, $Q_{\rm op}$ and $Q_{\rm law}$, the two objects one
needs to operate; $Q_{\rm mat}$ is an implementation, what symmetry discovery and a trained network keep. The notation is now in the
manuscript (3.1, 3.2) and in the notes. Every number below is from `check_generators_and_laws.py`; results in
`check_generators_and_laws_results.txt`.*

## 1. The three objects, on the turn

The turn of the plane can be written in three ways, and the three play three roles.

| name | what it is | example, the turn | what it does |
|---|---|---|---|
| $Q_{\rm mat}$, the **implementation** | a matrix on a finite set of numbers, a representation | $R=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ on a point $(x,y)$ | $e^{sR}$ moves the point by the angle $s$ |
| $Q_{\rm op}$, the **generator** | the vector field on functions, $\sum_{ij}R_{ij}\,x_j\,\partial_i$; first order in $p$ | $x\,p_y-y\,p_x$ (the `Concept` of the code) | $e^{sQ_{\rm op}}f(\mathbf x)=f(e^{sR}\mathbf x)$: the whole function moved, no point touched (check 1) |
| $Q_{\rm law}$, the **law** | a polynomial in the generator, set to a value | $Q_{\rm op}^2+1$, i.e. $Q_{\rm op}^2=-1$ | it does not move anything; its kernel is the family of functions with that value (check 3) |

The three are not three representations of the same thing. The implementation and the generator are the same Lie-algebra element in
two representations (on points, on functions), and either exponentiates to a motion. The law is a different kind of object: an element of
the *enveloping* algebra, a polynomial in the generators, and its role is to annihilate, not to move. Exponentiating a law gives a gain
on each sector, not a motion (check 6: $e^{s(Q^2+1)}x^2=e^{s}\tfrac{x^2+y^2}2+e^{-3s}\tfrac{x^2-y^2}2$).

**The law is derived from the generator.** On a finite family of functions that the motion carries into itself (an orbit's span) the
generator is a matrix $Q_{\rm mat}$, and the law is its minimal polynomial taken in the generator, $m(Q_{\rm op})$: for the turn on the
span of $x$ and $y$, $m(\lambda)=\lambda^2+1$ and $(Q_{\rm op}^2+1)x=(Q_{\rm op}^2+1)y=0$. On all functions of the plane the kernel of
$Q_{\rm op}^2+1$ is the sector of angular frequency one, $A(r)\cos\theta+B(r)\sin\theta$: on polynomials of degree $\le d$ its dimension
is $2\lfloor(d+1)/2\rfloor$ (2, 4, 6, 8 for $d=1,3,5,7$; check 3). So the law in the Weyl algebra is one statement, free of the
representation, and in each representation it selects the sector with that value of the invariant. This is the Casimir with its value:
$Q^2$ commutes with $Q$, and the law says which eigenvalue of the Casimir the family has. For $\mathfrak{so}(3)$ it is $J^2=-j(j+1)$
and the sectors are the spins (Wigner–Eckart, `algebra.md` §10).

**The sine of Eq. (6) of the manuscript, read this way** (check 4). Generator: $p=d/dy$, the shift. Law: $p^2+\omega^2$, i.e. the
Casimir $p^2$ of the shift algebra has the value $-\omega^2$; its kernel is the sines of frequency $\omega$, of any amplitude and
phase. Implementation: the matrix of the generator on the pair $(F,F')$, $\begin{pmatrix}0&1\\-\omega^2&0\end{pmatrix}$, whose
minimal polynomial is the law. Description: $s$. Held record: $F(0)=(a,b)$, the point of the family from which the orbit starts.
The exponential of the implementation is the law's solutions arranged by the matrix: $e^{sM}=c_0(s)\,1+c_1(s)\,M$ with
$c_0=\cos\omega s$, $c_1=\sin\omega s/\omega$, $m(d/ds)\,c_k=0$ and $c_k^{(j)}(0)=\delta_{jk}$ (Sylvester). This is the precise
sense of "$Q_{\rm law}$ is the compact form of $e^{sQ_{\rm mat}}$": the law fixes the functions of $s$, the matrix fixes how they are
combined.

**Memory** (check 5). A generic implementation on $N$ numbers keeps $N^2$ numbers; its law keeps $N$, the roots, which are the spectrum
of the generator on the family, the part of the matrix that does not depend on the basis; the generator as a vector field keeps the
coefficients of its field, two for the turn, whatever $N$. **The concept is the two together, $Q_{\rm op}$ with $Q_{\rm law}$** (user,
18:41): the generator says how to move and the law what is kept, and neither is the concept alone, since a law alone cannot be
applied and a generator alone does not say which family. The matrix is made when needed, and that is the division of the paper
between a concept and its implementation.

## 2. Two things to keep in mind

- **A sign.** The map $A\mapsto Q_{\rm op}^A=(A\mathbf x)\cdot\nabla$ reverses commutators: $[Q^A_{\rm op},Q^B_{\rm op}]=-Q^{[A,B]}_{\rm op}$
  (check 2). The structure constants read from matrices on points and from vector fields on functions differ by a sign unless the
  function is moved rather than pulled back, $f(e^{-sA}\mathbf x)$, which is what a picture does when it turns. The code's constants are
  all read from vector fields, so they are consistent among themselves; the sign enters only in a dictionary between an implementation
  as matrices on points and the concepts (G10, `Implementation`), and it is to be fixed there by the convention, once.
- **The real Weyl algebra holds more than generators and laws.** A polynomial in $x$ and $p$ of degree one in $p$ is a vector field, a
  generator of a motion. Degree two in $p$ gives operators of two other roles, both used in the paper: the blur $p^2$ and the
  operator of the evidence $Dp^2+\ell(s)$ of Eq. (12), which generate flows that are not motions (diffusion along the stream; they are
  the Hamiltonians of the game, in the coordinates of the frame, not of the record); and the laws, which generate nothing. In the
  oscillator basis these are all band matrices (`algebra.md` §5), which is why one class holds them; what differs is the role.

## 3. Where the texts mixed the roles, and what they say now (applied 12-12, 19:10, user's decision of 18:41)

- **Manuscript, 3.1.** "The concept is the operator, $p^2+\omega^2$. It is defined in the form of Lie, by the functions that its
  transformation does not move, $e^{s(p^2+\omega^2)}F=F$." The second sentence exponentiates a law as if it were a generator. The
  statement is true (the kernel is fixed by the exponential) but it is not Lie's form, whose generator is $p$, and it is what lets a
  reader take the three objects for one. The paragraph that follows, "Its implementation is the transformation that carries those
  functions into one another, the third of Eqs. (6)", is the generator's exponential in a representation, which is right. **Applied** (archive
  `paper/archive/games_of_concepts_before_generator_law_2026-12-12.tex`): Eq. (6) now has three parts, the law $(p^2+\omega^2)F=0$, the
  orbit of the generator $F(y_0+s)=e^{sp}F(y_0)$, and the implementation $d/ds\,(F,F')^\top=Q_{\rm mat}(F,F')^\top$; "three things" became
  four, with the generator $Q_{\rm op}=p$, the law $Q_{\rm law}=p^2+\omega^2$ ("the law moves nothing"), the concept as the two together,
  and the implementation $Q_{\rm mat}$ as the generator written in a representation, whose minimal polynomial is the law; the last
  sentence of the paragraph says that symmetry discovery and a trained network find $Q_{\rm mat}$, and that the concept is what all
  implementations share, the generator and the spectrum that the law states. Section 2 says "the generators, as matrices" of
  symmetry discovery. The SI paragraph on the form of the response refers to the second of Eqs. (6) and to "the value that the law states".
- **Manuscript, 3.2, the three kinds.** The unitary and the invertible kinds are properties of generators (the adjoint). A selection,
  $A^2=A$, is not a generator: $e^{sP}=1+(e^s-1)P$ is a gain on the selected part, not a selection. A selection is the projector on the
  kernel of a law, that is, on a sector. **Applied:** two sentences in 3.2, "These two kinds are properties of the generator, read from
  its adjoint" and "A selection is not a generator and has no exponential to take: it is a projector, $A^2=A$, on the functions that a
  law selects"; and the $Q^k$ of Eq. (8) are named as the generators "in their implementation on the record".
- **`polynomial_concepts.md`.** §2 (one concept, a finite number of channels: a polynomial in $p$ of degree at most the number of
  channels) is about laws: Prony's minimal polynomial. §4 and §5 (which variables; closure under the commutator) are about generators.
  §6 (the potential $\ell_w(s)$) is about the operator of the game. The note is right in each point and named none of the three roles;
  **applied:** a paragraph at its head and a role line at the head of §2 to §8 (both copies, `paper/` and `docs/theory/`).
  `algebra.md`, `algebra_primer.md`, `concepts_algebra_skills_memory_game.md` and `text_in_transformers.md` carry one line each on
  what their $Q$ are.
- **The literature.** Symmetry discovery learns implementations, matrices on the data; Prony and principal differential analysis learn
  laws, on one coordinate; a transformer keeps implementations (`text_in_transformers.md`). None keeps the generator as a field with
  the values of its invariants, which is the representation-free object, and that is the difference to state in the paper.

## 4. For the code (user, 12-13, 11:21 and 11:39: two classes, composition; the law normalised)

**Two classes.** `PolynomialOperator` is `polynomial_concepts.md` §1 made a class: any polynomial in $x$ and $p$, with the exact
sum, product, commutator, adjoint, the two orders of writing, and `apply()` on a polynomial function; no meaning attached, no
`kind`, no named concepts (every example is built from `x()`, `p()` and `one()`). `Concept` is built on it by composition: a
private generator `op_` and a private law `law_`, read by `op()` and `law()`; one constructor, from the generator; `shift()` and
`turn()` by name for the tests; `kind()` by the adjoint of the generator (unitary or invertible; no selection, which is a
projector on a sector of a law and belongs with the records); the bracket of two concepts is a concept, the one operation of
the base kept on the class, since generators close under it and sums and products of generators are not generators. `Algebra`
takes concepts and computes on their generators (`generators()`); its invariants and words are operators (laws, products), its
letters from a rule are concepts. No assertion anywhere: the type says what a letter is.

**The law, normalised, with its unit** (user, 11:39). The generator gives the form of the law and not its value: $\omega$ is not
in $p$, it is what the invariant is worth on the data. A scaling of the description, $s\to\omega s$, scales every root by
$\omega$, so one number of the value is a unit of the description, and the law is kept with its smallest root that is not zero
at modulus one, the unit apart: for the sine the law is $p^2+1$ and the unit $\omega$. Only one number can be scaled away: the
turn on the sectors $0,1,2$ of an image has the law $Q(Q^2+1)(Q^2+4)$ with unit 1, and the ratios of the roots stay; for a
compact generator the unit is fixed by the generator itself (the angle, in which the orbit closes at $2\pi$). `set_law(family)`
finds the implementation $Q_{\rm mat}$ of the generator on a family of functions it carries into itself (`torch::linalg_lstsq` on
the coefficient vectors), its minimal polynomial $m$ (the first power that is a combination of the ones before), the roots of $m$ (the
eigenvalues of the companion matrix); every matrix and vector of `Concept` is a `torch::Tensor` (user, 12-13, 17:42: one object for
everything that may meet a tensor, so that the structure is one from the start), the tables of the operators staying exact maps, the unit, and the normalised law
$m(\mathrm{unit}\cdot Q)/\mathrm{unit}^k$, whose coefficients are exact; `set_law(Q_mat)` starts from a matrix given (the
$(F,F')$ matrix of Eq. 6); the user's recipe $Q_{\rm op}=\sum_{ij}A_{ij}x_j\partial_i$ is the family of the coordinates themselves,
$\{1,x_1,\dots,x_n\}$, a case of `set_law(family)` (a separate `set_law()` for it was removed on his review, 12-13, 12:12). `annihilator()` is the law in the units of the data, $m(Q)$,
which annihilates the family; `roots()` the spectrum in units of `unit()`. Test (`tests/test_Concept.cpp`, 46 checks): the turn
on $\{x,y\}$, $J^2+1$, unit 1, roots $\pm i$; the same law on the whole sector $\{x,y,r^2x,r^2y\}$; on the quadratics
$J(J^2+1)$ with unit 2; on $\{x,y\}$ and the quadratics $J(J^2+1)(J^2+4)$ with unit 1; the dilation on the quadratics $D-1$
with unit 2; the shift on $\{1,x,x^2\}$, $p^3$; the sine from the matrix of Eq. 6, law $p^2+1$, unit $\omega$, annihilator
$p^2+\omega^2$ to $10^{-16}$, and the same from the matrix on two values a step $h$ apart.

**Active alignment** (user's point 4, 11:21). Locally every generator that does not vanish is a shift in its own coordinate
(the flow-box theorem; §5 of `polynomial_concepts.md`), and commuting generators are shifts in common coordinates; the
obstructions are a fixed point (the turn at the origin: polar coordinates make it $\partial_\theta$ everywhere but there) and
non-commuting generators, for which no coordinates make all of them shifts at once. That second case is where the basis
enters: in the oscillator basis the turn is diagonal and the shift a band, one generator aligned at a time (`algebra.md` §10).
It is a change of coordinates of the frame, for `Implementation` and `Frame`; nothing in `Concept` now.
