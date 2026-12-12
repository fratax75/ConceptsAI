# One concept, three objects: the generator, the law, the implementation

*2026-12-12, from the user's question of 18:14 (the turn written as a matrix, as a polynomial, and as a vector field).
Every number below is from `check_generators_and_laws.py`; results in `check_generators_and_laws_results.txt`.*

## 1. The three objects, on the turn

The turn of the plane can be written in three ways, and the three play three roles.

| name | what it is | example, the turn | what it does |
|---|---|---|---|
| $Q_{\rm mat}$, the **implementation** | a matrix on a finite set of numbers, a representation | $R=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ on a point $(x,y)$ | $e^{sR}$ moves the point by the angle $s$ |
| $Q_{\rm op}$, the **generator** | the vector field on functions, $\sum_{ij}R_{ij}\,x_j\,\partial_i$; first order in $p$ | $x\,p_y-y\,p_x$ (the `Concept` of the code) | $e^{sQ_{\rm op}}f(\mathbf x)=f(e^{sR}\mathbf x)$: the whole function moved, no point touched (check 1) |
| $Q_{\rm poly}$, the **law** | a polynomial in the generator, set to a value | $Q_{\rm op}^2+1$, i.e. $Q_{\rm op}^2=-1$ | it does not move anything; its kernel is the family of functions with that value (check 3) |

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
sense of "$Q_{\rm poly}$ is the compact form of $e^{sQ_{\rm mat}}$": the law fixes the functions of $s$, the matrix fixes how they are
combined.

**Memory** (check 5). A generic implementation on $N$ numbers keeps $N^2$ numbers; its law keeps $N$, the roots, which are the spectrum
of the generator on the family, the part of the matrix that does not depend on the basis; the generator as a vector field keeps the
coefficients of its field, two for the turn, whatever $N$. What a concept keeps is the generator's field and the value of its
invariants; the matrix is made when needed, and that is the division of the paper between a concept and its implementation.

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

## 3. Where the texts mix the roles, and what to say instead

- **Manuscript, 3.1.** "The concept is the operator, $p^2+\omega^2$. It is defined in the form of Lie, by the functions that its
  transformation does not move, $e^{s(p^2+\omega^2)}F=F$." The second sentence exponentiates a law as if it were a generator. The
  statement is true (the kernel is fixed by the exponential) but it is not Lie's form, whose generator is $p$, and it is what lets a
  reader take the three objects for one. The paragraph that follows, "Its implementation is the transformation that carries those
  functions into one another, the third of Eqs. (6)", is the generator's exponential in a representation, which is right. **Proposed
  rewriting, to apply only on the user's word, after the archive:** "Three things are in Eq. (6)" becomes four, named as above: the
  generator, $p$, in whose exponential the function moves along its orbit; the law, $p^2+\omega^2$, the concept proper, the polynomial in
  the generator whose value does not change along the orbit and which holds for every sine of that frequency; the implementation,
  the generator written in a representation; the description. The "concept" of the rest of the paper is then the generator with the
  values of its invariants, which is what all its implementations have in common: the constants of structure and the spectrum.
- **Manuscript, 3.2, the three kinds.** The unitary and the invertible kinds are properties of generators (the adjoint). A selection,
  $A^2=A$, is not a generator: $e^{sP}=1+(e^s-1)P$ is a gain on the selected part, not a selection. A selection is the projector on the
  kernel of a law, that is, on a sector. The kinds are of two roles, and the text can say so in one sentence.
- **`polynomial_concepts.md`.** §2 (one concept, a finite number of channels: a polynomial in $p$ of degree at most the number of
  channels) is about laws: Prony's minimal polynomial. §4 and §5 (which variables; closure under the commutator) are about generators.
  §6 (the potential $\ell_w(s)$) is about the operator of the game. The note is right in each point and names none of the three roles;
  one paragraph at its head, pointing here, fixes it.
- **The literature.** Symmetry discovery learns implementations, matrices on the data; Prony and principal differential analysis learn
  laws, on one coordinate; a transformer keeps implementations (`text_in_transformers.md`). None keeps the generator as a field with
  the values of its invariants, which is the representation-free object, and that is the difference to state in the paper.

## 4. For the code

Nothing structural: `Concept` is the right ambient object (the Weyl algebra), and the role is a property computed from it, not a
second class.

- `Concept::degree_p()` already tells the role: 1, a generator of a motion; 2, an operator of the game or a law; a law of a given
  generator is recognised as a polynomial in it. Add `is_generator()` (degree in $p$ at most one) and document the roles in the
  class comment.
- `Algebra`: the letters are generators; assert it, with a clear message, since the commutator table is meaningful for any elements
  of the Weyl algebra but closure "in the sense of Lie" is for vector fields (the metaplectic chain of degree two, $x^2,p^2,xp$, closes
  too, and stays allowed as an explicit option).
- `Algebra::law(letter, span)` or `Concept::minimal_polynomial(implementation)`: the law of a generator on a finite family, $m(Q)$,
  from the minimal polynomial of its matrix on the span; and the inverse check, that the law annihilates the family. This is the
  object that the learning of a concept fits (what the data carry to zero), and the Casimir with its value is its general form,
  which `Algebra::invariants` already computes.
- `Implementation` (later): the sign convention of §2, fixed once, with a test that the constants of structure read from the matrices
  agree with those of the concepts.
