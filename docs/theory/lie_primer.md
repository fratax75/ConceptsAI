# A Lie primer for ConceptsAI: generators, how they act, and invariants

*2026-12-13, for the user, who asked for one source. Everything here is standard; what is ours is the dictionary to the code and the paper,
given in the last column of each table. Every number and identity is checked by `check_lie_primer.py` (results in
`check_lie_primer_results.txt`). Companion notes: `generators_and_laws.md` (the three objects), `algebra_primer.md` (the constants of
structure, Killing, derivations, ideals, dictionaries), `polynomial_concepts.md` (the rule of the product).*

## 1. A generator is a vector field, and its exponential moves functions

A one-parameter group of motions of the plane, $\mathbf x\mapsto g_s(\mathbf x)$ with $g_0$ the identity and $g_sg_t=g_{s+t}$, has an
infinitesimal generator, the vector field $Q=a(\mathbf x)\,\partial_x+b(\mathbf x)\,\partial_y$ with $(a,b)=\frac{d}{ds}g_s(\mathbf x)|_{s=0}$.
This is Lie's form, and the code writes it as a polynomial in $x$ and $p=\partial_x$ of degree one in $p$: the turn $J=x\,p_y-y\,p_x$,
the shift $p_x$, the dilation $x\,p_x+y\,p_y$. The exponential of the generator acts on **functions**, and moves a function as a whole:
$$e^{sQ}f(\mathbf x)=f(g_s\mathbf x),\qquad e^{sJ}f(x,y)=f(x\cos s-y\sin s,\;x\sin s+y\cos s),\qquad e^{sp_x}f(x,y)=f(x+s,y)$$
(check 1, to order $s^{13}$). No point of the function is singled out: that is the difference between a generator, $Q_{\rm op}$, and
a matrix on the points, $Q_{\rm mat}$. A record is a function on the plane; a concept moves it this way (Eq. 8 of the manuscript,
$\mathbf z_t=e^{s_kQ^k}\bar{\mathbf z}$). The amounts $s$ are the **description**, and the orbit $\{e^{sQ}f\}$ is the set of all the
appearances of one held record under one concept.

| in Lie | in the code and the paper |
|---|---|
| vector field $Q$ | `Concept::op()`, a `PolynomialOperator` of degree one in $p$ |
| its flow $e^{sQ}$ on functions | the record moved, $e^{s_kQ^k}\bar{\mathbf z}$; `Implementation` later, on a grid or a basis |
| the orbit of $f$ | the appearances of a held record; the family of one concept |
| the group parameter $s$ | the description, the frame |

## 2. Several generators: the commutator closes, and the flows do not commute

The commutator of two vector fields is a vector field again, $[Q,R]f=Q(Rf)-R(Qf)$ (the second derivatives cancel, check 2), so
the generators of a set of motions span a **Lie algebra**, closed under the bracket, with the bracket written on the letters,
$$[Q_k,Q_l]=f_{kl}{}^m\,Q_m ,$$
the **constants of structure**, which obey $[Q,[R,S]]+[R,[S,Q]]+[S,[Q,R]]=0$ (Jacobi, check 3). For the plane: $[J,p_x]=-p_y$,
$[J,p_y]=p_x$, $[p_x,p_y]=0$, and with the dilation $[D,p_x]=-p_x$, $[D,J]=0$ (check 2). The constants are the grammar of the concepts
(`Algebra`): the same in every implementation, since a commutator of matrices on any family of functions has the same coefficients.
When two generators do not commute their flows do not either, and the difference begins with the commutator (check 4):
$$e^{sQ}e^{sR}-e^{sR}e^{sQ}=s^2[Q,R]+O(s^3)$$
(Baker–Campbell–Hausdorff). This is why the order of two concepts matters by exactly their commutator, and why a learner that keeps
the algebra can tell "turn then shift" from "shift then turn" with one number per pair of letters.

**One sign to remember.** The same group written as matrices on points and as vector fields on functions has constants of
structure of opposite sign: for the turns of space, $J_x=y\,p_z-z\,p_y$ and cyclic, $[J_x,J_y]=-J_z$ as vector fields (check 7), while
the matrices give $+J_z$. The pullback $f\mapsto f\circ g_s$ reverses the order of a product. Nothing is wrong on either side; the
dictionary between the two fixes the convention once (`generators_and_laws.md` §2, and `Implementation`).

| in Lie | in the code and the paper |
|---|---|
| the bracket, the structure constants $f_{kl}{}^m$ | `commutator(Concept, Concept)`, `Algebra::constants()` |
| closure under the bracket | `Algebra::closes()`, `close()`: the rounds of commutators |
| BCH: order matters by the commutator | `Algebra::word()`, `same()`: when two strings mean the same |

## 3. What a generator leaves alone: invariant functions and invariant operators

Two different things are called invariants, and the code keeps them apart.

An **invariant function** is one the flow does not change, $Qh=0$: $h$ is constant on every orbit. For the turn, $r^2=x^2+y^2$
(check 5); for the shifts along $x$, any function of $y$ alone. The invariant functions of a set of generators label the orbits:
they say *which* orbit a record is on, and so they are what a held record is, up to its position (Section 3.2 of the manuscript: the
held record is the orbit, the frame is the position on it).

An **invariant operator**, a **Casimir**, is a polynomial in the generators that commutes with every generator, $[C,Q_k]=0$: it is
the same in every frame, and on a family that the generators carry into itself it is a number. For the motions of the plane the
Casimir is the blur, $p_x^2+p_y^2$, which commutes with $J$, $p_x$, $p_y$ and not with the dilation, $[\Delta,D]=2\Delta$, because it
has degree $-2$ (check 5). For one generator every polynomial in it is a Casimir, trivially, and the useful one is the lowest:
$J^2$ on the plane, whose value on the sector of angular frequency $m$ is $-m^2$ (check 6); for the turns of space,
$J_x^2+J_y^2+J_z^2$, whose value on the harmonics of degree $l$ is $-l(l+1)$ (check 7), the familiar $-\hbar^2 l(l+1)$ of angular
momentum without the $\hbar$ and the $i$. `Algebra::invariants()` finds the Casimirs of an alphabet as the null space of
$C\mapsto([Q_1,C],\dots,[Q_K,C])$ on the words.

**The law.** The law, $Q_{\rm law}$, is a Casimir of the algebra set to its value on a family (it belongs to the alphabet, not to one letter; 12-14): $J^2+m^2$ on the sector $m$,
$p^2+\omega^2$ on the sines of frequency $\omega$ (Eq. 6 of the manuscript). It annihilates the family and moves nothing. For one
generator it is the minimal polynomial of the generator's matrix on the family (Prony), and its roots are the spectrum: the part
of any implementation that does not depend on the representation. Along an orbit the value is conserved: $J^2(e^{sJ}h)=-4\,e^{sJ}h$
for $h$ in the sector $m=2$, for every $s$ (check 9). This is Noether in these terms: the generator of a symmetry is conserved along
its own flow, and the quantity conserved along the orbit of a family is the value of its law. A scaling of the parameter,
$s\to\omega s$, scales every root, so the law is kept normalised and the scale is the unit of the description (`Concept::unit()`).

| in Lie | in the code and the paper |
|---|---|
| invariant function, $Qh=0$ | what labels an orbit: the held record up to its frame |
| Casimir, $[C,Q_k]=0$ | `Algebra::invariants()`, `is_invariant()`; the blur, $J^2$ |
| Casimir with its value on a family | the law; `Algebra::invariants()` with a value on a family; Eq. 6 |
| conserved along the orbit | the value of the law, the same at every $s$ |
| Wigner–Eckart: a representation is labelled by its Casimir values | the sectors of a record: `algebra.md` §10 |

## 4. Representations: the same algebra on different families

A **representation** of the algebra is the algebra written as matrices on a space, with the same constants of structure. A finite
family of functions that the generators carry into itself gives one: the coordinates $\{x,y\}$ under the turn give the $2\times2$
matrix with rows $(0,1)$ and $(-1,0)$; the pair $(F,F')$ under the shift gives the matrix of Eq. 6; the polynomials of degree
$\le d$, the harmonics, the sines, the Hermite functions, a grid of pixels, each gives one. These are the **implementations**,
$Q_{\rm mat}$: numbers that change with the family and keep the constants of structure and the Casimir values (`Concept::implementation()`,
`algebra.md` §5–7). The enveloping algebra, the polynomials in the generators, is where the Casimirs and the laws live; the
generators themselves are the degree-one part, closed under the bracket and not under the product.

## 5. Straightening: every generator is a shift in its own coordinate, locally

Where a generator does not vanish there are coordinates in which it is a plain shift (the flow box, or straightening, theorem):
the turn is $\partial_\theta$ in polar coordinates, $Jh(r,\theta)=\partial_\theta h$ (check 8), away from the origin where it
vanishes. Commuting generators are shifts in common coordinates at once; non-commuting ones are not, and that obstruction is the
algebra itself. This is the sense of `polynomial_concepts.md` §5 ("a concept is a plain shift in its own coordinate") and of the
user's active alignment: aligning a sensor to a concept is choosing the coordinate in which that concept is a shift, one concept at
a time when they do not commute, which in a basis means the basis in which that generator is diagonal (`algebra.md` §10).

## 6. For the physicist: where this sits

- Symmetries of a differential equation (Olver's subject): the generators that carry solutions into solutions. Our law is the
  equation and our generator its symmetry; the family is the solution space. For the sine, $p$ carries solutions of
  $(p^2+\omega^2)F=0$ into solutions because $[p,p^2+\omega^2]=0$: a symmetry of a law is a generator that commutes with it, which is
  the Casimir condition read the other way.
- Noether: a one-parameter symmetry of an action gives a conserved quantity. Here the action is the evidence of the game and the
  frame its path; the quantity conserved along an orbit is the value of the law. The precise correspondence, through the Lax
  pair of Eq. 16, is the subject of `literature_learning_a_concept.md` and is for later.
- Quantum mechanics: the generators are the observables without the $i$ ($p=d/dx$, not $-i\hbar\,d/dx$), the Casimirs are the
  quantum numbers (angular momentum), the representations are the sectors; `algebra.md` §10.

## 7. What to read when the time comes (not read in full yet; from memory, not to be cited before)

Olver, *Applications of Lie Groups to Differential Equations* (chapters 1–2: vector fields, flows, the flow box; chapter 2:
symmetries of equations); Hall, *Lie Groups, Lie Algebras, and Representations* (the matrix exponential, BCH, representations);
for the Casimirs and the sectors, any text on angular momentum in quantum mechanics (Sakurai, chapter 3). None of this is needed
for the code, which checks every identity it uses.
