# A primer on the algebra of concepts, with worked examples

For reading the class `Algebra` and section 2 of `algebra.md`, 2026-12-11. Everything is done on four small algebras of
three letters each, by hand, and the numbers are those printed by `check_algebra_primer.py` (results in
`check_algebra_primer_results.txt`) and by `tests/test_Algebra.cpp`. Convention as in the code: $[p,x]=1$;
$f_{kl}{}^m$ is the coefficient of $Q_m$ in $[Q_k,Q_l]$. The letters are generators, $Q_{\rm op}$, and the invariants of §6 are laws,
$Q_{\rm law}$, in the names of `generators_and_laws.md` (12-12).

The four examples:

| | letters | the rules |
|---|---|---|
| G2, Heisenberg | $x,\ p,\ 1$ | $[p,x]=1$, the rest zero |
| G3, the plane | $p_x,\ p_y,\ J=x\,p_y-y\,p_x$ | $[J,p_x]=-p_y$, $[J,p_y]=p_x$, $[p_x,p_y]=0$ |
| the turns of space | $J_x,\ J_y,\ J_z$ | $[J_x,J_y]=J_z$ and cyclic |
| degree two | $A=\tfrac12x^2,\ B=xp+\tfrac12,\ C=\tfrac12p^2$ | $[A,C]=-B$, $[B,A]=2A$, $[B,C]=-2C$ |

(The rules of degree two from the tables: $[x^2,p^2]=-4xp-2$ gives $[A,C]=-\tfrac14(4xp+2)=-B$; $[xp,x^2]=x[p,x^2]=2x^2$
gives $[B,A]=2A$; $[xp,p^2]=[x,p^2]p=-2p^2$ gives $[B,C]=-2C$. The test of `Concept` checks each.)

---

## 0. Why commutators, and not products

A concept is a generator: the thing that moves a record by a small amount, $\mathbf z\to(1+\varepsilon Q)\mathbf z$, and by
a finite amount through its flow, $e^{sQ}$. Two flows one after the other make a third flow, and its generator is given by
the commutator and nothing else:
$$e^{sA}e^{tB}=e^{\,sA+tB+\frac{st}2[A,B]+\dots}$$
(the formula of Baker, Campbell and Hausdorff: every further term is a nested commutator). So the commutators are
**all that the flows know of one another**: they say what a change of order costs, to second order in the steps, and
they fix the whole group law. The products $AB$ matter when an operator acts on a function (that is what `Concept`
computes exactly), but the *grammar* of a set of concepts, how they combine as transformations, is in the commutators.
This is why the algebra is a linear space of generators with the commutator as its product.

A commutator is itself a generator, and the table of what it is in terms of the letters,
$$[Q_k,Q_l]=\sum_mf_{kl}{}^m\,Q_m,$$
is the **constants of structure**. It is antisymmetric, $f_{kl}{}^m=-f_{lk}{}^m$, and obeys Jacobi's identity,
$[A,[B,C]]+[B,[C,A]]+[C,[A,B]]=0$, which is the only law a table of constants must satisfy to come from some
operators. When the commutators stay in the span of the letters the set **closes** and the span is a Lie algebra.

*Worked, the plane.* $e^{\theta J}e^{s\,p_x}e^{-\theta J}$ is a turn, a shift, and the turn undone: a shift along the
turned axis, $e^{s(\cos\theta\,p_x-\sin\theta\,p_y)}$ with our sign of $J$. Its derivative in $\theta$ at zero is
$e^{\theta J}p_xe^{-\theta J}=p_x+\theta[J,p_x]+\dots$, that is $[J,p_x]=-p_y$: the constant says in which direction a shift
turns when the turn is applied first. That one number, and
$[J,p_y]=p_x$, is the whole geometry of the plane's motions; the two shifts commute, $[p_x,p_y]=0$.

---

## 1. The adjoint matrices: an algebra as a set of matrices on itself

Every letter acts on the algebra by commutation, $\mathrm{ad}\,Q_k:\ Q_l\mapsto[Q_k,Q_l]$, a linear map of the
$K$-dimensional space of generators to itself: a $K\times K$ matrix, $(\mathrm{ad}\,Q_k)_{ml}=f_{kl}{}^m$ (column $l$ holds the
coefficients of $[Q_k,Q_l]$). This is the one representation that every algebra carries with it, built from the
constants alone, and the invariants of §2 are read off it.

*Worked, the plane*, letters in the order $(p_x,p_y,J)$:
$$\mathrm{ad}\,J=\begin{pmatrix}0&1&0\\-1&0&0\\0&0&0\end{pmatrix},\qquad
\mathrm{ad}\,p_x=\begin{pmatrix}0&0&0\\0&0&1\\0&0&0\end{pmatrix},\qquad
\mathrm{ad}\,p_y=\begin{pmatrix}0&0&-1\\0&0&0\\0&0&0\end{pmatrix}.$$
Read $\mathrm{ad}\,J$ column by column: $p_x\mapsto-p_y$ (column 1 is $(0,-1,0)$), $p_y\mapsto p_x$, $J\mapsto0$: a rotation
of the plane of the shifts, with the turn fixed. $\mathrm{ad}\,p_x$ sends $J\mapsto p_y$ and everything else to zero:
*nilpotent*, its square is zero.

*Heisenberg*: $\mathrm{ad}\,x$ sends $p\mapsto-1$, $\mathrm{ad}\,p$ sends $x\mapsto1$, $\mathrm{ad}\,1=0$; all nilpotent.
*The turns of space*: $\mathrm{ad}\,J_z$ rotates $(J_x,J_y)$, and so on: three rotations. *Degree two*:
$\mathrm{ad}\,B=\mathrm{diag}(2,0,-2)$, the scaling that stretches $x^2$ and squeezes $p^2$; $\mathrm{ad}\,A$ and $\mathrm{ad}\,C$
nilpotent.

---

## 2. The form of Killing and its signs

$$K_{ab}=\mathrm{tr}\big(\mathrm{ad}\,Q_a\,\mathrm{ad}\,Q_b\big)=\sum_{c,d}f_{ac}{}^d\,f_{bd}{}^c .$$
A symmetric matrix on the letters, built from the constants. Under a change of alphabet it changes as a quadratic form,
$K'=MKM^\top$, so its matrix changes but **the numbers of positive, negative and zero eigenvalues do not** (Sylvester's law
of inertia). These three numbers are the first thing one can say of a grammar before any dictionary.

What the signs mean: a direction with $K<0$ is one along which $\mathrm{ad}$ rotates (a compact direction: the flow comes
back); $K>0$ is a direction along which $\mathrm{ad}$ stretches (non-compact: the flow runs off); $K=0$ along a letter whose
$\mathrm{ad}$ is nilpotent (it shifts the other letters without turning or stretching them). A form that is negative
definite says the group is compact (Cartan's criterion, for an algebra with no zero direction); a form with zero
eigenvalues says there is a part that is nilpotent or abelian (an ideal of shifts, §4); zero altogether says the algebra
is nilpotent.

*Worked, the plane*: $\mathrm{ad}\,J^2=\mathrm{diag}(-1,-1,0)$, trace $-2$; $\mathrm{ad}\,p_x^2=0$; the cross terms vanish. So
$K=\mathrm{diag}(0,0,-2)$: signs $(+,-,0)=(0,1,2)$. One compact direction, the turn; two zero ones, the shifts.
*Heisenberg*: every product of two $\mathrm{ad}$'s has zero trace: $K=0$, signs $(0,0,3)$.
*The turns of space*: $K=-2\cdot\mathbb 1$, signs $(0,3,0)$: all compact.
*Degree two*: $K_{BB}=\mathrm{tr}\,\mathrm{diag}(4,0,4)=8$, $K_{AC}=\mathrm{tr}(\mathrm{ad}A\,\mathrm{ad}C)=-4$, the rest zero:
$$K=\begin{pmatrix}0&0&-4\\0&8&0\\-4&0&0\end{pmatrix},\quad\text{eigenvalues }8,\,4,\,-4:\ \text{signs }(2,1,0).$$
Two stretching directions and one that rotates; no zero: the algebra is simple (§4).

Four algebras of three letters, four different sign patterns: none of them can be carried into another by a change
of letters. This is the sense of "the invariants say it before one tries" in §8c of the note.

---

## 3. The derived algebra: how many independent commutators

The span of all the commutators $[Q_k,Q_l]$ is a subspace, the **derived algebra** $[\mathfrak g,\mathfrak g]$; its dimension is
the rank of the matrix whose rows are the vectors $f_{kl}{}^\cdot$ for $k<l$. It is what the grammar *produces*: the letters
that can be written as a change of order of two others. What is left when one forgets the order, $\mathfrak g/[\mathfrak g,\mathfrak g]$,
is the bag-of-words part.

*The plane*: the commutators are $\pm p_y,\ \pm p_x$ and $0$: rank 2. The shifts are produced by changes of order (a turn
and a shift, in the two orders, differ by a shift); the turn never is. *Heisenberg*: only $1$: rank 1. *The turns of
space* and *degree two*: rank 3, every letter is a commutator; such an algebra is called perfect, and these two are
simple.

---

## 4. Ideals: what a translation that keeps the rules can lose

A subspace $I$ is an **ideal** when commuting with anything keeps it inside: $[\mathfrak g,I]\subset I$. Ideals are exactly
the kernels of the maps that keep the rules (the homomorphisms): a map of the algebra to another that respects every
commutator can send to zero an ideal and nothing else, and the image is the quotient $\mathfrak g/I$ with the rules it
inherits. So an ideal is a set of **letters that are lost together**. The ideal generated by one letter is found by rounds:
start from the letter, add every commutator with the letters that is new, repeat.

*Worked, the plane*: start from $p_x$; $[J,p_x]=-p_y$ is new; $[p_x,p_y]=0$, $[J,p_y]=p_x$ already there: the ideal is
$\{p_x,p_y\}$, dimension 2. Lose one shift and the other goes with it; what is left, the quotient, is $\{J\}$ with no rule:
a language of one letter. Start from $J$: $[p_x,J]=p_y$, $[p_y,J]=-p_x$: everything, dimension 3. Lose the turn and all is
lost.
*Heisenberg*: $\{1\}$ is an ideal of dimension 1 (it commutes with everything: the centre); the quotient is $\{x,p\}$ with
$[p,x]=0$, the bag of words G1. $\{x,1\}$ is an ideal of dimension 2 ($[p,x]=1$ stays inside). *The turns of space* and
*degree two*: the ideal of any letter is the whole algebra; no map that keeps the rules can lose anything: a translation
is exact or empty. (An algebra with no ideal but $0$ and itself is called simple.)

---

## 5. Derivations: the freedom a grammar leaves to a dictionary

A **derivation** is a linear map $D$ of the generators that respects the commutator as a derivative does a product,
$$D[Q_a,Q_b]=[DQ_a,Q_b]+[Q_a,DQ_b].$$
Its flow $e^{tD}$ is a change of letters that keeps every constant as it is: a symmetry of the grammar, an automorphism.
Every $\mathrm{ad}\,Q_k$ is a derivation (Jacobi's identity says so): the **inner** ones, the symmetries that the algebra
generates by itself. The others are **outer**. The set of all derivations is the null space of a linear system in the
$K^2$ entries of $D$ (one equation for each triple $(a,b,k)$), and its dimension is the number of continuous parameters a
dictionary between two alphabets of this grammar is free to have: two dictionaries that both carry the constants differ
by such a symmetry.

*Worked, the plane*, 4 derivations: three inner, $\mathrm{ad}\,J$ (turn the axes of the shifts), $\mathrm{ad}\,p_x$ and $\mathrm{ad}\,p_y$
(move the centre of the turn: $J\to J+a\,p_y-b\,p_x$ keeps every rule), and one outer, the scaling $p_x\to\lambda p_x$,
$p_y\to\lambda p_y$, $J\to J$ (the unit of length: $[J,\lambda p_x]=-\lambda p_y$ holds). Hence the four free numbers of a
dictionary of the plane in §8c: the direction of the axes, the centre of the turn, the unit of length. Left from right,
$J\to-J$ with $p_y\to-p_y$, is a symmetry too but not a continuous one: it is not counted here, and it is why two exact
dictionaries can differ by that sign (the test of G10).
*Heisenberg*: 6 (two inner, $\mathrm{ad}\,x$ and $\mathrm{ad}\,p$, since $\mathrm{ad}\,1=0$; four outer: the three maps of
$\mathfrak{sl}_2$ on the pair $(x,p)$, which keep $[p,x]=1$, and the scaling $x\to\lambda x$, $p\to\lambda p$, $1\to\lambda^21$).
*The turns of space* and *degree two*: 3, all inner; a simple algebra has no outer derivation (a theorem), so its
dictionaries are fixed up to the algebra's own motions.

---

## 6. Invariants: the elements of Casimir

Among the polynomials in the letters (products of two, three, … letters, in the enveloping algebra: on our tables, just
products of concepts), the **invariants** are those that commute with every letter, $[Q_k,C]=0$ for all $k$. They are the
same in every alphabet, and in a representation their value labels it: the data of one representation share the value
of every invariant. The class finds them as the null space of the linear map $C\mapsto([Q_1,C],\dots,[Q_K,C])$ on the span
of the products up to a degree, with the exact product of `Concept`.

*Worked, the plane*: $C=p_x^2+p_y^2$. With the rule $[A,BC]=[A,B]C+B[A,C]$,
$$[J,p_x^2+p_y^2]=[J,p_x]p_x+p_x[J,p_x]+[J,p_y]p_y+p_y[J,p_y]=-p_yp_x-p_xp_y+p_xp_y+p_yp_x=0,$$
and $[p_x,C]=[p_y,C]=0$ since the shifts commute. The blur commutes with every motion: a set of records carried into each
other by the motions of the plane shares the value of $p_x^2+p_y^2$ on them, the $-k^2$ of §4 of `polynomial_concepts.md`,
the form of quantum mechanics as the invariant of the group. The dilation $D=x\,p_x+y\,p_y$ commutes with $J$ but
$[D,p_x]=-p_x$: not an invariant of the plane.
*The turns of space*: $J_x^2+J_y^2+J_z^2$, the total angular momentum, which labels the representation (the $\ell(\ell+1)$
of the spherical harmonics). *Heisenberg*: $1$ only, up to degree 2 ($x$ and $p$ have no polynomial that commutes with
both apart from the constants). *Degree two*: the Casimir of $\mathfrak{sl}_2$ exists in general, $B^2-2(AC+CA)$ in this
normalisation, but on the tables of $x$ and $p$ it is a *number*: $B^2=x^2p^2+2xp+\tfrac14$ and $AC+CA=\tfrac12x^2p^2+xp+\tfrac12$
by the rule of the product, so $B^2-2(AC+CA)=-\tfrac34$ (this realisation is one irreducible representation, and an
invariant acts on it as a constant, Schur's lemma): the class finds the constants only, which is the right answer here. When $K$ is not degenerate the quadratic invariant is $\sum K^{ab}Q_aQ_b$ with $K^{ab}$ the inverse of Killing;
for the plane $K$ is degenerate and the null space finds the invariant anyway.

---

## 7. A change of alphabet, and what each number does

With new letters $Q'_k=\sum_aM_{ka}Q_a$ ($M$ invertible), the constants change as a tensor,
$$f'_{kl}{}^m=\sum_{a,b,c}M_{ka}M_{lb}\,f_{ab}{}^c\,(M^{-1})_{cm},$$
the matrices $\mathrm{ad}$ by conjugation, Killing as $MKM^\top$. Hence the list of what does not change, in the order the
class computes it, and what each is for:

| number | what it is | what it says | where in the class |
|---|---|---|---|
| signs of Killing | inertia of $K_{ab}$ | compact, stretching and nilpotent directions; two grammars with different signs never translate | `signature()` |
| independent commutators | rank of $\{f_{kl}{}^\cdot\}$ | how many letters the order produces | `commutators()` |
| derivations | null space of $D[a,b]=[Da,b]+[a,Db]$ | the continuous freedom of a dictionary | `derivations()`, `freedom()` |
| ideals | subspaces with $[\mathfrak g,I]\subset I$ | letters lost together by a map that keeps the rules | `ideal_of(k)` |
| invariants | $[Q_k,C]=0$ for all $k$ | the labels of a representation; the same in every alphabet | `invariants()`, `is_invariant()` |

The dictionary itself (`dictionary()`) is the $M$ that carries one table into the other; the numbers above are checked
first, since when they differ no $M$ exists, and when they agree $M$ is found up to the derivations.

---

## 8. The same four algebras in the test of the class

`tests/test_Algebra.cpp` prints, for each of the four, exactly the numbers above: signs $(0,0,3)$, $(0,1,2)$, $(0,3,0)$,
$(2,1,0)$; commutators $1,2,3,3$; freedom $6,4,3,3$; the ideals of §4; the invariants of §6. The one difference between the
hand computation here and the class is that the class takes the letters as tables of $x$ and $p$ and *computes* the
constants by a least-squares fit of each commutator on the letters, where this primer takes the constants as given;
the fit is exact to rounding ($10^{-16}$) and `closes()` says whether the letters close at all.
