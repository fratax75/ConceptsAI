# A primer on the algebra of concepts, with worked examples

For reading the class `Algebra` and section 2 of `algebra.md`, 2026-12-11; the user's questions on the algebra and their answers are added in place, under the section they concern (from 2026-12-18). Everything is done on four small algebras of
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


**Question (user, 2026-12-18).** Olver's Definition 1.45 defines a Lie algebra axiomatically, a linear space with a bracket that is bilinear,
antisymmetric and obeys Jacobi, and says nothing of a product; we use $[A,B]=AB-BA$. Is ours a particular case, restricting us to some group?

**Answer.** No, in two directions. *First*, the commutator of operators obeys the three axioms always: bilinear and antisymmetric by inspection,
and Jacobi is an identity of any associative product (expand the three terms and the twelve products cancel in pairs). So every set of operators
that closes under commutators is a Lie algebra in Olver's sense, and ours are. *Second*, the converse: every Lie algebra in Olver's sense is
realised by commutators. The adjoint matrices of §1 realise it on itself, $\mathrm{ad}[A,B]=[\mathrm{ad}A,\mathrm{ad}B]$, which is Jacobi again,
written as the statement that $\mathrm{ad}$ is a homomorphism; what $\mathrm{ad}$ loses is the centre ($\mathrm{ad}\,1=0$ in Heisenberg), and
Ado's theorem says a faithful matrix realisation exists for every finite-dimensional algebra. And for Olver's own algebras, the algebras of vector
fields, the bracket of Definition 1.45 *is* the commutator: his (1.27)–(1.28), $[\mathbf v,\mathbf w]=\mathbf v(\mathbf w)-\mathbf w(\mathbf v)$,
is $\mathbf v\mathbf w-\mathbf w\mathbf v$ for the fields as first-order operators, the second-order parts cancelling. The axioms do not choose a
group; they say what a bracket must obey for a group to exist at all (Lie's third theorem: every finite-dimensional Lie algebra is the algebra
of some Lie group). What the axiomatic form buys is the brackets that are not written as commutators: the cross product on $\mathbb R^3$, which
is $\mathfrak{so}(3)$ in disguise; the Poisson bracket of functions on phase space, which is the commutator of $x$ and $p$ as $\hbar\to0$, ours
being the quantum version with $[p,x]=1$; a vector field thought of as an arrow rather than as an operator.

*For our theory.* A concept is a generator $Q=\mathbf v(\mathbf x)\cdot\mathbf p$, of degree one in $p$, and the commutator of two of them is
again of degree one, $[\mathbf v\cdot\mathbf p,\mathbf w\cdot\mathbf p]=(\mathbf v\cdot\nabla\mathbf w-\mathbf w\cdot\nabla\mathbf v)\cdot\mathbf p$:
the product $\mathbf v\mathbf w$, of second order, never appears in the grammar, only the bracket. So the algebra of concepts is exactly Olver's
Lie algebra of vector fields, with his bracket, and no more special than that. The products do exist in `PolynomialOperator`, which is the
Weyl algebra ($x$, $p$, $[p,x]=1$, all polynomials in them), and they are needed for two other things: the laws, which are quadratic (the Casimir
$p_x^2+p_y^2$ is a product), and the implementation on functions. The letters are the degree-one elements of that algebra. *Worked, the plane:*
$[J,p_x]$ as the commutator of operators, $(xp_y-yp_x)p_x-p_x(xp_y-yp_x)=-p_y$ by $[p_x,x]=1$; as Olver's bracket of the fields $\mathbf v=(-y,x)$ and
$\mathbf w=(1,0)$, $\mathbf v(\mathbf w)-\mathbf w(\mathbf v)=0-\partial_x(-y,x)=(0,-1)$, the field $-p_y$: the same number.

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


**Question (user, 2026-12-18).** The adjoint matrices are computed clearly, but what do they *do*? They are a map, but is it a transformation one
implements by commutators of $\mathrm{ad}\,Q_k$ with the letters, or a map used elsewhere? They are matrices and not generators, so it seems they
cannot be combined with the bracket of the letters, only among themselves, adjoints with adjoints and letters with letters. Is this right?

**Answer.** $\mathrm{ad}\,Q$ *is* a generator: the generator of the change of the alphabet when the frame is moved by $Q$. The exact statement is
$$e^{aQ}\,X\,e^{-aQ}=e^{a\,\mathrm{ad}Q}\,X=X+a\,(\mathrm{ad}\,Q)X+\tfrac{a^2}2[Q,[Q,X]]+\dots,$$
Olver's $\mathrm{Ad}$ of the group element $e^{aQ}$ and its generator $\mathrm{ad}\,Q$: move the frame by $Q$, and every letter $X$ of the
alphabet is seen in the moved frame as $e^{a\,\mathrm{ad}Q}X$, a combination of the letters with the coefficients given by the matrix exponential.
*Worked, the plane:* $e^{\theta\,\mathrm{ad}J}$ on $(p_x,p_y,J)$ is the matrix exponential of $\theta$ times the $\mathrm{ad}\,J$ of this section, a
rotation of the plane of the shifts, $p_x\mapsto\cos\theta\,p_x-\sin\theta\,p_y$, $J\mapsto J$: the worked example of §0, now as a matrix. So the
adjoint matrices are the alphabet's own rules of transformation under the frame changes that the alphabet generates: the dictionary of the
alphabet with itself, one matrix for each letter that moves the frame.

*On the notation (user, 11:35).* $(\mathrm{ad}\,Q)\,X$ is read as a matrix times a vector, and that reading is right: $\mathrm{ad}\,Q$ is a linear map
on the space of the algebra, $X$ a vector of that space, its $K$ coefficients in the alphabet, and $(\mathrm{ad}\,Q)X=[Q,X]$ is the matrix of this section
times the coefficient column of $X$; $e^{a\,\mathrm{ad}Q}X$ is the matrix exponential times that column. The colon above, $\mathrm{ad}\,Q:Q_l\mapsto[Q_k,Q_l]$,
only says what the map does to a basis letter. The notation is standard, written $\mathrm{ad}_QX$, $(\mathrm{ad}\,Q)(X)$ or $[Q,\cdot\,]$; the bare
$\mathrm{ad}\,Q\,X$ is avoided because it could be read as $\mathrm{ad}$ of the product $QX$. Olver writes $\mathrm{Ad}\,g$ for the group map and
$\mathrm{ad}\,\mathbf v$ for its generator. From here on: $(\mathrm{ad}\,Q)X$.

*A letter as a column, and the word (user, 11:45).* Once the alphabet is fixed, a letter and its column of coefficients are the same object,
$X=\sum_lx_lQ_l\leftrightarrow(x_1,\dots,x_K)$; column $l$ of $\mathrm{ad}\,Q_k$ holds the coefficients of $[Q_k,Q_l]$, so $(\mathrm{ad}\,Q_k)e_l$ is that column:
for the plane $(\mathrm{ad}\,J)(1,0,0)=(0,-1,0)$, which is $-p_y$. In the code, `adjoint(k)` times the column of $X$ is the column of $[Q_k,X]$, and
`combination(letters, coefficients)` turns a column back into an operator. The images sit in columns so that the matrix acts from the left on
columns, the usual convention for a linear map; there is no transposition behind the name. *Adjoint* here means the algebra represented on
itself, Olver's adjoint representation, $\mathrm{Ad}\,g\,X=gXg^{-1}$ and its generator $\mathrm{ad}\,Q$; it is not the other adjoint, the transpose or
Hermitian conjugate $Q^\dagger$ ($x^\dagger=x$, $p^\dagger=-p$) that `Concept::kind()` uses to tell a unitary concept from an invertible one. One
word, two things.

*Two spaces, one grammar.* A letter acts on functions, $Q:f\mapsto Qf$, a record moved. $\mathrm{ad}\,Q$ acts on letters,
$X\mapsto[Q,X]$, on the $K$ coefficients of $X$ in the alphabet. You are right that a $K\times K$ matrix multiplies a vector of coefficients and
not a function, so $\mathrm{ad}\,Q$ and $X$ are not added or bracketed with each other. But the two actions are tied by one rule,
$$e^{aQ}\,(Xf)=\big(e^{a\,\mathrm{ad}Q}X\big)\big(e^{aQ}f\big):$$
moving the frame of "$X$ applied to $f$" is applying the moved $X$ to the moved $f$. This is covariance, and it is the rule behind the
dictionary (§5, §7) and behind the invariants: $[Q,C]=0$ for every letter $Q$ says $e^{a\,\mathrm{ad}Q}C=C$, the law looks the same in every
frame. And $\mathrm{ad}$ is a *representation*: $[\mathrm{ad}A,\mathrm{ad}B]=\mathrm{ad}[A,B]$ (Jacobi), so the matrices obey the same table of
constants as the letters, and any computation of brackets can be done on the matrices with the same result, as test G10 does when it compares
two alphabets by their tables alone, the only loss being the centre ($\mathrm{ad}$ of a central letter is the zero matrix). In the words of the
class: $\mathrm{ad}\,Q$ is the implementation of $Q$ on the alphabet, by commutation, as `Concept::implementation(family)` is the implementation of
$Q$ on a family of functions, by application; the same letter, two matrices, one grammar.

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


**Question (user, 2026-12-18).** The form of Killing is clear as a computation; its physics needs the adjoint's.

**Answer, with the adjoint of §1 in hand.** Take a letter $Z$, move the frame a little by $Y$ and then by $X$, and ask how much of the twice-moved
letter $[X,[Y,Z]]$ lies along $Z$ itself; add over the alphabet. That is $\mathrm{tr}(\mathrm{ad}X\,\mathrm{ad}Y)=K(X,Y)$. On the diagonal, $K(X,X)$ asks
whether moving the frame twice along $X$ brings the letters back towards themselves or sends them away:
a turn, $[J,[J,p_x]]=[J,-p_y]=-p_x$, each shift comes back with the sign reversed, $K(J,J)=-2<0$; a stretch, $(\mathrm{ad}B)^2A=4A$, the letter
comes back on its own side, $K(B,B)=8>0$; a shift, $(\mathrm{ad}p_x)^2=0$, nothing comes back, $K(p_x,p_x)=0$. So the sign of $K$ along a letter
says, from the table of constants alone and before any flow is computed, what kind of motion of the frame that letter generates for the *other
concepts*: a turn (the flow of the alphabet comes back, compact), a stretch (it runs off), a shift (it slides the other letters without turning
or stretching them, nilpotent). Four algebras of three letters, four patterns: $(0,1,2)$ one turn and two shifts, $(0,3,0)$ three turns,
$(2,1,0)$ two stretches and a turn, $(0,0,3)$ three shifts. This is the first thing a learner knows of an alphabet it has just closed.

*The count, and what Sylvester counts (user, 16:04).* Two matrices are in play. $(\mathrm{ad}\,J)^2=\mathrm{diag}(-1,-1,0)$ is a map on the letters;
its eigenvalues, $-1,-1,0$, are the squares of those of $\mathrm{ad}\,J$, which are $\pm i,0$: a rotation. The form of Killing is another $3\times3$
matrix, on *pairs* of letters, $K_{ab}=\mathrm{tr}(\mathrm{ad}\,Q_a\,\mathrm{ad}\,Q_b)$; the trace of $(\mathrm{ad}\,J)^2$, $-1-1+0=-2$, is one entry of it,
$K_{JJ}$, and the others are $K_{p_xp_x}=\mathrm{tr}(\mathrm{ad}\,p_x)^2=0$, $K_{p_yp_y}=0$, the cross terms zero. So $K=\mathrm{diag}(0,0,-2)$, and the count of
Sylvester is of the eigenvalues of $K$, $0,0,-2$: $(+,-,0)=(0,1,2)$. The eigenvalues of $(\mathrm{ad}\,J)^2$ are never counted, only their sum enters $K$.
Under a change of alphabet $Q'=MQ$ the form changes by congruence, $K'=MKM^\top$, which changes the eigenvalues but not their signs' count. *Worked:*
the new letters $p_x+J,\ p_y,\ J$, i.e. $M=\begin{pmatrix}1&0&1\\0&1&0\\0&0&1\end{pmatrix}$, give
$$K'=\begin{pmatrix}-2&0&-2\\0&0&0\\-2&0&-2\end{pmatrix},\qquad\text{eigenvalues }-4,\ 0,\ 0:$$
different numbers, the same count $(0,1,2)$, and the same meaning, one direction along which the frame change turns the alphabet, two along which it
only slides it.

*What the form tells, and what it does not (user, 16:16).* In every alphabet the algebra has the same number of directions of each kind, and there is
always an alphabet in which each letter is of one kind, a turn, a stretch or a slide (the decompositions of Levi and Cartan: where $K$ is not
degenerate, compact and non-compact directions; where it vanishes, the solvable part, the shifts). Two limits. The kinds are not independent pieces
of the algebra: they act on each other, the turn rotates the shifts, and that action, the table of constants, is the rest of the grammar, which the
form does not contain. And the form is a coarse invariant, necessary and not sufficient: the Heisenberg algebra and three commuting shifts both have
$K=0$, signature $(0,0,3)$, and are different algebras. What different signatures rule out is certain; what equal ones allow is checked by the
constants, as in test G10.

*The notation $K_{ab}$ against $K(X,Y)$ (user, 16:16).* $K_{ab}=\mathrm{tr}(\mathrm{ad}\,Q_a\,\mathrm{ad}\,Q_b)$ is a number for each pair of basis letters,
the trace of the product of two matrices, and the $K\times K$ array of these numbers is the matrix of the form in that alphabet. For general elements
$X=\sum_ax_aQ_a$ and $Y=\sum_by_bQ_b$ the form is the number
$$K(X,Y)=\mathrm{tr}(\mathrm{ad}\,X\,\mathrm{ad}\,Y)=\sum_{ab}x_ay_bK_{ab}=x^\top Ky,$$
since $\mathrm{ad}\,X=\sum_ax_a\,\mathrm{ad}\,Q_a$ is linear in $X$: the form on the two coefficient columns, and $K_{ab}$ its values on the basis. The
invariance $K(e^{a\,\mathrm{ad}Q}X,e^{a\,\mathrm{ad}Q}Y)=K(X,Y)$ reads $(e^{a\,\mathrm{ad}Q})^\top K\,e^{a\,\mathrm{ad}Q}=K$: the frame change is orthogonal with
respect to $K$, which is why $K$ is a metric on the alphabet. The law $C=\sum K^{ab}Q_aQ_b$, with $K^{ab}$ the inverse matrix, is a product of operators,
not of matrices: for the turns of space $K=-2\cdot\mathbb 1$ and $C=-\tfrac12(J_x^2+J_y^2+J_z^2)$.

*Shifts in their own charts, and what makes letters not commute (user, 16:47).* One letter is a shift in a chart of its own, always (Olver 1.29).
Several letters are shifts in one common chart exactly when they commute, and only as many as the largest set of commuting letters: two for the
plane, one for the turns of space, two for Heisenberg. An algebra with a turn is never all shifts in any chart: a change of coordinates on the space
changes how each field is written, not the brackets, so the constants, $K$ and its signature are untouched. What makes two letters not commute is not a
metric: they are two flows on the same space and the second changes along the first; in $J$'s chart, polar coordinates, $J=\partial_\theta$ is a shift but
$p_x=\cos\theta\,\partial_r-\frac{\sin\theta}r\partial_\theta$ varies with $\theta$, so $[J,p_x]\ne0$; the chart that straightens $J$ is not the one that
straightens $p_x$, and the mismatch of the charts is the algebra. A metric enters elsewhere (`algebra.md` §11): given the space with a metric, the
law, the letters that keep it are the algebra of motions, and the quadratic Casimir of that algebra, written on the space, is the inverse metric. So the
*shape* of the Casimir as an operator on the space is the metric, and its *value* is the label of the representation, the $k^2$ of Helmholtz, the
frequency of the sine. The thread into §3: the derived algebra measures how far from commuting an alphabet is.

*The derivation of the invariance (user, 16:47).* $e^A\approx1+A$ gives $(1+A^\top)K(1+A)=K+(A^\top K+KA)+A^\top KA$, with a plus. The first-order
term vanishes not because $A$ is symmetric but because $KA$ is antisymmetric, $(KA)^\top=-KA$, which is the infinitesimal invariance
$K([Q,X],Y)+K(X,[Q,Y])=0$: with $\mathrm{ad}[Q,X]=[\mathrm{ad}Q,\mathrm{ad}X]$ (Jacobi) and the cyclic trace,
$\mathrm{tr}(\mathrm{ad}[Q,X]\,\mathrm{ad}Y)+\mathrm{tr}(\mathrm{ad}X\,\mathrm{ad}[Q,Y])=\mathrm{tr}(\mathrm{ad}Q\,\mathrm{ad}X\,\mathrm{ad}Y)-\mathrm{tr}(\mathrm{ad}X\,\mathrm{ad}Y\,\mathrm{ad}Q)=0$.
Then all orders follow: $A^\top K=-KA$ gives $(A^\top)^nK=(-1)^nKA^n$, so $e^{A^\top}K=Ke^{-A}$ and $(e^A)^\top Ke^A=Ke^{-A}e^A=K$. *Worked, degree two:*
$A=\mathrm{ad}\,B=\mathrm{diag}(2,0,-2)$ is not antisymmetric, $KA=\begin{pmatrix}0&0&8\\0&0&0\\-8&0&0\end{pmatrix}$ is, $e^A=\mathrm{diag}(e^2,1,e^{-2})$
stretches $A$ and squeezes $C$, and in $K_{AC}$ the two cancel, $e^2\cdot(-4)\cdot e^{-2}=-4$ (checked numerically to $10^{-15}$). *The turns of space:*
$\mathrm{ad}\,J_z$ is itself antisymmetric and $e^{\mathrm{ad}J_z}$ a rotation, the compact case, where invariance of $K$ and orthogonality coincide.

*The picture, and where the meaning sits (user, 16:59).* The commutator needs the two letters on one space, and once they are there any chart
of that space gives the same commutator, the bracket of two flows being coordinate-free: constants, Killing and signature survive every choice of
coordinates. A letter alone is a straight motion and nothing more. But its meaning is not given by the coordinates; it is given by two things no chart
changes: its relation to the other letters, and the shape of its orbits. In polar coordinates $p_x$ is written with $\cos\theta$ and $\sin\theta$, yet it
moves every point along a straight line, commutes with $p_y$ and is nilpotent in the algebra; $J$ is written $\partial_\theta$, a shift in the expression,
yet its orbits are circles and $K(J,J)=-2$. Turn and shift are properties of a letter among the others and of its orbits, not of one letter: $J$ alone on
a line would be a shift; $J$ with $p_x,p_y$ on the plane is the turn. Where the intuition "the space gives the meaning" is literally right is the
*representation*: the same abstract algebra is realised on different spaces, and there the look of each letter is given by the space it acts on,
$\mathfrak{so}(3)$ as the rotations of the sphere's points, as $3\times3$ matrices on vectors, as $(2\ell+1)\times(2\ell+1)$ matrices on the harmonics of
degree $\ell$, as the matrices $\mathrm{ad}$ on its own alphabet; one grammar, many implementations, which is `Concept::implementation(family)` and
`Algebra::adjoint()`. In the theory the frame space of the record is one realisation, and the law with its value picks the representation.

*Coordinates, alphabets and words (user, 17:13).* Coordinates do not swap roles: $p_x$ in polar coordinates still moves every point along a
straight line, its orbits never close and $K(p_x,p_x)=0$; that its expression contains $\partial_\theta$ means its straight lines change $\theta$, not that
it turns; $J$ written as $\partial_\theta$ has circles for orbits still. A shift is not a bare derivative in some chart, since every letter is that in its own
chart; the kind of a letter is its orbits and its relation to the others, and no change of coordinates touches either. What can present the algebra
with letters of other kinds is a change of *alphabet*: $p_x+J=xp_y-(y-1)p_x$ is a turn about the point $(0,1)$, so the alphabet $\{p_x+J,p_y,J\}$ has
two letters that turn and one that slides, with the signature $(0,1,2)$ unchanged, the two turns differing by a shift and being one turning
direction. Kinds belong to directions of the algebra; letters are a choice of basis in it. *Words.* A word is a composition of flows,
$e^{aQ_1}e^{bQ_2}\cdots$, a group element, a transformation of the record; its meaning is what it does, independent of coordinates and of alphabet,
and in another alphabet the same transformation is spelled by another word (the dictionary, §5, §7). What a word does to a record: it leaves every
invariant of the record unchanged, the eigenvalues and the values of the laws, and changes its frame, the places. So the meaning of a word is the frame
change it produces, and what does not change with coordinates is the group element, not its spelling; two spellings with the same effect are the same
element, and such identities, $e^{aJ}e^{bp_x}e^{-aJ}=e^{b(\cos a\,p_x-\sin a\,p_y)}$, are the grammar at the level of words, where Section 3.3 on text
begins.

*Who decides which letter is the turn (user, 17:39).* In its own chart every letter is $\partial$ of something, and alone, locally, $\partial_\theta$ and
$\partial_x$ cannot be told apart. Two things tell them apart, neither a metric. *The space:* on the plane $\theta$ is periodic, the orbit of $J$ closes,
which is topology; taking $(\rho,\theta)\in\mathbb R^2$ with $\theta$ not periodic is another space, on which $\partial_\theta$ is another letter with open
orbits, a shift. The game sees this with no metric: a compact concept brings the record back, and its law has roots on the unit circle (the sine),
a shift's real or zero. *The company:* turn in the sense of Killing is what a letter does to the other letters, $[J,p_x]=-p_y$, $[J,p_y]=p_x$, $\mathrm{ad}\,J$
rotating the alphabet; the same $\partial_\theta$ on a cylinder with the companions $\{\partial_\rho,\partial_\theta\}$ alone is a shift in Killing's sense
($K=0$) though its orbits close. A single letter has no Killing character; the kind is born with the alphabet. *Where the metric comes in:* it is one
way, and in the theory the way, of choosing the company: the letters that keep a law are the algebra of motions (`from_law`): the flat metric on $(x,y)$
gives $p_x,p_y,J$; the flat metric on the non-periodic $(\rho,\theta)$ gives $\partial_\rho,\partial_\theta,\rho\partial_\theta-\theta\partial_\rho$, another
algebra on another space, in which $\partial_\theta$ is a shift. Then Killing tells the kinds. The order is the user's: the law first, from the data; the
letters as its symmetries; their kinds from Killing; the value of the law labelling the representation. No one declares the metric; the stream does,
through the law.

*(The thread's consequence for the paper: 3.1 now states the two topologies of the 1D game, the line for a shift and for a dilation with $s=\ln r$, the
circle for a turn with the finite-gap potentials in place of the solitons; `equation_check.md` §58.)*

*The form as a metric, and the law.* $K$ is a quadratic form on the alphabet, invariant under every change of frame, $K(e^{\mathrm{ad}Q}X,e^{\mathrm{ad}Q}Y)=K(X,Y)$
(the trace does not see the conjugation): it is the metric of the alphabet. Where it is not degenerate, as for the turns of space and for
degree two, its inverse contracted with the letters, $C=\sum K^{ab}Q_aQ_b$, is the quadratic invariant of §6, the law: for the turns of space
$K=-2\cdot\mathbb 1$ gives $J_x^2+J_y^2+J_z^2$, and for degree two the inverse of the matrix of §2 gives $\frac18\big[B^2-2(AC+CA)\big]$, the
Casimir of $\mathfrak{sl}_2$. So for these algebras the law is the Laplacian of the Killing metric, the same object as the quadratic Casimir of
the algebra of motions being the metric of the space in `algebra.md` §11.1(c), with the alphabet in the place of the space. Where $K$ is degenerate,
as for the plane and for Heisenberg, it does not see the shifts, which form an ideal (§4), and the law is the invariant form of that ideal,
$p_x^2+p_y^2$, found by the null space of §6 anyway: the metric of the plane, on which the turn acts as a rotation. In one line: the form of
Killing reads off the alphabet which letters turn, which stretch and which slide, and, where it is a metric, the law is its inverse on the
letters.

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


**Questions (user, 2026-12-18, 18:20).** Are the letters that "come back" and "push away" always a turn and a dilation? Does the law fix the
alphabet and its kinds? Can an algebra have more than one law?

**Answers.** *The kinds.* The sign of $K$ along a letter is the growth of its action on the alphabet, $e^{t\,\mathrm{ad}Q}$, and a matrix has three
behaviours: periodic (imaginary eigenvalues), polynomial (nilpotent), exponential (real eigenvalues). $K<0$: the orbits close, a turn in whatever space,
$J$ on the plane, or $A+C=\tfrac12(x^2+p^2)$ in degree two, the harmonic oscillator, which turns the phase plane. $K>0$: the orbits run off exponentially,
a dilation or a boost, $B=xp+\tfrac12$ which stretches $x$ and squeezes $p$, or $A-C=\tfrac12(x^2-p^2)$, a hyperbolic turn. $K=0$: polynomial orbits,
the shifts and more generally the shears, $A=\tfrac12x^2$ moving $p$ by an amount proportional to $x$. So the three kinds are turn, stretch and slide,
with the shear as the general slide. *The law and the alphabet.* The law gives the algebra of its symmetries (`from_law`), and the form of Killing of
that algebra the counts: the flat plane $(0,1,2)$, the sphere $(0,3,0)$, the half plane $(2,1,0)$, space $(0,3,3)$; the size and the composition of the
alphabet are decided by the law. *More than one law.* Yes. For a semisimple algebra the number of independent Casimirs is its rank: one for the turns
of space ($J^2$) and for degree two; two for $\mathfrak{so}(4)$; two for $\mathfrak{sl}(3)$, quadratic and cubic. For the others, the invariant polynomials
of the enveloping algebra: the plane has one, $p^2$; the motions of space, $e(3)$, two, $p^2$ and $\mathbf p\cdot\mathbf J$, the mass and the helicity; the
Poincaré algebra two, mass and spin, Wigner's labels of a particle; Heisenberg one, the central $1$. A representation is labelled by one value per law,
and the alphabet is fixed by the laws together; the plane is the case where one suffices. `invariants(degree)` finds them up to a degree, which is how
the ladder 6, 2, 1 of the SI was counted (two shifts: six invariants of degree $\le2$; with the turn: $1$ and $p^2$; with the dilation: $1$).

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

---

## 9. Brainstorm of 2026-12-20: the general law, its factorisation, and where the algebra is sourced

**The user's points.** (1) The example of Section 3, the sine, was not general enough, and it led us to think of the expansion of a solution in
harmonics, a combination of pure states, as a kind of mixed state; it is not, and the theory has to be worked out from a general case. (2) The general
law is a differential object with no source points, $L(p^n,\dots,p,1,s^n,\dots,s)\,F(s)=0$: at finite $n$ the holonomic functions, all that
engineering, physics and mathematics use, and in the limit $n\to\infty$ the rest. (3) Everything we do originates in the factorisation of $L$, which is
non-trivial because $p$ and $s$ do not commute, $ps=sp+1$, our basic bracket: $L$ lives in the Weyl algebra, and its elements originate in the Casimirs set
to a constant, $p_i^2-\omega^2=0$ for real factors, the rest coming from turning each factor into an exponential, Lie's way. The metric, the law with a
value, is sourced in the building block of the Weyl algebra, and the different algebras, from different Casimirs, must originate in the ways the general
operator can be decomposed; the mathematics of this exists and is to be found; it may give the master equation if there is one. Once the algebra is
closed, the document is updated before the class `Lattice`.

**Claude's answer.**

*The general law.* $L(s,p)F=0$ with polynomial coefficients is the definition of a *holonomic* (D-finite) function, one annihilated by a nonzero
element of the Weyl algebra: exponentials, polynomials, Bessel, Airy, the hypergeometric functions, the orthogonal polynomials. The class is closed under
sums, products, derivatives, integrals and algebraic substitutions (Stanley 1980, Zeilberger 1990; to be read), which is what makes it computable. The
law of a given $F$ is the generator of its annihilator ideal, the operator of least order. Prony's law is the sub-case of constant coefficients,
$L=\prod_i(p-\alpha_i)$, with the exponential polynomials for solutions; the Casimir $p^2$ with the value $-\omega^2$ is its simplest member. The
"$n\to\infty$ gives everything" holds as approximation (truncated series are holonomic), to be stated as such.

*The factorisation, and why non-commutativity is the whole story.* The Weyl algebra in one variable is a non-commutative Euclidean domain (Ore 1933,
to be read): division with remainder exists, and so do factorisations into first-order factors, but they are **not unique**, and the non-uniqueness is
parametrised by the solutions. On the simplest law:
$$p^2=\Big(p+\frac1{s+c}\Big)\Big(p-\frac1{s+c}\Big)\quad\text{for every }c,$$
since $(p+a)(p-a)=p^2-a'-a^2=p^2$ for $a=1/(s+c)$, and the right factor $p-F'/F$ kills the solution $F=s+c$ (checked symbolically). In general a right
factor $p-F'/F$ of $L$ is a solution $F$, the Riccati variable $F'/F$: **the factorisations of a law are its solution space**, and choosing a
factorisation is choosing a solution, a frame. With constant coefficients the factorisation is unique, the roots $\alpha_i$, which is why the sine
looked simple and misled. Loewy's decomposition is the uniqueness that survives, up to similarity of the factors.

*Where the algebra is sourced: two algebras of one law.* (a) The point symmetries: the transformations of $s$ (and of $F$ by a factor) that carry
solutions to solutions, Olver's Chapter 2, what `from_law` computes on the frame space: the frames, the game of pure states. (b) The differential
Galois group of the law (Picard–Vessiot theory: Kolchin; van der Put and Singer 2003; Kovacic 1986 for the second order; to be read): the group of
*linear* transformations of the solution space that preserve every algebraic relation among the solutions and their derivatives, determined by the law,
algorithmically at low order, and the meeting point with the factorisation: **a law factors over its field of coefficients if and only if its Galois
group leaves a subspace of solutions invariant**. For $p^2+\omega^2$ the group is a torus, $e^{\pm i\omega s}$ scaled by inverse phases, which is why it
looked like frames; for the Airy law $p^2-s$ it is $SL(2)$; in general a non-abelian group on an $n$-dimensional solution space. So a superposition of
solutions is a point of the solution space, moved by the Galois algebra of the law, not a mixture of concepts and not a frame: this is the general
object behind "several pure states together", and the law sources it. The chain: data $\to$ the coefficients of the law (Eq. 9, the weak field
equation) $\to$ its point symmetries (the letters, the frames) and its Galois group (the algebra of the superpositions). Picard–Vessiot is the master
equation in the weak sense, the law determining its group; whether one equation gives every law is the strong sense, still open.

*What to do.* Read before building: Ore 1933, van der Put–Singer (the first chapters), Kovacic 1986, Stanley 1980, Zeilberger 1990 (bib entries to
add, NOT READ). In the code, `PolynomialOperator` is the Weyl algebra already: right division with remainder, and the factorisation of a law through its
solutions, are the natural next pieces; `symmetries()` to be allowed a scalar part, so that it returns the full point-symmetry algebra of a linear law.
In the paper, at the rewrite of 3.2–3.4 in one dimension: the law in its general form $L(s,p)$ with its two algebras, the sine as the case where both
are abelian.

**Reading log (Claude, 12-20, after the user left).**
- *Singer, "Introduction to the Galois theory of linear differential equations" (LMS lectures, arXiv 0712.4124, 2007): READ in full* (two fetches). The three
  presentations of a law (scalar $L(y)=0$ with $L\in k[\partial]$, systems $Y'=AY$, differential modules; the cyclic vector theorem, every system a
  scalar equation); $k[\partial]$ with $\partial a=a'+a\partial$, left division with remainder (Lemma 1.2.7), left ideals principal; factorisation not unique
  with the example $\partial^2=(\partial+1/x)(\partial-1/x)$, the irreducible factors unique up to isomorphism (Jordan–Hölder). Picard–Vessiot: the
  Galois group a linear algebraic group on the solution space (Prop. 1.3.6), the Galois correspondence (Thm. 1.3.9), $\dim G$ the transcendence degree
  (1.3.21); **Prop. 1.3.28: monic right factors of $L$, submodules, and $G$-invariant subspaces of the solutions are in bijection**, the factor of a subspace
  $W$ being $L_W=\mathrm{wr}(Y,b_1,\dots,b_t)/\mathrm{wr}(b_1,\dots,b_t)$; invariant lines $\leftrightarrow$ $u=z'/z$ fixed by $G$ $\leftrightarrow$ $\partial-u$ a
  right factor (1.5.17). Examples: $y'=y$, $GL_1$; $y'=(\alpha/x)y$, $\mathbb Z/m$ or $\mathbb C^*$; Bessel and Airy, $SL_2$; Euler, a torus formally and
  triangular with the Stokes matrix. Schlesinger: the monodromy is Zariski-dense for regular singular points. Liouvillian solvability $\leftrightarrow$
  $G^0$ solvable (Kolchin); Lie–Kolchin. **Inverse problem (Thm. 1.6.12): every linear algebraic group is a Galois group over $\mathbb C(x)$, with the
  law written from its Lie algebra, $Y'=(\sum_iA_i/(x-\alpha_i)+A_\infty)Y$, $A_i\in\mathcal G$**: the law as a connection with values in the algebra, the
  group its holonomy. **Families (1.7.20–22): the parameterised Galois group is constant iff the family is completely integrable (isomonodromic)**; for
  second order, $SL_2$, or solvable, or isomonodromic. Singer's Thm. 1.5.22: not solvable by lower-order equations iff the Lie algebra of $G$ is simple
  without small faithful representations.
- *Kovacic 1986 (J. Symbolic Computation 2, 3–43; scan at CCNY): READ IN PART* (the theorem and the structure). $y''=ry$, $r\in\mathbb C(x)$; $G\subset SL_2$
  in exactly one of four cases: triangular (a solution $e^{\int\omega}$, $\omega$ rational), the normaliser of the diagonal group (dihedral; $\omega$ of
  degree 2), finite (tetrahedral, octahedral, icosahedral; $\omega$ of degree 4, 6, 12; all solutions algebraic), $SL_2$ (no Liouvillian solution). Necessary
  conditions from the orders of the poles of $r$; the algorithm through the Riccati variable $\omega=y'/y$, $\omega'+\omega^2=r$, exponents at the poles, a
  polynomial $P$ by a recurrence. Airy $y''=xy$ the example of the last case; Bessel in case 1 iff the order is half an odd integer.
- *Zeilberger 1990 (JCAM 32, 321–368; the TeX source on his page): READ IN PART* (Sections 2–5). Holonomic: the module $A_n/I_f$ of least dimension $n$
  (Bernstein's inequality); in one variable holonomic = D-finite = P-finite (Stanley's name); closure under sum, product, derivative, integral,
  evaluation, convolution (Props. 3.1–3.5); the elimination by non-commutative Sylvester (monomial multiples, $Nn=(n+1)N$); creative telescoping.
- *Ore 1933, Stanley 1980 and van der Put–Singer 2003 were sourced by the user on 12-22 and read then; the reading of Kovacic 1986 and Zeilberger 1990 was
  completed on 12-22.* Statuses in `references.bib`; the results in `algebra.md` §12 (the ring of the law and Ore's similarity, §12.1; where the algebra of the
  law is sourced, Prop. 1.31 / Remark 1.33(2) and the Mitschi–Singer law written from the letters, Thm. 11.30, §12.2; the algorithms, §12.3; the holonomic
  class and the point that the sech$^2$ records are not D-finite in $s$ but rational in $\tanh\kappa s$, §12.4).
