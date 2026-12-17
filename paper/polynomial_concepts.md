# Is a polynomial in $x$ and $p$ enough for a concept?

Notes with examples, 2026-12-09. To read while the classes are built; the class `Concept` rests on §1.

Every example is checked by `theory_figures/check_polynomial_concepts.py` (results in `check_polynomial_concepts_results.txt`);
those of §8b and §8c, added on 2026-12-10, by `theory_figures/check_grammar_maps.py` (results in `check_grammar_maps_results.txt`);
those of §8d, added the same day, by `theory_figures/check_record_as_table.py` (results in `check_record_as_table_results.txt`).
The general statements are standard results quoted from memory, with the names under which they are known.
**None is to enter the paper before it is checked on a source.**

**The three roles (added 2026-12-12; `docs/theory/generators_and_laws.md`).** A polynomial in $x$ and $p$ plays one of three roles, and this
note, written before the roles were named, mixes them: the **generator** $Q_{\rm op}$, a vector field (degree one in $p$) whose exponential moves
a function as a whole; the **law** $Q_{\rm law}$, a polynomial in the generators set to a value, which moves nothing and whose kernel is a family
(Prony's minimal polynomial, the Casimir with its value); and, outside the pair, the **operator of the game**, of degree two in $p$ ($Dp^2+\ell$,
the blur), which generates a flow that is not a motion. The **concept is the generator with its law**, $Q_{\rm op}$ and $Q_{\rm law}$; the matrix
of a generator on a finite family is its **implementation** $Q_{\rm mat}$, what symmetry discovery and a trained network keep. Each section below
now opens with the role it is about.

**The question (user).** We keep a concept in memory as a differential form, and make matrices only when an implementation is needed.
For images the unitary and the invertible concepts are known to be polynomials in the coordinate and the derivative. Is that enough in general?
Can a polynomial hold what a body of data has in common, compactly? Of which form: $p^2+L(q)$ as in quantum mechanics, or a general function of $p$?
What of a face, which may ask for a nonlinear change of coordinates? What of text?

**The short answer.** A polynomial is always *enough*; the questions that matter are whether it is *short*, in *which variables*, and of *which degree*.
Seven statements follow, each with an example. Text stays open, with one test proposed (§7).

| | statement | what it means for the code |
|---|---|---|
| §1 | the algebra of $x$ and $p$ is exact on a table of coefficients | `Concept` is that table |
| §2 | every matrix is a polynomial in the coordinate and the shift | "enough" is automatic; "short" is the question |
| §3 | one concept on $L$ channels is a polynomial in $p$ of degree at most $L$ | the kinds of concept are kinds of roots |
| §4 | several concepts: commutators, and invariants that can be of degree above two | `Concept` general in degree |
| §5 | a concept is a plain shift in its own coordinate | the map to the pixels lives in `Implementation`, free in form |
| §6 | degree two closes under the commutator, degree three does not | exact up to two; the packet beyond |
| §7 | the step of the walk is $p^2$ or a function of $p$ that is no polynomial | `Density` of the step, general |
| §8 | text: the size of the algebra of the words | a test |
| §8a | the algebra of a set of concepts is its grammar | the class `Algebra`; small languages G1 to G8 |
| §8b | the grammar of the motions was told, and hidden in the implementation | `Algebra` serves vision too, from the second step of the game |
| §8c | the algebra says what of a translation is fixed, and what is free | small languages G9 to G12 |
| §8d | a record can leave the grid of the pixels: a representation of the algebra, and a table of moments with the index of a concept | `Implementation` chooses the representation; to discuss when it is reached |

---

## 1. Notation, and the rule on which the class `Concept` rests

$p=d/dx$, with no factor $i$, so that $[p,x]=px-xp=1$ and $e^{sp}f(x)=f(x+s)$.

An operator built from $x$ and $p$ is written with every $x$ to the left of every $p$,
$$A=\sum_{a,b}c_{ab}\,x^ap^b ,$$
and kept as the table of the $c_{ab}$. The sum of two operators is the sum of the tables. The product needs one rule, which moves a power of $p$ through a power of $x$
(the rule of Leibniz for the derivative of a product):
$$p^b\,x^c=\sum_{k=0}^{\min(b,c)}\binom bk\frac{c!}{(c-k)!}\;x^{c-k}\,p^{b-k}.$$
With it the product of two tables is a table, and the commutator $[A,B]=AB-BA$ is exact: no grid, no matrix, no rounding. In several coordinates the rule holds for each coordinate
on its own. For colour, a table is multiplied by a small matrix on the channels.

**Examples** (from the table, and the last one also by acting on a function $f$):
$[p,x]=1$; $\;[p^2,x^2]=4xp+2$; $\;[p^3,x^3]=9x^2p^2+18xp+6$.

**The concepts of the plane as tables.** Shift along $x$: $p_x$. Turn: $J=x\,p_y-y\,p_x$. Dilation: $x\,p_x+y\,p_y$. Shears: $x\,p_y$, $y\,p_x$. Blur: $p_x^2+p_y^2$.
The sine of Eq. 6: $p^2+\omega^2$.

---

## 2. A polynomial is always enough: the coordinate and the shift generate every matrix

*Role: implementations, $Q_{\rm mat}$: every matrix is a polynomial in $x$ and $p$, which says nothing yet of which polynomials are short.*

On a ring of $N$ points take the coordinate $X=\mathrm{diag}(0,1,\dots,N-1)$ and the shift $T$ by one point, which is $e^{p}$ on the ring. The $N^2$ products $X^aT^b$, $a,b=0,\dots,N-1$,
are linearly independent, and so are the products of the "clock" $\mathrm{diag}(1,\omega,\omega^2,\dots)$, $\omega=e^{2\pi i/N}$, with the shift (the clock and shift matrices of Sylvester and Weyl).

*Checked:* for $N=5$ the 25 products have rank 25, in both forms.

**Meaning.** Every $N\times N$ matrix, that is every implementation, is a polynomial in the coordinate and the shift, with $N^2$ coefficients. Nothing is lost by writing operators
as polynomials, and nothing is gained either: a matrix written so is still $N^2$ numbers. **A concept is an operator whose polynomial is short.** The turn of a picture of
$100\times100$ pixels is a matrix of $10^8$ entries and the table $x\,p_y-y\,p_x$ of two.

---

## 3. One concept, a finite number of channels: a polynomial in $p$, of degree at most the number of channels

*Role: the law, $Q_{\rm law}=m(Q_{\rm op})$, the minimal polynomial of an implementation $R$ taken in the generator $p=d/ds$; its roots are the spectrum.*

Let a response of $L$ channels move along the frame by one generator, $F(s)=e^{sR}F(0)$ (Eq. 7 of the paper), with $R$ an $L\times L$ matrix. Let
$m(\lambda)=\lambda^n+c_{n-1}\lambda^{n-1}+\dots+c_0$ be the minimal polynomial of $R$: the polynomial of least degree with $m(R)=0$; $n\le L$ (theorem of Cayley and Hamilton). Then
$$m(p)\,F(s)=m(R)\,e^{sR}F(0)=0,\qquad p=\frac d{ds}.$$
Each channel obeys the same differential equation with constant coefficients, and its solutions are the orbits. A change of basis of the channels, $R\to ARA^{-1}$, leaves $m$ as it is.
**The left side of Eq. 6 is the minimal polynomial; what it holds, its roots, is the same in every implementation.**

**Example: the sine.** On the channels $(F,F')$, $R=\begin{pmatrix}0&1\\-\omega^2&0\end{pmatrix}$, and $m=\lambda^2+\omega^2$: the concept $p^2+\omega^2$. On two values a step $h$ apart,
$(F(s),F(s+h))$, the generator is another matrix; for $\omega=1.3$, $h=0.2$ it is $\begin{pmatrix}-4.887&5.057\\-5.057&4.887\end{pmatrix}$, and its polynomial is again
$\lambda^2+1.69$.

**Example: the concept from a few values (the method of Prony).** For the shift by $h$, $T=e^{hp}$, the same function obeys $T^2-2\cos(\omega h)\,T+1=0$, that is
$F(s+2h)+F(s)=2\cos(\omega h)F(s+h)$. Three values, $1.62224$, $1.24068$, $0.77572$, give $\cos(\omega h)=0.966390$ and $\omega=1.300000$. A concept of two channels is found from
three values, whatever the amplitude and the phase.

**The kinds of concept are kinds of roots.** In another basis the matrix changes and the roots stay:

| | generator on two channels | polynomial | roots | orbit |
|---|---|---|---|---|
| unitary (a turn) | $\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ | $p^2+1$ | $\pm i$ | $\cos s$, $\sin s$: it comes back |
| invertible (a squeeze) | $\begin{pmatrix}0&1\\1&0\end{pmatrix}$ | $p^2-1$ | $\pm1$ | $e^{s}$, $e^{-s}$: it can be undone, and does not come back |
| invertible (a shear) | $\begin{pmatrix}0&1\\0&0\end{pmatrix}$ | $p^2$ | $0,0$ | $1$, $s$ |
| selection | $P=\begin{pmatrix}1&0\\0&0\end{pmatrix}$ | $P^2-P$ | $0,1$ | none: $P$ keeps or drops |

A selection is no flow; it is still an operator that obeys a polynomial, $P^2=P$, and its roots say what it is.

**Beyond a finite number of channels** the polynomial becomes the spectrum of the generator: the set of $\lambda$ at which the data live. A polynomial is a spectrum of a finite
number of points.

---

## 4. Several concepts: how they commute, and invariants that need not be quadratic

*Role: generators, $Q_{\rm op}$, for the constants of structure; laws, $Q_{\rm law}$, for the invariants and their values.*

Two things are the same in every implementation of a set of concepts: **the constants of structure**, $[Q_k,Q_l]=f_{kl}{}^mQ_m$, and **the values of the invariants**, the polynomials
in the generators that commute with all of them (the invariants of Casimir). The first say which group it is, the second which of its representations the data are.

**Example: the motions of the plane.** $[J,p_x]=-p_y$, $[J,p_y]=p_x$, $[p_x,p_y]=0$ (checked on a general function). The invariant is $p_x^2+p_y^2$: it commutes with the three.
A set of records carried into each other by the motions of the plane therefore obeys $(p_x^2+p_y^2+k^2)F=0$ for some $k^2$. **The form of quantum mechanics, $p^2$ plus a number,
is here the invariant of the group**; the generators themselves are of the first degree.

**Example: an invariant of degree three.** The group $su(3)$ has two invariants, of degrees two and three. On its two smallest representations, $3$ and $\bar3$, the invariant
of degree two has the same value, $1.3333$, and the invariant of degree three has $+1.1111$ and $-1.1111$. A learner that keeps only quadratic forms cannot tell the two apart.
In general the degrees are fixed by the group: $2,3,\dots,n$ for $su(n)$; $2$ alone for the turns of space.

**Example: no invariant at all.** The shifts and the dilations of a line, $P=p$ and $D=xp$, with $[D,P]=-P$. No polynomial in $D$ and $P$ commutes with both, apart from
numbers. The concept is then all in the constants of structure. For some groups with dilations the invariants exist and are ratios of polynomials.

**So:** polynomial yes, for the compact groups, which are our unitary concepts; quadratic not always; and for the invertible concepts the commutators carry what the invariants do not.

---

## 5. Which variables: a concept is a plain shift in its own coordinate

*Role: generators, $Q_{\rm op}$.*

A single reversible concept of the first degree, $Q=v(x)\cdot\partial_x$, becomes $p_s=\partial/\partial s$ in the coordinate $s$ that grows at unit rate along its flow, $v\cdot\partial_xs=1$
(the theorem that straightens a vector field; the canonical coordinates of Lie). That coordinate is the frame of the paper, and $e^{sp}$ is Eq. 6.

**Examples.**
- The turn in polar coordinates: $x\,p_y-y\,p_x=\partial_\theta$ (checked on a function). A turn is a shift of the angle.
- The dilation: $x\,p_x+y\,p_y=r\,\partial_r=\partial_u$ with $u=\ln r$. In the coordinates $(\ln r,\theta)$ the turn and the dilation are two shifts, and they commute.
- $Q=x^2p$ on a line: $s=-1/x$, and $e^{aQ}f(x)=f\big(x/(1-ax)\big)$ (checked): a concept of degree two in $x$ is a shift of $-1/x$.

**Meaning for the question of the face.** In its own coordinate every such concept is the same polynomial, $p$. What differs from one concept to another, and can be far from a
polynomial, is **the map from the frame to the pixels**: the field $v(x)$. For the motions of the plane it is of degree one in $x$; for a face it is a field to be learned.
Several concepts cannot all be straightened at once when they do not commute, and that is what §4 keeps.

**For the code:** two objects. `Concept`: the polynomial in the variables of the frame, with the exact algebra. In `Implementation`: the field on the lattice that carries it,
of low degree first, free in form later. The support of a part of a scene (the user's "parts") is of the same kind: a function of the coordinate alone, which multiplies.

---

## 6. Degree: two closes, three does not

*Role: generators, $Q_{\rm op}$, of degree one in $p$ close as vector fields; the degree-two chain $x^2,p^2,xp$ closes too but its elements are not motions of points.*

The commutator of a polynomial of degree $m$ with one of degree $n$ has degree at most $m+n-2$.

- **Degree up to two closes.** $1$, $x$, $p$, $x^2$, $xp$, $p^2$ commute into each other: $[p^2,x^2]=4xp+2$, $[p^2,xp]=2p^2$, $[x^2,xp]=-2x^2$. An evidence operator
  $Dp^2+\ell(s)$ with $\ell$ quadratic stays in this algebra of six; a Gaussian stays Gaussian; the game is the filter of Kalman. This is the solved case.
- **Degree three does not.** $[p^2,x^3]=6x^2p+6x$; $[x^3,[p^2,x^3]]=-18x^4$; going on by turns with $p^2$ and $x^3$ the degrees are $3,4,4,5,\dots$ with no end.
  A potential beyond the quadratic generates an algebra without end, which has to be cut: the place of the packet of Eqs. 19 to 21.

---

## 7. A function of $p$ that is no polynomial: the step of the walk

*Role: the operator of the game, in the coordinates of the frame; neither a generator of a motion nor a law.*

The step of the frame enters the evidence operator as $e^{K(p)}$, where $K$ is fixed by the density of the step: $e^{K(p)}=\int d\xi\,p_\xi(\xi)\,e^{-\xi p}$.

- A Gaussian step gives $K=Dp^2$ (with a drift, plus a term in $p$).
- **No other polynomial is allowed.** If $K$ is a polynomial, its degree is at most two (theorem of Marcinkiewicz; for the equation of the density, the theorem of Pawula).
  *Checked:* $K=p^2-\tfrac12p^4$ gives a "density" of the step with negative values, $-0.0067$ against a largest value of $0.2366$.
- A step that jumps gives a function of $p$ with all its powers: jumps of one unit at rate 2 give $K=2(\cosh p-1)$, and a proper density
  (*checked* with a little diffusion added, $0.05\,p^2$, so that the density is smooth: no negative value).

**So for the step:** either $p^2$, or a function of $p$ that is not a polynomial. The closure of Eq. 23, "with nothing assumed of the form of the two densities", already asks for the
second. A walk that restarts from a selected earlier record (`equation_check.md` §35.4) is of this kind.

**For the concepts that carry a record**, which are not densities, there is no such limit: the second operator of the pair of Lax for KdV (Eq. 17) is of degree three in $p$.

**And in the coordinate:** our model of text has $X_w=Dp^2+\ell_w(s)$ with $\ell_w$ a logarithm of a sum of exponentials. The general form to provide for is then
**a polynomial in $p$ whose coefficients are functions of the coordinate**, kept in a chosen basis; monomials first.

---

## 8. Text: what can be said, and a test

*Role: implementations, $Q_{\rm mat}$, one matrix per word; the test asks whether a small algebra of generators $Q_{\rm op}$ is behind them.*

**If text is learned as one matrix for each word** (the operators of Jaeger, or the matrices of a trained network), an implementation is fixed up to a common change of basis,
$R_w\to AR_wA^{-1}$. What every implementation shares is then the set of the traces of the products of the matrices along words, $\mathrm{tr}(R_{w_1}R_{w_2}\cdots)$
(theorem of Procesi on the invariants of several matrices). *Example:* for two $2\times2$ matrices every such trace is a polynomial in five of them, those of $A$, $B$, $A^2$, $B^2$, $AB$;
$\mathrm{tr}(ABAB)=0.352029$ directly, from the five, and after a change of basis.

In general there are as many such numbers as strings: no concept, only the list of what was seen. **They reduce to a few when the matrices close under the commutator on a small
algebra.** Hence a test with a number for an answer:

> **The dimension of the algebra that the operators of the words generate under the commutator.**

*Three cases, computed:*
- Our model of text near one maximum of the potential, $X_w=Dp^2-\tfrac12cs^2+u_ws$, three words: dimension $3,4,4,4,4$ after one to five rounds of commutators. **Four, whatever the
  number of words**: one $X$, with $s$, $p$ and $1$. The words are one concept and a vector each.
- The same with a term $-s^3/10$ in the potential: $3,4,5,6,7$, growing by one at each round.
- Two random $6\times6$ matrices: $3,5,8,14,23,36,36$: the whole space. Implementations only.

**Where real text stands between the first case and the third is not known.** The test can be run on the matrices of a small trained model, or on operators fitted to text.
It is also a test of our Section 3.6: there the words read a frame of a few coordinates, and the algebra should be small.

---

## 8a. The algebra as a grammar (user, 2026-12-09, 19:23)

**The user's point.** The algebra of §8 is what is called a grammar: the rules that make text compact, and the way it is taught. A learner of matrices is the baby: no rules, and
a great amount of data. An adult learns the rules, from examples and with a teacher. To have a concept is also to have its algebra, and this must be in the code.

**Claude's reaction: it makes sense, and it can be made exact in three parts.**
1. *Relations: which strings mean the same.* The rule of §1, which moves every $p$ to the right of every $x$, turns any string of $x$ and $p$ into one standard form.
   A commutator $[Q_k,Q_l]=f_{kl}{}^mQ_m$ is a rule of the same kind for the letters $Q$: it says what a change of order costs. With such rules every string of the letters has a
   standard form, the ordered products (theorem of Poincaré, Birkhoff and Witt), and two sentences mean the same when their standard forms are equal. A finite table of constants
   then holds an infinite set of strings. This is the sense in which an algebra is a grammar. It is the linear orthography of Section 3, with its rules of rewriting.
2. *Types: which strings mean anything.* A grammar also says which strings are allowed. In an algebra this is a product that vanishes: two different selections, $P_aP_b=0$;
   a step that leaves the representation. The types of Lambek and the selection rules of physics are this part.
3. *Told or found.* The constants can be found from the records (the baby: what the two orders of two concepts leave, measured) or told (the teacher: a rule given). A rule told
   saves a concept learned: from the turn, one shift and $[J,p_x]=-p_y$, the other shift follows. In the count of Section 2 a rule is a fixed point that holds for every string.

**To keep in view.** The grammar of a language also has trees, and the earlier reading has an algebra for them (Marcolli and co-authors: the insertion of trees; `equation_check.md`
§32). Whether the operators of real words close on a small algebra is the test of §8. Harris (transformations named by what they keep) and Lambek (types that cancel) are the
linguists nearest to this view (`literature_text.md` §1).

**Controlled examples, to build with the class `Algebra`** (each a small language whose grammar is known):

| | letters | grammar | what it shows |
|---|---|---|---|
| G1 | $p_x$, $p_y$ | everything commutes | a bag of words: the counts are the meaning |
| G2 | $x$, $p$, $1$ | $[p,x]=1$ | order matters by a number only: $e^{ap}e^{bx}=e^{bx}e^{ap}e^{ab}$, and the series stops |
| G3 | $p_x$, $p_y$, $J$ | the motions of the plane | a sentence of moves reduced to "one turn, one shift"; equal meaning is equal standard form, checked against the product of the matrices |
| G4 | $1$, $x$, $p$, $x^2$, $xp$, $p^2$ | degree two | our model of text near a maximum: dimension four for any number of words |
| G5 | $p^2$, $x^3$ | none that is finite | the algebra grows: where to cut |
| G6 | selections $P_a$; the steps up and down of a ladder of three states | products that vanish | types: the strings that mean nothing |
| G7 | the matrices of G3 in two implementations | the constants found from the matrices | the same grammar from different matrices |
| G8 | $J$, $p_x$ and the rule $[J,p_x]=-p_y$ | $p_y$ from the rule | a rule told saves a concept |

---

## 8b. Why the motions of the plane did not ask for a grammar, and text does (user, 2026-12-10)

**The user's question.** To learn an implementation, numbers are enough. To learn the concept, its algebra is part of what is learned. For shifts and turns we never
had to state an algebra; with text we do. What is the difference between the two? We have to build on the answer.

**Claude's reaction: the grammar of the motions was there. It was told to us, and it was hidden in what we took as given.** Six reasons follow; the first two are the main ones.
Numbers from `check_grammar_maps.py`, part A.

1. *It was told.* The chart $(s_y,s_x,\theta)$, the function that turns a picture and the rule of §1 are the grammar of the plane and of the derivative. We had them from
   geometry and calculus, as an adult has a rule from a teacher. In the game they are in the stage called "given". A motion also moves the points of the lattice, so the
   product of two motions can be seen; the operator of a word moves no point.
2. *An implementation carries its grammar without stating it.* Multiply the matrices and the right product comes. From the three matrices of the plane on the points
   $(x,y,1)$ the constants come out by multiplication, $[J,p_x]=-p_y$, $[J,p_y]=p_x$, $[p_x,p_y]=0$, and the same constants come from a second implementation (on the functions
   $1,x,y$). A learner of matrices has a grammar: it is inside its numbers, other numbers in each implementation, and it cannot be stated or passed on. A learner of concepts
   holds the table of constants itself. **The grammar has to be stated at the moment the concept is kept in its abstract form.** An operator in abstract form is defined by
   its relations and by nothing else: $p$ means nothing without $[p,x]=1$. This is the user's opening remark, and it is the distinction of Section 3.1 one level up:
   the concept is an element of an algebra, the implementation is its image in matrices.
3. *One concept has no grammar.* A letter commutes with itself. The sine of Eq. 6 is a language of one letter; two shifts are G1, where everything commutes. The first rule
   appears with two concepts that do not commute.
4. *Small steps hide the order.* The stream of the senses moves by small steps. For two steps of size $\varepsilon$, what the order changes is a share $0.577\,\varepsilon$ of
   what the step does: the order is of second order in the step. In the game, a turn of one step of the grid ($1.5°$) and a shift of one pixel, taken in the two orders,
   differ by 0.026 pixel. Over the whole range of the grid ($12°$, 8 pixels) they differ by 1.67 pixels; for a quarter turn and 8 pixels, by 11.3 pixels. A learner that
   follows a continuous stream needs the generators and little more. A word is not a small step: there is no $\varepsilon$ in a text.
   *A remark on the game:* its walk adds the steps in the chart. With the same $D$ for the two shifts this is the composition of the plane exactly; with different $D$
   ($2$ and $1$) it is so to first order in the step (the two differ by 0.20 in $D$ at $12°$).
5. *What can be visited needs no rule.* The grid of the first step has $17^3=4913$ frames, and a stream visits them. The strings of five words out of fifty are
   $3.1\times10^{8}$; out of a thousand, $10^{15}$. Where everything can be visited, what was seen and an interpolation are enough (Eq. 11). Rules are needed where it cannot.
6. *A motion has an inverse.* Every string of motions is a motion. Nothing is forbidden, and the grammar of the motions has relations and no types. Text has selections,
   and products that vanish (G6).

**What follows for the work.**
- The difference is less between vision and text than between *given and learned*, and between *implementation and concept*. Text met it first because nobody can give us
  the generators of the words.
- Vision meets it at the points already named in the plan: the learning of $R$ as a concept (the second step of the game), the parts (several held records, with selections
  that do not commute), and moves that are not small (the turns of space).
- So the class `Algebra` serves both. A test in vision is at hand: the learner finds the table of G3 from records, from what the two orders of a small turn and a small
  shift leave. It is G7, measured on pictures.
- Poincaré's account of how the geometry of space is learned, as the group of the movements that undo a change of what is seen, is the same idea for the baby
  (*Science and Hypothesis*, 1902; from memory, to check).

---

## 8c. One grammar, several languages (user, 2026-12-10)

**The user's point.** Mathematics is one, though made by people of different languages. Languages are many. Mathematics unifies; a language expresses. If the algebra gives
the rules of writing, it should let us map one language on another, as one observable is written in two systems of coordinates. This is an assumption for now.
Does the foundation of algebra allow it?

**Claude's reaction: yes, and algebra says exactly how far.** It separates four things in which two languages can differ, and has a meaning of "the same" for each.
Numbers from `check_grammar_maps.py`, part B.

| what differs | "the same" means | the map between the two | what the algebra fixes of it | example |
|---|---|---|---|---|
| the order in which the words are written | one element, two standard forms | computed from the rules | all of it | G9 |
| the alphabet: which letters are the basic ones | one table of constants carried into the other | a change of basis of the letters | all but the symmetries of the grammar | G10 |
| the implementation: the matrices | $S\,A_k=B_k\,S$ for every letter | a change of basis of the states, $S$ | all but one number, when the implementation cannot be split (lemma of Schur) | G11 |
| the grammar itself | there is no one-to-one map | a map that keeps the rules and loses letters | which letters are lost together | G12 |

**The order (G9).** Language X writes every $x$ to the left, language P every $p$ to the left, as a language puts the verb before or after its object. The concept is one and the
sentence differs:

| concept | in X | in P |
|---|---|---|
| $x\,p$ | $xp$ | $px-1$ |
| $x^2p^2$ | $x^2p^2$ | $p^2x^2-4px+2$ |
| $(xp)(xp)$ | $x^2p^2+xp$ | $p^2x^2-3px+1$ |
| $p^2+x^2$ | $x^2+p^2$ | $x^2+p^2$ |
| $[p^3,x^3]$ | $9x^2p^2+18xp+6$ | $9p^2x^2-18px+6$ |

The translation is computed from $[p,x]=1$ alone, $x^ap^b=\sum_k(-1)^k\binom ak\binom bk\,k!\;p^{b-k}x^{a-k}$, there and back with no loss; each pair is the same operator on a function.
Nothing is learned beyond the one rule.

**The alphabet (G10).** A second language has three letters that are an unknown mixture $M$ of $J$, $p_x$, $p_y$. The learner has the two tables of constants and nothing else.

*(a) What does not depend on the alphabet is computed before any dictionary.* Three such numbers: the signs of the form of Killing, $K_{ab}=f_{ac}{}^df_{bd}{}^c$; the number of
independent commutators; the number of free parameters that the grammar leaves to a dictionary.

| grammar of three letters | signs of Killing $(+,-,0)$ | commutators | freedom |
|---|---|---|---|
| G2: $x$, $p$, $1$ | $(0,0,3)$ | 1 | 6 |
| G3: $J$, $p_x$, $p_y$ | $(0,1,2)$ | 2 | 4 |
| G3 in the second alphabet | $(0,1,2)$ | 2 | 4 |
| the turns of space | $(0,3,0)$ | 3 | 3 |
| degree two: $x^2/2$, $xp+\tfrac12$, $p^2/2$ | $(2,1,0)$ | 3 | 3 |

Four languages of three letters, and no two of them translate one-to-one: the numbers say it before one tries. The two alphabets of G3 agree.

*(b) A dictionary is found from the two tables alone.* It carries one table into the other to $10^{-14}$. Three searches gave three different dictionaries, all exact.

*(c) What they share, and what is free.* All of them agree on how much of the turn each new letter holds. What is free is what the grammar of the plane does not know:
the direction of the axes, the unit of length, the centre of the turn (four numbers in all), and left from right. Each of these changes of letters leaves the table
of G3 as it is (0 to rounding); a shear of the shifts does not (0.5).

*(d) Telling fixes the rest.* With two words of the second language told, the third follows from its rule, to $10^{-16}$. This is G8 between two languages.

**The implementation (G11).** The user's picture, one observable in two systems of coordinates, is this level.
- The turns of space on vectors, and the same in another basis: exactly one map $S$, and it is the change of basis up to a number.
- For $x$ and $p$ the statement is the strongest there is: the rule $[p,x]=1$, in the form of Weyl, has one implementation that cannot be split, up to a change of basis
  (theorem of Stone and von Neumann; from memory). The pictures of position and of momentum are two languages of it.
- The same grammar is not enough for a translation. The turns of space on vectors, and on a spin one half with a scalar: the same constants, and no map. A number says so
  before one tries: the invariant of degree two is $2$ on the first, and $3/4$ and $0$ on the second.
- The motions of the plane on the points $(x,y,1)$ and on the functions $1,x,y$: the same constants, the same size, and one map, of rank one. It keeps one number of three.
  The two are partners (a function is evaluated on a point), not translations of each other.

**The grammar (G12).** When the grammars differ, a map can keep the rules only by losing letters, and letters are lost together.
- G3: the two shifts are lost together and the turn is kept; if the turn is lost, all is lost.
- The turns of space, and degree two: nothing can be lost. A translation is exact or empty.
- G2: the letter $1$ can be lost alone, and what is left is G1, where $x$ and $p$ commute. To forget the order, the bag of words, is a translation that keeps the rules.

**What the algebra cannot fix, and what does.** The grammar leaves a dictionary free within its own symmetries. They are fixed by words told (a teacher), or by the records,
when the two languages describe the same frame. In our model of text (Section 3.6, the harmonic case, a frame of two coordinates, six words): a second language has other
vectors, $u'_w=A^{-T}u_w$, on a frame $s'=As$. With the walk and the potential carried along, Eq. 26 gives the same number for a text, $3.7469177876$ in both; with the vectors
changed alone it gives $6.5629621414$. The text alone leaves free the maps $A$ that keep $D$ and $c$: any rotation when they are the same in every direction
($4.0705749812$ before and after a rotation of 0.7 rad). The records, which the frame moves, fix what is left. This is the place of the grounding of Section 3.6 in a
translation.

**The assumption, and a form of it that fits our model.**
- *Strong form: every language has the same grammar, and translation is one-to-one.* In linguistics this is the hypothesis of a universal grammar (Chomsky), and it is
  disputed (Evans and Levinson 2009; both from memory). The measurements nearest to it are on implementations, not on grammars: the vectors of the words of two languages
  are close to a linear map of each other, found with five thousand words told (Mikolov et al. 2013) or with none (Conneau et al. 2018); and the assumption that the two
  spaces have nearly the same shape "is not true in general" (Søgaard et al. 2018): by their abstract the map found with no word told does much worse for languages
  rich in morphology and for corpora of different domains. None of the four is read yet; these lines rest on abstracts.
- *Weaker form, which is the one our Section 3.6 implies:* what is common is the frame, the world and the senses, with its algebra. A language is one reading of it, with its
  own letters, its own order, and its own cuts (which selections have a name). A translation goes through the frame. It is exact where the two languages cut alike and it
  loses letters elsewhere (G12).
- *Mathematics* is then the case in which every rule is stated and told: two writings of one structure are the same by a proof, which is why it is one across languages.
- *The nearest earlier work* (not ours to claim): Montague (1970) has syntax and meaning as two algebras and the reading as a map that keeps their operations; Coecke,
  Sadrzadeh and Clark (2010; `literature_text.md` 2.4) send a grammar of types to vector spaces. In both the algebra is given by the linguist. What our setting adds is
  operators on a frame of the records, constants that can be measured, and invariants that say what can be translated.
- *A test with a number for an answer:* fit the operators of the words in two languages, compute the invariants of (a) for each, and compare. The same can be done first on
  the small languages below.

**Controlled examples added to those of §8a:**

| | letters | grammar | what it shows |
|---|---|---|---|
| G9 | $x$, $p$ written in two orders | $[p,x]=1$ | one concept, two sentences; the translation from the rule alone |
| G10 | G3 in two alphabets | the same constants up to a change of letters | invariants before the dictionary; a dictionary up to the symmetries; two words told give the third |
| G11 | one grammar in two implementations | $SA_k=B_kS$ | one map, no map, or a map that loses |
| G12 | G2 to G1; G3 to the turn alone | letters lost together | what a translation that keeps the rules can lose |
| G13 | the Laplacian of the plane, of the sphere, of the half plane, of space; Helmholtz; a law without symmetry | the letters from the law: the symmetries of a given law, Killing's equation (added 2026-12-17, `algebra.md` §11) | the law first, then the letters: $e(2)$, $so(3)$, $sl(2,\mathbb R)$, $e(3)$ derived, not assumed; the conformal fields with a polynomial multiplier |

G9, G10, G12 and G13 need `Concept` and `Algebra` only. G11 waits for `Implementation`.

**In the paper (applied on 2026-12-10, 10:09, by the user's decision: the weak form, with the word algebra).** Two paragraphs close Section 3.1, lines 225 to 254 of the PDF
of that day. The first: the constants $f$ of $[R^k,R^l]=f^{kl}{}_mR^m$ are the algebra of the concepts; an implementation carries it in its numbers; a concept kept as an
operator keeps it as a part of what is learned; a relation is found from the records or told. The second: what the algebra fixes of the map between two languages, and
the working assumption for text (the concepts of the records with their algebra are common; a language is one reading of them and its grammar is the algebra in that
reading; mathematics is the reading in which every relation is stated), with its test. The checks are in the SI, S4, paragraph "The algebra of the concepts".
Cited: Hall (2000, arXiv:math-ph/0005032; read in part on 12-10: structure constants, the formula of Baker, Campbell and Hausdorff, the lemma of Schur), Chen (1957), Harnad (1990).
The sentence on mathematics is the user's idea in my words: to keep, change or cut at his reading.

**To read (found by a search on 12-10; none read):**
- R. Montague, "Universal grammar", Theoria 36, 373 (1970). Account: https://plato.stanford.edu/entries/montague-semantics/
- T. Mikolov, Q. Le, I. Sutskever, "Exploiting similarities among languages for machine translation" (2013), arXiv:1309.4168 (number from memory).
- A. Conneau, G. Lample, M. Ranzato, L. Denoyer, H. Jégou, "Word translation without parallel data", ICLR 2018. https://arxiv.org/abs/1710.04087
- A. Søgaard, S. Ruder, I. Vulić, "On the limitations of unsupervised bilingual dictionary induction", ACL 2018. https://arxiv.org/abs/1805.03620

---

## 8d. Can the game leave the grid of the pixels? (user, 2026-12-10, 10:20)

**The user's question.** In Section 2 the equation of the fixed points on a grid did not scale, and the grid was removed: the work is done in the space of the records. Here
the concepts are abstract and are projected on a grid at the end. Can it go the other way: from data on a grid to an abstract representation that lives in the same space as
the polynomial and the algebra of the concept, with all the work done there and only the predictions projected back on the grid?

**Claude's reaction: yes for the motions, with a cut that takes the place of the grid; the selections stay on the grid.** Numbers from `check_record_as_table.py`.
To be discussed when the class `Implementation` is reached. Nothing of it is in the manuscript.

**Two grids, two problems.**
- The grid over the frame ($17^3$ values for three amounts, $G^K$ for $K$ of them) is the one that does not scale, as the grid of Section 2. Its cure is in the plan: the packet
  of Eqs. 19 to 21.
- The grid of the pixels has two dimensions and it scales. Its problem is exactness: on pixels $x$ is simple and $p$ is not, hence the interpolation and the loss of unitarity
  found in the prototype. This is the grid of the question.

**Level 1: the record in a representation of the algebra.** The pixels are the representation in which $x$ is diagonal. There are others.
- *The basis of the harmonic oscillator* (a Gaussian times the polynomials of Hermite). With $a=(x+p)/\sqrt2$, $x$ and $p$ each connect a coefficient to its two neighbours.
  A concept of degree $d$ is a matrix of band $d$: band 1 for $x$ and for $p$, band 4 for $x^2p^2$ and for $xp^3$. The algebra is exact away from the cut: with 10 functions,
  $[p^2,x^2]=4xp+2$ to $10^{-14}$ in the first 8 rows and columns.
- *The turn* $J=x\,p_y-y\,p_x$ keeps the degree of each term, so on a picture of degree up to $D$ it is exact. A picture of 66 coefficients (degree up to 10) turned by $10°$:
  the coefficients of the turned picture and $e^{\theta J}$ applied to the coefficients agree to $2\times10^{-14}$; the turn is unitary to $4\times10^{-15}$; there and back
  changes the picture by $1.6\times10^{-16}$. The same picture on $64\times64$ pixels, with interpolation of order 1: the norm falls to 0.9806, and there and back changes it by
  5.7%; with order 3: 0.9999 and 0.09%.
- The data are projected on the basis once, and the prediction is projected back once.

**Level 2: the data as a table with the index of the concept.** This is the analogue of what was done in Section 2.
- *The records enter through pairs.* With a Gaussian background and unitary concepts, the first step of the game needs the records only in the numbers
  $K_{tt'}(g)=\langle z_t|\,g\,|z_{t'}\rangle$, with $g$ a transformation: the kernel between two samples of Section 2, here on the group. *Checked* on a ring of 64 with 5 records:
  the potential of every record at every shift, from the pixels and from the 25 correlations of pairs alone, agree to $3\times10^{-14}$; the held record is never formed.
  The product of two transformations appears in the formula (for shifts, $s-s'$): with the pixels left, the algebra has to be stated, as said in §8b.
- *For small steps the kernel is a table.* $\langle z|e^{sQ}|z'\rangle$ expands in the moments $M_{ab}=\langle z|\,x^ap^b\,|z'\rangle=\int z\,x^a\,\partial^bz'$: **a table with the same index as
  the table of a concept.** A concept on the data is the contraction of the two tables, $\langle z|Q|z'\rangle=\sum c_{ab}M_{ab}$, and a string of concepts is brought to the same table
  by the one rule of §1. *Checked:* $\langle z|QQ'|z'\rangle=-0.5077114726$ from the tables and from the functions; three concepts in a row, $-1.0283446055$ both ways.
  Concept, algebra and data are then three tables with one operation.
- *Learning.* To leading order in the step, the derivative of the evidence with respect to a coefficient $c_{ab}$ of a concept is the average over the posterior of $M_{ab}$
  (Eq. 14). **Not checked here.** It is where the learning of $R$ as a concept would be written.
- *The first order is known.* The shift between a record and the same record displaced by $s_0$, from three moments, $s=-M_{01}/M_{02}$: 0.0500 for $s_0=0.05$ and 0.2028 for
  $0.2$, with records of finest detail 1. It is the differential method of optical flow (Lucas and Kanade; Horn and Schunck; from memory).

**What stays.**
1. *A cut.* $[p,x]=1$ has no exact finite representation: with 10 functions its diagonal is $(1,\dots,1,-9)$, since the trace of a commutator is zero. The grid is traded for a
   highest degree, and the count of numbers is about the same (§2). The compact concepts, such as the turn, are exact.
2. *Small steps.* The series in the moments, kept up to the twelfth power of the step, against the exact value (relative error):

   | finest detail of the records | $s=0.1$ | $s=0.3$ | $s=1.0$ |
   |---|---|---|---|
   | 1.0 | $2\times10^{-16}$ | $6\times10^{-15}$ | $3\times10^{-8}$ |
   | 0.3 | $3\times10^{-14}$ | $5\times10^{-8}$ | $0.26$ |

   and the shift from three moments gives 1.51 for $s_0=1.0$, and 0.277 for $s_0=0.2$ when the detail is 0.3. The step has to be small against the finest detail kept: the
   records are smoothed at the scale of the step, coarse first.
3. *The selections.* A support, a part, an occlusion multiply in the coordinate: diagonal on the pixels and dense elsewhere (a smooth support is a polynomial in $x$ of low
   degree and stays of narrow band).
4. *A background that is not Gaussian* is defined pixel by pixel.

That no representation makes both $x$ and $p$ simple is the algebra itself. **The expectation is a split: the motions off the grid, the selections on it.**

**For the code.** The order of building does not change.
- `Record`: a vector in a representation; the lattice of pixels is the first one.
- `Implementation`: the class where the representation is chosen. The lattice first, the basis of the oscillator second; the tests G7 and G11 compare the two.
- A table of moments of a pair of records is of the same type as the table of `Concept`: a candidate for what `ConceptLearner` works on.

**Nearest earlier work (from memory; none read):** the representation of Fock and Bargmann ($x$ and $p$ as $z$ and $d/dz$ on polynomials); the Hermite transform (Martens 1990);
shapelets (Refregier 2003: pictures of galaxies on the basis of Gauss and Hermite, with shifts, turns, dilations and shears as ladder operators); the local jet of Koenderink
and van Doorn (derivatives of Gaussians); differential optical flow (Lucas and Kanade 1981; Horn and Schunck 1981); Rao and Ruderman 1999 (in the bib: a generator from small
transformations); harmonic analysis on a group (Peter and Weyl; Fourier and Mellin for the turn and the dilation).

---

## 9. What is left open (to think about while building)

1. **Text** (§8): small algebra, or the whole space.
2. **The map from the frame to the pixels** when it is not of low degree (a face): how it is kept, and how the evidence counts it.
3. **Parts**: several held records in one record, each with a support that comes from the data. A support is a selection in the coordinate; how it enters Eq. 8.
4. **The invertible concepts**: with no invariant to label the data (§4), what plays the part of $\omega$ in Eq. 6.
5. **Beyond degree two** (§6): where to cut, and whether the packet is the right cut for a concept as it is for a frame.
6. **Learning**: the earlier reading (`literature_learning_a_concept.md`) finds a concept as the direction that the data carry to zero, which is §3 read backwards.
   From there to the evidence, with a background and frames, is the second step of the game (Eq. 14).
7. **What two languages share** (§8c): the grammar, or the frame that both read. The test is the comparison of the invariants of the algebras of their words.
8. **A grammar found from records** (§8b): the constants from what the two orders of two small steps leave, with noise; how many records a constant asks for,
   which is the count of Section 2 applied to a rule.
9. **How many words must be told** to fix a dictionary, given the grammar (§8c, G10): two of three for the plane; in general, enough to leave no symmetry.
10. **Leaving the grid of the pixels** (§8d): the highest degree that a real picture asks for, against its number of pixels; a basis for each part of a scene; the evidence
    with a support, in the basis; the derivative of the evidence with respect to the table of a concept as an average of the table of moments (stated, not checked).

## Names quoted from memory, to check on sources

Cayley and Hamilton (the minimal polynomial); Prony 1795, and Peter and Plonka 2013 for operators; Sylvester, Weyl (clock and shift); Lie (canonical coordinates);
Casimir, Racah (invariants; their degrees); Marcinkiewicz 1939; Pawula 1967; Procesi 1976; Lax 1968.
Added on 12-10 (§8b, §8c): Poincaré, Birkhoff and Witt (standard form); Killing (the form), Sylvester (its signs do not depend on the basis); the derivations of an algebra
(the continuous symmetries of a grammar); Schur (the lemma); Stone and von Neumann (one implementation of $[p,x]=1$); ideals and quotients (what a map that keeps the rules
loses); Poincaré 1902 (*Science and Hypothesis*: space as a group learned from movements); Chomsky (universal grammar; the order of head and complement as a parameter);
Evans and Levinson 2009 (against universals).
Added on 12-10 (§8d): Fock, Bargmann; Hermite; Martens 1990; Refregier 2003; Koenderink and van Doorn; Lucas and Kanade 1981; Horn and Schunck 1981; Peter and Weyl; Fourier and Mellin.
