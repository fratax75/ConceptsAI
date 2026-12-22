# The algebra of the concepts, and records as representations of it

Notes for the classes `Algebra` and `Implementation`, 2026-12-10. They continue `polynomial_concepts.md` of the paper's
package (its section 8: the algebra as a grammar, §8a; why the motions did not ask for one, §8b; one grammar, several
languages, §8c; leaving the grid of the pixels, §8d). Sections 1 to 4 are the formulas that the class `Algebra` rests on;
sections 5 to 7 take up the user's question of §8d and go further: a record as a vector in a representation of the
algebra, a background that is not Gaussian, the matrix that is never formed, and what stays on the grid.

Every number of sections 5 to 7 comes from `check_algebra_note.py` (results in `check_algebra_note_results.txt`; part E
needs the runs of the Python prototype as its argument). The numbers of sections 2 to 4 are those of
`theory_figures/check_grammar_maps.py` in the package, already quoted in `polynomial_concepts.md` §8c. General statements
quoted from memory are marked, with the names under which they are known, and **none enters the paper before it is checked
on a source** (standing rule).

Convention throughout: $p=d/dx$ with no factor $i$, $[p,x]=1$, $e^{sp}f(x)=f(x+s)$.

| | what it says | for the code |
|---|---|---|
| §1 | a set of concepts spans an algebra; its constants, its closure, its dimension | `Algebra`: the letters, the span, the closure under the commutator |
| §2 | what does not depend on the alphabet: Killing, the commutators, the derivations, the ideals, the invariants | `Algebra`: the invariants of a grammar |
| §3 | words: the standard form, equal meaning, a rule told | `Algebra`: `word`, `same`, `from_rule` |
| §4 | a map between two alphabets, and its freedom | `Algebra`: `dictionary` (G10) |
| §5 | a record is a vector in a representation; what a cut keeps exact; the matrix is assembled from the table | `Record`, `Implementation` |
| §6 | the game in the record space: the kernel on the group; any background; the weights as a support from the data | `Potential`, `Closure`, later `ConceptLearner` |
| §7 | what stays on the grid, and the split; the frame without a grid for a compact concept | `Implementation`, `Frame` |
| §8 | the class `Algebra`: members and tests | |
| §9 | what might enter the paper (to discuss), what is open, names to check | |

---

## 1. The algebra of a set of concepts

**Letters.** A set of concepts $Q_1,\dots,Q_K$ (tables of the class `Concept`, on $n$ coordinates). *In the names of
`generators_and_laws.md` (12-12) the letters are generators, $Q_{\rm op}$, vector fields of degree one in $p$; the invariants of §2 are
laws, $Q_{\rm law}$, polynomials in the letters with a value; and the matrices of sections 5 to 7 are implementations, $Q_{\rm mat}$.* Their linear span is a
vector space; the constants of structure are the numbers $f_{kl}{}^m$ in
$$[Q_k,Q_l]=\sum_m f_{kl}{}^m\,Q_m ,$$
found by writing each commutator, computed exactly on the tables, on the letters: a least-squares fit on the coefficient
vectors of the tables over the union of their monomials, with the remainder reported. The remainder is zero when the set
**closes** under the commutator; then the span with the bracket is a Lie algebra of dimension $K$ (if the letters are
independent), and the $f$ are its grammar in the sense of §8a: a finite table that fixes an infinite set of strings.

**Closure and dimension.** When the set does not close, the algebra it generates is found by rounds: add the independent
commutators, repeat, until no new direction appears or a cut is reached (a largest degree, or a largest dimension). The
dimension after each round is the test of §8: $3,4,4,4$ for our model of text near a maximum (one concept, with $s$, $p$ and
$1$), $3,5,6,7,8,\dots$ with a cubic term (no end), $3,5,8,14,23,36$ for two random matrices (the whole space). On the tables
of $x$ and $p$ the rounds are exact; the independence is a rank, with a tolerance. *Correction, 12-11 (from `test_Algebra`):*
`polynomial_concepts.md` §8 printed $3,4,5,6,7$ for the cubic case; the prototype truncates the singular vectors of its basis
at $10^{-9}$ after each round and lost one direction there. By hand, round 2 adds $[p,X_w]=-cs-0.3s^2+u_w$, whose differences
over the words give the constant as well: two new directions, so $3,5,6,7,8$. The conclusion is the same.

**Degree.** The commutator of degrees $m$ and $n$ has degree at most $m+n-2$ (§6 of the note). Degree two closes (six
letters, $1,x,p,x^2,xp,p^2$: the algebra of the harmonic oscillator, $\mathfrak{sl}_2$ with its Heisenberg part); degree three
does not. A cut in degree is therefore a cut of the algebra, and the class reports where it was made.

**Examples (the small languages of §8a).**

| | letters | constants | dimension |
|---|---|---|---|
| G1 | $p_x,p_y$ | all zero | 2, closed |
| G2 | $x,p,1$ | $[p,x]=1$, the rest zero (Heisenberg) | 3, closed |
| G3 | $p_x,p_y,J$ | $[J,p_x]=-p_y$, $[J,p_y]=p_x$, $[p_x,p_y]=0$ (the motions of the plane) | 3, closed |
| G4 | $1,x,p,x^2,xp,p^2$ | $[p^2,x^2]=4xp+2$, $[p^2,xp]=2p^2$, $[x^2,xp]=-2x^2$, … | 6, closed |
| G5 | $p^2,x^3$ | none that is finite | 2, 3, 4, 5, … (cut) |

---

## 2. What does not depend on the alphabet

A change of letters, $Q'_k=\sum_a M_k{}^aQ_a$ with $M$ invertible, changes the constants as a tensor,
$f'_{kl}{}^m=M_k{}^aM_l{}^b\,f_{ab}{}^c\,(M^{-1})_c{}^m$. What is the same for every alphabet is what the class computes before
any dictionary (§8c, G10 (a)):

1. **The form of Killing**, $K_{ab}=\sum_{c,d}f_{ac}{}^d f_{bd}{}^c$, a symmetric matrix; its **signs** (the numbers of
   positive, negative and zero eigenvalues) do not change under $M$ (the law of inertia of Sylvester). Degenerate ($K$ has
   zero eigenvalues) for the plane and for Heisenberg; definite for the turns of space; indefinite for degree two.
2. **The number of independent commutators**: the rank of the map $(Q_k,Q_l)\mapsto[Q_k,Q_l]$ from the pairs to the span
   (the dimension of the derived algebra).
3. **The derivations**: the linear maps $D$ with $D[Q_a,Q_b]=[DQ_a,Q_b]+[Q_a,DQ_b]$, found as the null space of a linear
   system in the $K^2$ entries of $D$. Their number is the continuous **freedom that the grammar leaves to a dictionary**: a
   map that keeps the constants is determined up to them. (The inner derivations, $D=\mathrm{ad}\,Q$, are the symmetries that
   the algebra itself generates; the others are the outer ones.)
4. **The ideals**: the subspaces $I$ with $[\mathfrak g,I]\subset I$. The ideal generated by a letter is the smallest such
   subspace that holds it, found by rounds of commutators. A map that keeps the rules and is not one-to-one loses an ideal,
   and only an ideal: **letters are lost together** (§8c, G12). The quotient $\mathfrak g/I$ is what the map keeps.
5. **The invariants** (the elements of Casimir): the polynomials $C$ in the letters that commute with every letter,
   $[Q_k,C]=0$. On the tables they are concepts, and the invariants of degree $\le q$ are the null space of
   $C\mapsto([Q_1,C],\dots,[Q_K,C])$ on the span of the products of at most $q$ letters, computed with the exact product of
   `Concept`. For the plane, $p_x^2+p_y^2$ (degree two); for the turns of space, $J_x^2+J_y^2+J_z^2$; for $\mathfrak{su}(3)$,
   one of degree two and one of degree three (§4 of the note); for shifts and dilations of a line, none. When $K$ is not
   degenerate the quadratic one is $K^{ab}Q_aQ_b$ with $K^{ab}$ the inverse of Killing; when it is degenerate (the plane) the
   null space finds it anyway.

**Numbers** (from `check_grammar_maps.py`, part B; the table of §8c):

| grammar of three letters | signs of Killing $(+,-,0)$ | commutators | freedom |
|---|---|---|---|
| G2: $x,p,1$ | $(0,0,3)$ | 1 | 6 |
| G3: $J,p_x,p_y$ | $(0,1,2)$ | 2 | 4 |
| G3 in another alphabet | $(0,1,2)$ | 2 | 4 |
| the turns of space | $(0,3,0)$ | 3 | 3 |
| degree two: $x^2/2,\,xp+\tfrac12,\,p^2/2$ | $(2,1,0)$ | 3 | 3 |

No two of the four translate one-to-one, and the numbers say so before any search. The four free numbers of the plane
are the direction of the axes, the unit of length and the centre of the turn (§8c (c)).

---

## 3. Words: the standard form, equal meaning, a rule told

A **word** is a string of letters, $Q_{i_1}Q_{i_2}\cdots Q_{i_m}$. On the tables its product is one table, in the standard
order (every $x$ left of every $p$): the rule of §1 of the note, applied by `Concept`. Two words **mean the same** when their
tables are equal (G3: a sentence of moves reduced to "one turn, one shift"; checked against the product of the matrices of
an implementation, which is G7). In the abstract algebra, with the constants alone and no table, the standard form is the
ordered product of the letters (the theorem of Poincaré, Birkhoff and Witt, from memory): a word is brought to it by the
rules $Q_lQ_k=Q_kQ_l+[Q_l,Q_k]$ applied until the indices are ordered, each application paid with a sum of shorter words. The
class does the first now (tables); the second is written when a language has letters with no table, which is text.

A **rule told** (§8a, G8): from $J$, $p_x$ and the rule $[J,p_x]=-p_y$ the third letter is $p_y:=-[J,p_x]$, computed on the
tables. In the count of Section 2 of the paper a rule is a fixed point that holds for every string: one rule saves a concept
learned.

The order of writing (G9, two languages of one concept with $x$ or $p$ to the left) is in `Concept` already (`p_left()`,
`from_p_left()`), checked there and back on the five rows of §8c.

---

## 4. A map between two alphabets (G10)

Two languages with the same grammar: tables $f$ and $f'$ of the same dimension. A **dictionary** is an invertible $M$ with
$f'=M\cdot f$ in the sense of §2. The class finds it as a least-squares search on the $K^2$ entries of $M$ of the residual
$\|f'-M\cdot f\|$, from several starts (the prototype found three different exact dictionaries, all with residual
$10^{-14}$: the freedom of §2, item 3). What all dictionaries share is what is fixed by the grammar; what differs between
them is a symmetry (a derivation exponentiated). Two words told fix the rest when the symmetries leave no freedom (§8c (d):
two of three letters for the plane, to $10^{-16}$). With libtorch the search is `torch::optim::LBFGS` on a residual with
automatic derivatives; in the prototype, `scipy.optimize.least_squares`.

The same search between two **implementations** (G11, $SA_k=B_kS$ for every letter, an intertwiner) waits for the class
`Implementation`; the lemma of Schur (one map up to a number when the representation cannot be split) is its test.

---

## 5. A record is a vector in a representation of the algebra

**The statement.** The algebra of the concepts, $\mathcal A$, is the polynomials in $x_i$ and $p_i$ (the algebra of Weyl, in
$n$ coordinates), or the subalgebra that the letters generate. A **representation** is a vector space $V$ with a matrix
$\hat x_i$, $\hat p_i$ for each generator such that the rules hold, $[\hat p_i,\hat x_j]=\delta_{ij}$, and then a matrix
$\hat Q=\sum c_{ab}\hat x^a\hat p^b$ for every concept, **assembled from the table**. A record is a vector of $V$. This is the
distinction of Section 3.1 one level up: the concept is an element of $\mathcal A$, the implementation is its image in a
representation, and the pixels are one representation among several.

**No finite representation is exact.** The trace of a commutator is zero and the trace of $1$ is the dimension, so no
finite set of matrices has $[\hat p,\hat x]=1$ exactly: on 12 functions of the oscillator the commutator is the identity
except its last diagonal entry, $-11$ (checked, A). Every finite representation is a **cut**, and the question of §8d is
which cut keeps exact what matters. (The infinite one is unique: the rule in its exponentiated form has one irreducible
representation up to a change of basis, the theorem of Stone and von Neumann, from memory; the pixels, Fourier and the
oscillator are three bases of it, each cut in its own way.)

**Three cuts, and what each makes simple.**

| representation | $\hat x$ | $\hat p$ | exact | not exact |
|---|---|---|---|---|
| pixels (lattice) | diagonal | a difference, or a resampling | selections (a support, a part, an occlusion: diagonal), shifts by whole pixels | $p$: the turn by interpolation loses norm (2% linear, 0.01% cubic, prototype) |
| Fourier | a difference in frequency | diagonal, $ik$ | shifts (a phase), the blur | $x$: a selection is a convolution; the turn mixes frequencies |
| oscillator (Hermite–Gauss) | band one | band one | every concept of degree $q$ is a band matrix; the turn and the degree-preserving concepts are **exact on any cut** (below) | selections are dense; shifts and dilations approximate at the top degree |

That no representation makes both $x$ and $p$ simple is the rule $[p,x]=1$ itself: the two have no common eigenbasis.

**What the oscillator cut keeps exact (checked, A).** With $a_{k,k+1}=\sqrt{k+1}$, $\hat x=(a+a^\top)/\sqrt2$ symmetric and
$\hat p=(a-a^\top)/\sqrt2$ antisymmetric, exactly, on any number of functions. Hence:

1. *The adjoint structure of the table is kept.* A concept with $Q^\dagger=-Q$ on the table (`Concept::is_unitary`) has an
   antisymmetric matrix, and $e^{s\hat Q}$ is orthogonal to rounding whatever the cut: $J$ on 66 functions (degree $\le10$),
   $e^{0.7J}$ orthogonal to $2\times10^{-14}$; the shift and the unitary dilation on a cut of 11 to 61 functions, the norm
   changes by $4\times10^{-16}$ at most. **Unitarity is a property of the representation, not of the cut.** On the pixels
   it was lost because a resampling is not the exponential of an antisymmetric matrix.
2. *The concepts that keep the degree are exact.* The turn $J=a_x^\top a_y-a_y^\top a_x$, the two number operators
   $x^2-p_x^2=2a_x^\top a_x+1$ and $y^2-p_y^2$, and $xy-p_xp_y$ keep the total degree, so a cut at a degree is an invariant
   subspace: they close under the commutator on the cut to $3\times10^{-14}$ (the algebra $\mathfrak u(2)$), $J$ has no entry
   between two degrees, and $e^{\theta J}$ is exact: a block rotation in each degree. This is why §8d found the turn exact to
   $10^{-16}$.
3. *The non-compact concepts cost at the top degree, and only there.* A shift $e^{sp}$ or a dilation changes the degree by
   one or two; on a cut at $d$ the top coefficients are wrong, and the error is that of the cut on the function itself as
   long as the step is small against the detail. For a smooth function of two bumps (A): at $s=0.1$ the shift is as good as
   the expansion of the function ($7\times10^{-2}$ at $d=10$, $1\times10^{-5}$ at $d=60$); at $s=1$ it is still within a
   factor two of it. The dilation, which moves the function at a rate that grows with $x$, needs a finer cut: $3\times10^{-3}$
   at $d=40$ for $s=0.1$, and at $s=1$ the cut fails (the function is carried out of the Gaussian window). The norm is kept
   in every case: on a cut the shift is **unitary but not quite the shift**, the opposite of the pixels, where it is the
   shift but not quite unitary.
4. *No finite cut is exact for the whole group of the plane.* A finite-dimensional unitary representation of the shifts and
   turns together does not exist: restricted to the shifts it is a finite sum of characters $e^{i\mathbf k\cdot\mathbf s}$,
   the turns rotate $\mathbf k$, a finite set invariant under all rotations is $\{0\}$, so the shifts act trivially (a
   derivation, to check against a source). What can be made exact on finitely many numbers is the **compact part**, and the
   cut should be chosen invariant under it: a degree in the oscillator basis, or a polar basis on a disc (Zernike, or
   Fourier in the angle times a radial basis), both rotation-invariant.

**How a concept is assembled on a cut (checked, A; a rule for `Implementation`).** The matrix of $x\,p_y$ restricted to the
cut is *not* the product of the restricted $\hat x$ and $\hat p_y$: the path that goes up one degree and comes back is
lost at the top. With $\hat x$ and $\hat p$ restricted first and then multiplied, $J$ is wrong by $2.7$ at the top degree
(it keeps only half of the turn there); assembled on the cut plus the degree of the concept and then restricted, it is
exact to $0$. **Rule: assemble the table on the cut plus the degree of the concept, then restrict.** The cost is nothing:
the matrices of $\hat x$ and $\hat p$ are band one.

**The memory question (user).** Three answers, in order of how far one goes.

1. *On the pixels the matrix is never stored today either.* The turn of a $40\times56$ picture is a matrix of $5\times10^6$
   entries per channel, and the prototype applies it as a resampling, $O(N)$. What is lost on the grid is exactness, not
   memory.
2. *In a basis, the table is the implementation.* $\hat Q=\sum c_{ab}\hat x^a\hat p^b$ is assembled from two universal band
   matrices and a few coefficients, in $O(B\times\text{band})$ for $B$ functions, and it is sparse: a concept of degree $q$
   has at most $B$ times the number of monomials of degree $\le q$ entries. There is no second object to keep beside the
   table; the matrix is made when a vector is to be moved, and it is cheap. The flow $e^{s\hat Q}$ is applied to a vector
   by a Taylor or Krylov series of the band matrix, or exactly block by block when $Q$ keeps the degree.
3. *In the kernel form of §6, no matrix at all.* The data enter as a table of moments with the index of the concept, and a
   concept acts on the data by a contraction of two tables.

---

## 6. The game in the record space

**The first step through the kernel on the group.** With unitary concepts $g(\mathbf s)=e^{s_kQ^k}$ and a Gaussian
background of variance $v$, the potential of Eq. 12 is
$$\ell(\mathbf z_t,\mathbf s)=-\frac1{2v}\big(\|\mathbf z_t\|^2+\|\bar{\mathbf z}\|^2-2\langle\mathbf z_t|\,g(\mathbf s)\,|\bar{\mathbf z}\rangle\big)+\text{const},$$
and the closure of Eq. 23 gives the held record as the posterior average of the records carried back,
$\bar{\mathbf z}=\frac1T\sum_{t'}\int d\mathbf s'\,\rho_{t'}(\mathbf s')\,g(\mathbf s')^{-1}\mathbf z_{t'}$. Put together,
$$\langle\mathbf z_t|\,g(\mathbf s)\,|\bar{\mathbf z}\rangle=\frac1T\sum_{t'}\int d\mathbf s'\,\rho_{t'}(\mathbf s')\,K_{tt'}\big(g(\mathbf s)g(\mathbf s')^{-1}\big),\qquad K_{tt'}(g)=\langle\mathbf z_t|\,g\,|\mathbf z_{t'}\rangle .$$
**The records enter through $K$ alone**, a function on the group for each pair, and the held record is never formed (§8d,
checked there to $3\times10^{-14}$). This is the removal of the grid of Section 2 of the paper, where the kernel between
two samples replaced the grid; here the kernel is between two records and runs over the group. The product
$g(\mathbf s)g(\mathbf s')^{-1}$ in the argument is where the algebra has to be stated once the pixels are left (§8b).

**Small steps: the kernel is a table with the index of a concept.** For $g=e^{sQ}$ and $s$ small,
$K(e^{sQ})=\sum_m\frac{s^m}{m!}\langle\mathbf z|Q^m|\mathbf z'\rangle$, and $Q^m$ is a table by the rule of §1, so everything
is in the moments $M_{ab}=\langle\mathbf z|x^ap^b|\mathbf z'\rangle=\int z\,x^a\,\partial^bz'$: $\langle\mathbf z|Q|\mathbf z'\rangle=\sum c_{ab}M_{ab}$,
a contraction of the two tables. The expansion parameter is the step against the finest detail kept (the degree of the
records' coefficients, or their finest scale): a step of 0.1 on records of detail 1 is exact to $10^{-16}$ with twelve
powers, a step of 1 on detail 0.3 is not (§8d, table).

**The derivative of the evidence with respect to the table (the second step, Eq. 14), in the kernel.** By
Hellmann and Feynman the derivative of the evidence with respect to a coefficient $c$ of the concept is the posterior
average of $\partial\ell/\partial c$, and $\partial\ell/\partial c$ needs $\partial_cK(e^{s(Q+cX)})$, which is the formula of
Duhamel,
$$\frac{\partial}{\partial c}\Big\langle\mathbf z\Big|e^{s(Q+cX)}\Big|\mathbf z'\Big\rangle\Big|_{c=0}=\int_0^s du\;\Big\langle\mathbf z\Big|e^{uQ}\,X\,e^{(s-u)Q}\Big|\mathbf z'\Big\rangle
= s\,\langle\mathbf z|X|\mathbf z'\rangle+\frac{s^2}2\langle\mathbf z|QX+XQ|\mathbf z'\rangle+O(s^3),$$
with $X=x^ap^b$ the monomial of the coefficient. Checked (C): the integral against a finite difference to $7\times10^{-11}$;
the first term alone is right to $10^{-2}$ for records whose coefficients fall with the degree at $s=0.01$, and with the
second term to $5\times10^{-5}$; for records with every degree up to 8 the step must be ten times smaller for the same
accuracy. So the gradient of the evidence with respect to the table of a concept is the posterior average of a
**table of moments with the same index**, plus corrections that are again contractions of tables: **concept, data and
gradient are three tables with one operation.** With libtorch the derivative comes from the evidence itself by automatic
differentiation, and this formula is its check.

**A background that is not Gaussian.** The paper's closure (Eq. 23) defines the background one value at a time: $\ln p(\mathbf z|\mathbf s)=\sum_i\lambda(e_i)$ with $\lambda=\ln p_e$ a function of one number and $e_i$ the residual at pixel $i$. Three facts (checked, B):

1. *Such a background is not a function of the kernel.* Two records $\mathbf z'$ with the same norm and the same inner
   product with $\mathbf z$, one with its residual on two pixels and one with it spread over all, give the same Gaussian
   potential ($-8.000$ both) and different Student-t ($-5.20$ against $-9.58$) or Laplace ($-5.66$ against $-24.6$)
   potentials. The kernel trick of the first step holds for every background whose logarithm is a function of the **norm**
   of the residual (the Gaussian, and any spherical density: a Student-t *of the whole vector* for instance), and for no
   background that is independent pixel by pixel and not Gaussian. The independence across pixels is a structure diagonal
   in $x$: a selection, in the sense of §5.
2. *The closure with any background is a weighted least squares, iterated.* Write $\lambda'(e)=-w(e)\,e$ with
   $w(e)=-\lambda'(e)/e$ (for the Student-t with $\nu$ degrees of freedom and scale $v$: $w=(\nu+1)/(\nu v+e^2)$; for the
   Gaussian: $w=1/v$). The third line of Eq. 23 becomes
   $$\sum_t\Big\langle g(\mathbf s)^\top W_t(\mathbf s)\,\big(\mathbf z_t-g(\mathbf s)\bar{\mathbf z}^0\big)\Big\rangle_t=0,\qquad W_t=\mathrm{diag}\big(w(e_{t,i})\big),$$
   the equation of a weighted least squares whose weights depend on the residuals: solved by iteration (the method of
   iteratively reweighted least squares), each round a Gaussian closure with a weight field. Checked on a ring with five
   records and Student-t noise: 37 rounds to $10^{-12}$, and the held record agrees with a direct maximisation of
   $\sum_t\sum_i\lambda$ to $8\times10^{-8}$; the plain average (the Gaussian closure) is off by $0.12$ of the contrast.
3. *The weights are a support that comes from the data.* $w(e_{t,i})$ is small where the residual is large: an occlusion,
   a part that moves otherwise, a glint. A heavy-tailed background therefore produces, through Eq. 23 as it stands, the
   object that §2 of the plan asked for ("the support has to come from the data"): a function of the coordinate that
   multiplies, one for each record, found from the residuals and refined at each turn of the loop. It is diagonal on the
   pixels and it is the thing that the record space does not hold.

**The weighted kernel is again a table.** With a weight field $w(x)$ that is smooth, a polynomial in $x$ of low degree,
$\langle\mathbf z|\,w\,e^{sQ}|\mathbf z'\rangle$ expands in the moments $\langle\mathbf z|\,w\,x^ap^b|\mathbf z'\rangle$, the same table with $w$
absorbed in its index (checked, B: a quadratic $w$, sixteen moments, $2\times10^{-16}$ at $s=0.1$, $2\times10^{-14}$ at
$0.3$). So each Gaussian round of the closure with a smooth weight runs in the record space; what the pixels are needed for
is the **computation of the weights from the residuals, once per round**, $O(N)$ per record, and the residual itself is one
projection back from the basis, $O(NB)$, with the matrix of $g$ never formed.

---

## 7. What stays on the grid, and what does not: the split

Putting §5 and §6 together, the expectation of §8d is made precise.

| off the grid (the record space: a basis, or the kernel) | on the grid (the pixels) |
|---|---|
| the concepts, assembled from their tables; exact unitarity; the turn exact | the selections: supports, parts, occlusions (diagonal) |
| the first step with a Gaussian or spherical background, through $K_{tt'}(g)$ | the residuals and the weights of a background that is not Gaussian, once per round |
| the moments $M_{ab}$ and the gradient of the evidence with respect to a table | the fine detail of a picture (edges), which no low degree holds (E) |
| the frame of a compact concept, in Fourier modes of the group (below) | the projection of a prediction, once |

**The degree a picture asks for (E; the open question 10 of the note).** On the held record of the controlled stream
($56\times72$, 2983 pixels seen) and on the scene found from the real video ($112\times144$, 11745 seen), fitted on the
pixels seen in the oscillator basis with the best of four scales:

| | 66 functions | 231 | 496 | 861 | 1326 |
|---|---|---|---|---|---|
| controlled stream, as it is | 0.33 | 0.26 | 0.22 | 0.17 | 0.14 |
| smoothed by 1 pixel | 0.20 | 0.11 | 0.06 | 0.03 | 0.016 |
| smoothed by 2 pixels | 0.13 | 0.06 | 0.03 | 0.02 | 0.012 |
| real video, as it is | 0.34 | 0.24 | 0.18 | 0.15 | 0.12 |
| smoothed by 1 pixel | 0.30 | 0.18 | 0.12 | 0.07 | 0.05 |
| smoothed by 2 pixels | 0.25 | 0.12 | 0.06 | 0.03 | 0.02 |

(relative error of the reconstruction, grey). A picture as it is has edges, and a third of the pixel count in functions
still leaves 14%; the same picture smoothed by two pixels is held to 1 to 2% by 900 to 1300 functions. **Coarse first**,
as §8d said: the record space is
the representation of the coarse levels, where the motions are found; the edges stay on the pixels, and they are selections
in the sense of §5 (localised in $x$). A scene is then two things: a smooth part in the basis, with the concepts acting on
it exactly, and a sharp part on the pixels, carried by the same frame once it is known. This is also the natural place for
the **parts** of the plan: each part a smooth vector in a basis centred on it, with the turn and the dilation about its
centre exact (in log-polar coordinates they are two commuting shifts, §5 of the note), and its centre a pair of numbers that
the shifts move.

**The frame of a compact concept without a grid (F).** The description side has the same choice. For the turn the frame is
an angle, the posterior $\pi_t(\theta)$ a function on the circle, and the operator of the evidence,
$\mathcal T=e^{\ell(\theta)}e^{D\partial_\theta^2}$, acts on its Fourier modes as a diagonal (the diffusion, $e^{-Dm^2}$)
followed by a convolution (the potential): one step of the operator in 33 modes agrees with a fine grid of 1024 points to
$5\times10^{-5}$, in 65 modes to $10^{-11}$, for a smooth potential. For a shift, which is not compact, the frame has no
finite set of modes, and the packet of Eqs. 19 to 21 is its cut. The two are the harmonic analysis on the group of the
frame (Fourier on the circle; for a compact group in general the theorem of Peter and Weyl, from memory).

---

## 8. The class `Algebra` (written 12-11, branch `class/Algebra`)

Built on `Concept` and on `tensor.hpp` (the first class that holds numbers: coefficient vectors, ranks, least squares,
eigenvalues, a search). What it holds, in the order of §1 to §4; the names are those of the code:

| member | what it computes | section |
|---|---|---|
| `Algebra(letters, names)` | the letters, as concepts on the same coordinates; `monomials()`, the union of their monomials; `coefficient_matrix()` | §1 |
| `dimension()` | the rank of the coefficient matrix: the independent letters | §1 |
| `constants(&remainder)` | $f_{kl}{}^m$ (a tensor `f[k][l][m]`) by least squares on the tables, with the largest remainder | §1 |
| `closes()` | whether the remainder vanishes, to the tolerance | §1 |
| `close(rounds, max_degree, max_dimension, &dimensions)` | the algebra generated, by rounds of commutators with the letters; the dimension after each round | §1 |
| `killing()`, `signature()` | $K_{ab}$ and its signs $(+,-,0)$ | §2.1 |
| `commutators()` | the rank of the bracket | §2.2 |
| `derivations()`, `freedom()` | the null space of the linear system (a tensor of maps $D$); its dimension | §2.3 |
| `ideal_of(k)`, `ideal_dimension(k)` | the ideal generated by a letter, as coefficient vectors; its dimension | §2.4 |
| `is_invariant(C)`, `invariants(max_degree)` | whether a concept commutes with every letter; a basis of those that do, among the polynomials in the letters up to a degree | §2.5 |
| `word(indices)` | the product of letters, a concept | §3 |
| `same(first, second)` | the distance of the two tables of two words | §3 |
| `from_rule(k, l, c)` | a letter defined by a rule told, $[Q_k,Q_l]=c\,Q$ | §3 |
| `in_alphabet(M)` | the same grammar in other letters $Q'_k=\sum_aM_{ka}Q_a$ | §2 |
| `dictionary(other, starts, &remainder, seed)`, `dictionary_remainder(other, M)` | $M$ with $f'=M\cdot f$, by `torch::optim::LBFGS` from several starts; the residual of a given $M$ | §4 |
| `str()` | the constants as text, one line per commutator that does not vanish | |

Two numbers of the test that are new against the prototype: the cubic text model gives $3,5,6,7,8$ (above), and the
dictionaries of G10 found from different starts agree on the first column *up to one sign for all of them*, the mirror
(left from right), which the grammar cannot fix; the prototype's three happened to have the same sign.

**Its test** (`tests/test_Algebra.cpp`, 88 checks), in this order: G1 to G5 of §8a (the constants, the closure, the
dimensions, the growth of G5: $3,5,7,10$ by hand); the invariants of §2 on G2, G3, the turns of space and degree two (the
table above, every number matched); the invariant $p_x^2+p_y^2$ of G3 and $J^2$ of the turns of space found as null spaces;
G8 (a rule told gives $p_y$ exactly); G10 (the dictionary between G3 and a mixed alphabet: the invariants agree before the
search, a dictionary is found to $10^{-10}$ from the two tables alone, two dictionaries from different starts differ by
24 and agree on the first column up to the mirror, two words told fix the third to $10^{-15}$); G12 (the ideals of G2, G3,
the turns of space and degree two). G6 (types) waits for the channels; G7 and G11 for `Implementation`.

---

## 9. For the paper, what is open, names to check

**What might enter the paper (to discuss; nothing of it is in the manuscript).**

1. Section 3.1, one sentence: an implementation is a representation of the algebra of the concepts, and the pixels are one
   representation among others; which representation makes a concept exact is a property of the concept (compact or not)
   and of the cut.
2. Section 3.4 or the SI: the first step in the kernel on the group, $K_{tt'}(g)$, with the parallel to Section 2 made
   explicit (the grid removed in the same way), and its condition: a background that is a function of the norm.
3. The closure with a general background as a weighted least squares iterated, and the weights as a support from the
   data: this answers a question the paper leaves open (the support), with Eq. 23 as it stands.
4. The split (§7) as the working form of the game: motions in the record space, selections on the pixels, coarse first.

**Open.**

1. The gradient with respect to a table beyond the small step (Duhamel at finite $s$ in the basis: a quadrature of band
   matrices; cost against accuracy).
2. The weight field as a low-degree polynomial: how low a degree holds a real occlusion; or a mixture of a few bumps.
3. The scale and the centre of the oscillator basis for a picture (E used the best of four scales; a part has its own).
4. A rotation-invariant cut on a disc (polar) against the oscillator cut: which holds a picture with fewer functions.
5. Text: the frame of Section 3.6 is a representation with no grid from the start; the words as operators on it; the
   selection structure (types, G6) is where the pixels' role is taken by something else, to find.
6. Whether the kernel trick extends to a spherical non-Gaussian background with the closure in the kernel (the weights then
   depend on the norm of the whole residual, one number per record: cheap, and no pixel needed at all).

**Names quoted from memory, to check on sources.** Stone and von Neumann (one irreducible representation of the rule);
Sylvester (the law of inertia); Poincaré, Birkhoff and Witt (the standard form); Casimir; Schur (the lemma); Duhamel (the
derivative of an exponential); Hellmann and Feynman (already cited in the paper); iteratively reweighted least squares
(Holland and Welsch 1977, for robust regression; the Student-t closure as an EM step: Lange, Little and Taylor 1989);
Peter and Weyl; Hermite–Gauss functions and shapelets (Refregier 2003); Zernike. The argument that the plane has no
finite-dimensional unitary representation that is faithful is written out above and is standard (Wigner's classification
of the representations of the Euclidean group, from memory).

---

## 10. From the user, 2026-12-10, 17:42: quantum mechanics, angular momentum, multigrid, a data-driven basis

**The user's questions.** $[p,x]=1$ is the canonical relation of quantum mechanics and the representations of §5 are the
creation and destruction operators of quantum optics: has quantum mechanics met our problem and solved parts of it? Angular
momentum obeys other commutators: anything for us? For the split of §7, can a multigrid representation serve, as the ladder
of Section 4.1 of the paper did for the field equation? And is the problem of representing $x$ and $p$ not the uncertainty
relation, so that Gauss–Hermite is the best balance, unless a data-driven basis does better?

**Claude's reaction** (from memory; every statement here is to be checked on a source, and the three checks at the end are
to be run before any of it is used).

1. *The rule of the product is a star product.* The table $\sum c_{ab}x^ap^b$ is the symbol of the operator in standard
   ordering, and the rule of §1 of the note is $A\star B=\sum_k\frac1{k!}\,\partial_p^kA\;\partial_x^kB$: the calculus of
   Weyl and Moyal with $x$ left of $p$ in place of the symmetric ordering, with $\hbar=1$ and no $i$. The commutator on the
   tables is the Moyal bracket in that ordering.
2. *The matrix elements of our concepts are known in closed form in the Fock basis.* The shift is the displacement
   operator $D(\alpha)=e^{\alpha a^\dagger-\alpha^*a}$; the unitary dilation $xp+\tfrac12=(a^2-a^{\dagger2})/2$ is the
   generator of the squeezing operator $S(r)$; the turn in two coordinates is a rotation of phase space. Quantum optics has
   $\langle m|D(\alpha)|n\rangle$ (Laguerre polynomials; Cahill and Glauber 1969) and $\langle m|S(r)|n\rangle$ analytically
   (the transformation of Bogoliubov, $S^\dagger aS=a\cosh r-a^\dagger\sinh r$). In part A the error of the shift and the
   dilation at large $s$ came from exponentiating the *truncated* generator; with the matrix elements of the group element
   the only error left is the cut of the data. **Check 1:** the shift and the dilation of the same function by the
   closed-form matrix elements on the cut, against part A.
3. *The pixels and the Hermite basis are two faces of one space.* The discrete variable representation of chemical physics
   (the Gauss–Hermite DVR; the Fourier grid Hamiltonian of Marston and Balint-Kurti; the sinc DVR of Colbert and Miller)
   is the Hermite space written on its quadrature points: $x$ diagonal there, $p$ exact on the polynomials, and a fixed
   unitary matrix between the two. The split-operator method (Feit, Fleck and Steiger) applies the functions of $x$ on the
   grid and the functions of $p$ in Fourier, switching by FFT: the split of §7 as a numerical method with sixty years of
   use. `Implementation` can hold both faces and switch.
4. *The turn is diagonal in the Laguerre–Gauss basis* $a_\pm=(a_x\mp ia_y)/\sqrt2$, $J=i(a_+^\dagger a_+-a_-^\dagger a_-)$:
   a phase $e^{im\theta}$ on the mode of angular momentum $m$ (the orbital angular momentum of light, Allen et al. 1992).
   The Gaussian packet of the frame (Eqs. 19 to 21) is a coherent state.
5. *Angular momentum, twice.* $[J_i,J_j]=\epsilon_{ijk}J_k$ is compact, and a compact algebra has exact finite
   representations: the turns of a three-dimensional object on the spherical harmonics up to degree $\ell$, with Wigner's
   $D$-matrices as closed-form group elements, are the counterpart in space of the exact turn of the plane, and the first
   grammar that is non-abelian and compact at once (G3 is non-abelian through the shifts, which are what breaks
   finiteness). And the theorem of Wigner and Eckart: for a compact algebra the matrix elements of a tensor operator are
   fixed by the algebra up to a few reduced numbers. That is G11, "what the algebra fixes of an implementation and what is
   free", as a theorem; Clebsch and Gordan say how two parts that turn together combine. Tests for `Algebra` and
   `Implementation` in the compact case.
6. *Multigrid is "coarse first" written as an algorithm.* The ladder of Section 4.1 of the paper (V-cycles of algebraic
   multigrid on the field equation, `make_ladder_test.py`; the maximin levels of the meshless ladder,
   `make_meshless_test.py`) has its counterpart on the record: a pyramid of the records (the `--coarse` of the prototype is
   its first level); the frame found at the coarse level, where the concepts act on few numbers and exactly, prolonged as
   the start of the next level, where what remains is local: the edges, the parts, the weights of a background that is not
   Gaussian, as a smoother of multigrid is local. Restriction and prolongation are the projection to the basis and back.
   The frame side has the same ladder: the packet first, the modes or the grid after. In the code: `Record::coarsened`,
   a `Stream` at several levels, `Game` run level by level.
7. *The uncertainty relation, and a basis from the data.* No representation makes $x$ and $p$ both sharp; the Gaussian is
   the state of least uncertainty and the Hermite functions are the balanced cut, the eigenfunctions of $x^2-p^2$. For
   bases the sharp statement is the theorem of Balian and Low: no orthonormal basis made of the shifts and modulations of
   one well-localised window exists. So "best" depends on the concepts that are active. A basis from the data alone (the
   principal components of the records carried back) holds the pictures in fewer functions than Hermite, but the concepts
   are dense in it: the implementation problem again. **The proposal: the ladder of the algebra on a window fitted to the
   data.** What is fixed is the ladder ($a$, $a^\dagger$): band matrices, the turn exact. What is free is the centre, the
   scale and the axes of the window, and these are the four parameters that the grammar of the plane leaves to a
   dictionary (§8c (c)), fixed here by the records, one window for each part. The dictionaries learned from natural images
   (Olshausen and Field 1996) come out as Gabor-like windows for the same reason. **Check 2:** part E with the window fitted
   on the second moments of the picture (centre, scale, anisotropy) instead of four scales. **Check 3:** the principal
   components of the records as the lower bound on the number of functions, against the fitted ladder.
8. *A basis from the data and the algebra together* already appears in the SI ("the record as the potential"): the
   eigenfunctions of the symmetric operator of the evidence are structures of the record, a basis generated by the
   operator that the data define. To keep in view for the parts.

**Names quoted from memory in this section, to check:** Weyl, Moyal (the star product; the standard ordering); Cahill and
Glauber 1969; Bogoliubov; the DVR (Light and co-authors; Colbert and Miller 1992; Marston and Balint-Kurti 1989); Feit,
Fleck and Steiger 1982; Allen et al. 1992; Wigner, Eckart; Clebsch, Gordan; Balian, Low; Olshausen and Field 1996; Gabor 1946.

## 11. From the user, 2026-12-17: the game in straightened coordinates, and the algebra derived from its invariants

**The user's two points.** (1) By Olver's Prop. 1.29 every reversible concept is a shift in its own coordinate; the game should then be solved in that
coordinate, where the 1D solution of Section 3.1 is exact, at the price of steps that are no longer small; the higher orders of Eq. 10 (the small-step
expansion, `eq:C-limit`) should then come out integrable, by the position of Calogero and Eckhaus on multiscale expansions, as the higher flows of the KdV
hierarchy; and the maximisation of the evidence (Eq. 9, `eq:C-hf`) can use a second-order method, the unknowns being few. (2) In the straightened
coordinate every concept is the same straight motion, as a free fall is a geodesic; the algebras differ by their invariants; so the algebra should be
*derivable* from its Casimirs, and the invariants are what the senses pick up (Harnad), as we feel the curvature and call it gravity; perhaps a master
equation, as Einstein's, gives the laws of every algebra from one quantity. Claude's reaction, separating what is a theorem from what is a conjecture.

### 11.1 What is a theorem

**(a) One letter at a time: the pure-state game is always the 1D game.** Prop. 1.29 is a change of coordinates for one non-vanishing vector field: in
it the letter is $\partial_1$ and the pure-state game of 3.1, with one generator and one $s$, is the 1D game in that coordinate, solved exactly. The step
stays small there: a small turn is a small step in the angle. The theorem is not a flattening of a grid into an index (that is not a coordinate change of
the plane, and the straightened coordinate of $p_x$ is $x$ itself). What becomes finite is the *change of chart* between two letters that do not
commute: commuting letters are shifts in common coordinates at once, non-commuting ones are not, and that obstruction is the algebra
(`lie_primer.md` §5). The topology of the orbits survives the straightening: a turn is a shift on a circle, so its 1D game is the game on a periodic
coordinate, where the potentials without reflection are the finite-gap potentials of the periodic KdV (Novikov, Its and Matveev, Dubrovin; not read), not
the solitons of the line; the dilation is a shift in $\ln r$. The Casimir value of a turn, $k^2$, is tied to the period.

**(b) The algebra is the curvature of the family of charts.** The commutator is the defect of the parallelogram of two flows,
$e^{\epsilon X}e^{\delta Y}e^{-\epsilon X}e^{-\delta Y}=e^{\epsilon\delta[X,Y]+\dots}$; the curvature of a connection is the same defect for parallel
transport. The KdV of 3.1 has its own form of this: the equation of Lax is a *zero-curvature* condition, $U_t-V_x+[U,V]=0$ (Zakharov–Shabat, AKNS), with
the pair $U,V$ in a Lie algebra, $\mathfrak{sl}(2)$ for KdV; and Drinfeld and Sokolov build a KdV-type hierarchy from every affine Kac–Moody algebra
(1985; not read). So the integrable game and the algebra of letters already speak one language, flat connections with values in a Lie algebra.

**(c) The quadratic Casimir of the algebra of motions is the metric, and its value the mass.** For $e(2)=\{p_x,p_y,J\}$ the Casimir is
$p_x^2+p_y^2=g^{ab}p_ap_b$ with $g$ the flat metric; for the Poincaré algebra it is $p^2=m^2$. "The law is the Casimir with a value"
(`generators_and_laws.md`) is then the Helmholtz or Klein–Gordon equation, and the value is the mass. This has a name: Wigner's classification
(wigner1939, read in part), a particle is the irreducible representation labelled by the Casimirs, mass and spin. "The invariants give the meaning to
motions that are otherwise all the same" is exactly that statement.

**(d) The letters derived from the law.** The symmetries of a differential operator $L$, the first-order $X$ with $[X,L]=0$ (or $[X,L]=c(x)L$, the weak
case), form a Lie algebra found by linear *determining equations* (Olver, Ch. 2; §1.3 read, Ch. 2 not yet). For a quadratic law $L=g^{ab}(x)p_ap_b$ the
condition on $X=\xi^ap_a$ is Killing's equation, and the algebra is the isometry algebra of $g$: $\dim\le n(n+1)/2$, with equality only for constant
curvature (flat: $e(n)$; the sphere: $\mathfrak{so}(n+1)$; the hyperbolic plane: $\mathfrak{sl}(2,\mathbb R)$). So the chain *data → law (Prony's
minimal polynomial with its value, normalised) → letters (the symmetries of the law)* derives the algebra instead of assuming it; the a posteriori
is gone. The enumeration the user asks for exists for the plane: Lie's classification of the finite-dimensional algebras of vector fields in two
variables, completed for the real plane by González-López, Kamran and Olver (1992; not read): the algebras of concepts in 2D are a finite list.

**(e) Einstein's further step, and where the game already has it.** In relativity the metric is not given but sourced: the stationarity of the action
in $g^{ab}$ gives $G_{ab}=8\pi G\,T_{ab}$. In the game the coefficients of the law are unknowns $\theta$ of $\ell$ and of $D^{kl}$, and Eq. 9 is their
equation: $\partial\lambda_0/\partial\theta=\langle\psi_0|\partial\ell/\partial\theta|\psi_0\rangle$; for the coefficients of a quadratic law,
$\partial\lambda_0/\partial D^{kl}=\langle\psi_0|p_kp_l|\psi_0\rangle$, the *stress of the posterior* sources the law as $T_{ab}$ sources the
metric, and the stationarity of the evidence in its accuracy–complexity form (Eq. 5) balances that stress against the complexity term, which stands
where the geometry's own term stands. This is the weak form, parameter by parameter, and it is a theorem of the game. The user's conjecture is the strong
form: one master equation with one constant for the laws of every algebra, and the same for the games that need memory (text). To be formulated, not
assumed; the first test is in 11.3.

### 11.2 The higher orders of Eq. 10, and the test of integrability

Eq. 10 is the symmetric product $\mathcal S=e^{\gamma\zeta/2}e^{\gamma bp^2}e^{\gamma\zeta/2}$, and its logarithm has odd orders only:
$\log\mathcal S=\gamma\,\mathcal L_b+\gamma^3\mathcal L_3+\gamma^5\mathcal L_5+\dots$ with $\mathcal L_b=bp^2+\zeta$. From the symmetric
Baker–Campbell–Hausdorff formula (to be verified by the script below), $\mathcal L_3=\tfrac{b^2}{3}\,p\,\zeta''\,p+\tfrac{b^2}{12}\zeta''''-\tfrac{b}{12}\zeta'^2$:
a Sturm–Liouville operator, $p\,f\,p+g$ with $f=b+\gamma^2\tfrac{b^2}{3}\zeta''$. Every such operator is carried to a Schrödinger operator by the
Liouville transformation (a change of variable $dy=ds/\sqrt f$ and a gauge), whose isospectral flows are the KdV hierarchy in $y$: **at order $\gamma^2$
the game is integrable exactly**, the record without reflection is the soliton in the Liouville coordinate, distorted in $s$ by a known change of
variable, and the relation between its $\kappa_n$ and the evidence changes. This is the user's expectation, with the mechanism. At order $\gamma^4$ the
nested commutators $[bp^2,[bp^2,[bp^2,[bp^2,\zeta]]]]$ bring terms of degree four in $p$: the operator is no longer of second order, and whether its
isospectral flows stay a hierarchy with the record alone evolving is the question of *asymptotic integrability*: a first-order perturbation of KdV can
always be normalised into the hierarchy, and the obstructions appear at second order (Kodama 1985; Kodama and Mikhailov 1996; not read), which here is
$\gamma^4$. The test the user proposes is then well posed, and it is the test of Calogero and Eckhaus (calogeroeckhaus1987, not read) applied to the
operator of the evidence: **script A** (symbolic, `sympy`): $\mathcal L_3$ and the Liouville reduction, the corrected soliton and the corrected
eigenvalue relation; **script B**: $\mathcal L_5$ and the normal form at second order: integrable, or an obstruction. If an obstruction appears, either
the expansion in $\gamma$ is not the one that keeps integrability (the position of Calogero and Eckhaus is about rescalings, and the right rescaling
may couple $\gamma$ and the step), or the game at finite step is integrable only to order $\gamma^2$; either is a result for the paper.

**Results of script A (`check_higher_orders.py`, 12-17).** (1) The symmetric BCH to order 5 on free symbols: order 2 and order 4 vanish, and the
order-3 term is $\tfrac1{12}[B,[B,A]]-\tfrac1{24}[A,[A,B]]$ exactly. (2) With $A=\zeta$, $B=bp^2$:
$\mathcal L_3=\tfrac{b^2}{3}\,p\,\zeta''\,p+\tfrac{b}{12}\big(b\,\zeta''''-\zeta'^2\big)$, a Sturm–Liouville operator, as expected: **the game at finite
step is integrable to order $\gamma^2$** (Liouville transformation, then KdV). (3) $\mathcal L_5$ has degree four in $p$, with the coefficient of $p^4$
equal to $-\tfrac{b^4}{45}\zeta''''$: at order $\gamma^4$ the operator is no longer of second order. (4) On a one-soliton record,
$\zeta=2\kappa^2\,\mathrm{sech}^2\kappa s$, $b=1$, the largest eigenvalue of $\log\mathcal S/\gamma$ on a spectral grid differs from that of $p^2+\zeta$
by $+1.6\times10^{-4}$ at $\gamma=0.04$, with the ratio $3.99$, $3.95$, $3.83$ when $\gamma$ doubles ($O(\gamma^2)$), and from that of
$p^2+\zeta+\gamma^2\mathcal L_3$ by $-1.1\times10^{-6}$, with the ratios $15.98$, $15.98$, $16.36$ ($O(\gamma^4)$). (5) The first correction to the
evidence of a record without reflection, by first-order perturbation theory with $\psi_0=\mathrm{sech}\,\kappa s$:
$$\lambda_0=\kappa^2+\frac{32}{315}\,\gamma^2\kappa^6+O(\gamma^4),\qquad\text{i.e.}\quad \ln\Lambda_0=D\kappa^2\Big(1+\tfrac{32}{315}(D\kappa^2)^2\Big)+O(D^5)$$
with $D=\gamma b$; numerically $0.1015$ against $32/315=0.1016$. This is the user's "same soliton, different eigenvalue evolution", with the number.

**Script B, made precise by A.** $\log\mathcal S$ is symmetric (so is $\mathcal S$), hence each $\mathcal L_{2k+1}$ is symmetric, and a symmetric
operator of degree four has the form $p^2fp^2+pgp+h$, so that its $p^3$ coefficient is $2f'$. The question "is the game integrable at order
$\gamma^4$" is then: is there a *local* near-identity conjugation $e^{\gamma^4W}$, $W$ a differential operator whose coefficients are differential
polynomials in $\zeta$, that brings $\mathcal L+\gamma^2\mathcal L_3+\gamma^4\mathcal L_5$ back to degree two, after which the Liouville transformation
gives a Schrödinger operator and the isospectral flows are the KdV hierarchy in the transformed variables (a near-identity local transformation to the
hierarchy is the normal form of Kodama; an obstruction is a coefficient that is not a total derivative, tested by the Euler operator). The conditions
fall degree by degree: at degree 4, $2w_3'=-c_4$ with $c_4=-\tfrac{b^4}{45}\zeta''''$, a total derivative; at degree 3, $c_3-w_3''-2w_2'=0$ with
$c_3=2c_4'$ by symmetry, again a total derivative; so **no obstruction at $\gamma^4$ is expected**, and the first place where one can appear is
$\gamma^6$ (the operator of degree six, with the conjugation by $W$ acting on $\mathcal L_3$). Script B: the BCH to order 7, the reduction at $\gamma^4$
and at $\gamma^6$, the Euler-operator test at each degree.

**Results of script C (`check_field_equation_1d.py`, 12-17).** A held record (a bump) on a periodic lattice of 64 sites, seen through a frame that
walks with the lattice kernel $K_D(\Delta)\propto e^{-\Delta^2/4D}$, $D_{\rm true}=1$, in a white background of variance $0.25$, 400 samples; the
evidence by the forward recursion on the 64 frame states, exactly. (1) Hellmann–Feynman along the stream holds to six figures: $d\ln p/dD$ as the
posterior average of $\partial\ln K_D/\partial D$ over the pair marginals equals the finite difference of the evidence ($+94.9077$ against $+94.9081$ at
$D=0.5$, $-30.0619$ against $-30.0619$ at $D=2$). (2) At the maximiser $\hat D=0.9125$, $\langle\Delta^2\rangle_{\rm posterior}=1.8249=\langle\Delta^2\rangle_{K_{\hat D}}$:
the mean square step of the posterior equals that of the kernel itself. This is the weak field equation of the one-parameter law: **the stress of the
posterior sources the coefficient of $p^2$, balanced by the kernel's own term**, the normalisation of the diffusion, which is the complexity of the law.
(3) $\hat D=0.91$ against $D_{\rm true}=1$; the realised walk had mean square step $1.93$ (against $2.0$ expected), and the posterior holds the frame at the
true site with probability $0.40$ on average; the gap between $\hat D$ and $D_{\rm true}$ is the finite stream.

**Results of script B (`check_reduction_to_second_order.py`, 12-17).** The BCH on free symbols to order 7; the tops of $\mathcal L_3,\mathcal L_5,\mathcal L_7$
are $\zeta''/3$, $-\zeta''''/45$, $2\zeta^{(6)}/945$, which are the coefficients of $\tfrac x2\coth\tfrac x2=1+\tfrac{x^2}{12}-\tfrac{x^4}{720}+\tfrac{x^6}{30240}-\dots$
times $4^m$ (the part of the symmetric BCH linear in $\zeta$ is $\tfrac{\mathrm{ad}_B}{2}\coth\tfrac{\mathrm{ad}_B}{2}\,\zeta$), so the series is right; every
$\mathcal L_{2m+1}$ is symmetric, the even orders vanish. **Order $\gamma^4$: the reduction works.** $W_4=$ the anti-symmetric part of $-\tfrac{\zeta'''}{90}p^3$,
i.e. $-\tfrac{\zeta'''}{90}p^3-\tfrac{\zeta''''}{60}p^2-\tfrac{\zeta^{(5)}}{60}p-\tfrac{\zeta^{(6)}}{180}$, local and unique (weight 8; the degree-1 freedom does
not reach the degrees that matter), and the reduced second-order operator at $\gamma^4$ is
$$R_4=\frac{2\zeta'\zeta'''+8\zeta''^2+\zeta^{(6)}}{60}\,p^2+\frac{2\zeta'\zeta''''+18\zeta''\zeta'''+\zeta^{(7)}}{60}\,p-\frac{4\zeta'^2\zeta''-20\zeta''\zeta''''-16\zeta'''^2-\zeta^{(8)}}{240},$$
symmetric ($f_1=f_2'$). Checked numerically on the one-soliton record: the eigenvalue of $\log\mathcal S/\gamma$ against that of
$p^2+\zeta+\gamma^2\mathcal L_3+\gamma^4R_4$ differs by $-1.3\times10^{-8}$ at $\gamma=0.04$, with ratios $67$, $77$, $110$ as $\gamma$ doubles ($64$ for $O(\gamma^6)$,
the larger ratios at larger $\gamma$ being the next order): **the finite-step game is integrable to order $\gamma^4$**, with explicit local transformations.
**Order $\gamma^6$: an obstruction.** After the degree-6 top is removed ($w_5=\zeta^{(5)}/945$), the top coefficient of the degree-4 residual is
$$-\frac{20\,\zeta'\zeta^{(5)}+82\,\zeta''\zeta''''+57\,\zeta'''^2+10\,\zeta^{(8)}}{1890},$$
whose Euler operator is $-\zeta^{(6)}/189\neq0$: it is not a total derivative, so no *local* $W_6$ brings the operator back to second order. The freedom
of the conjugation does not help: by weight homogeneity $W_4$ is unique above degree 1, constants in $W$ are excluded by the weights, and every
$c$-dependent contribution to this coefficient is exact. **So the induction the user proposed stops at its second step**, with the obstruction in
closed form: the operator of the evidence at finite step is, to order $\gamma^4$, a Sturm–Liouville operator in disguise, and at order $\gamma^6$ it leaves
that class in the local sense, by the quadratic terms above. What is still open, and is the last test in this direction: the *direct* existence of a
local isospectral flow on the family (a local $M$ and a local $\zeta_a$ in the Lax equation, without asking for a conjugation to second order); the
conjugation is sufficient, and I believe it is necessary, but have not proved it. Physically the picture is the kicked system (the symmetric product
$e^{\zeta/2}e^{p^2}e^{\zeta/2}$ is a Floquet operator with imaginary time): near-integrable at small kicks to a high order, and not beyond.
**For the manuscript's 1D game:** the small-step expansion of Eq. 10 can be carried to order $\gamma^4$ exactly within the soliton machinery, with
$\mathcal L_3$ and $R_4$ explicit and the soliton's evidence corrected by $\tfrac{32}{315}\gamma^2\kappa^6$; the step need not be small, only $\gamma^6$ small.

**Results of script D (`check_finite_step_soliton.py`, 12-17): the records without reflection exist at finite step.** The scattering of the
finite-step operator $\mathcal S=e^{\gamma\zeta/2}e^{\gamma p^2}e^{\gamma\zeta/2}$ on the line is computed exactly (the plane waves and their smooth
cutoffs under the Gaussian kernel are analytic, an erfc of complex argument; only a localized unknown is discretised, so every quadrature is over a
decaying function; checks: $R=0$, $T=1$ for $\zeta=0$ to machine precision, $|R|^2+|T|^2=1$ to $10^{-9}$, residual $10^{-9}$). *Part 1, the series.*
The corrected shapes come order by order from the Liouville map of the reduced operators of script B, $\zeta=\zeta_0+\gamma^2\zeta_2+\gamma^4\zeta_4$ with
$\zeta_0=2\kappa^2\mathrm{sech}^2\kappa s$:
$$\zeta_2=-\frac{\zeta_0'^2}{12},\qquad \zeta_4=\zeta_0'\,y_4+(\text{a local differential polynomial in }\zeta_0),\quad y_4=\int_0^s\Big[-\tfrac b2+\tfrac38a^2\Big]ds,$$
$a=\zeta_0''/3$, $b=\zeta_2''/3+(2\zeta_0'\zeta_0'''+8\zeta_0''^2+\zeta_0^{(6)})/60$, $y_4$ the nonlocal part of the Liouville coordinate (a reciprocal
transformation, as between KdV and Camassa–Holm). The reflection $|R(1)|$ at $\gamma=0.05,0.1,0.2$: soliton $1.7\times10^{-4}$, $6.9\times10^{-4}$,
$2.7\times10^{-3}$ (ratios $4.0$, $4.0$: $O(\gamma^2)$); order $\gamma^2$: $2.3\times10^{-7}$, $3.6\times10^{-6}$, $5.4\times10^{-5}$ (ratios $15.4$, $15.0$:
$O(\gamma^4)$); order $\gamma^4$: $4.7\times10^{-9}$, $1.1\times10^{-7}$, $5.9\times10^{-6}$ (ratios $24$, $53$: $O(\gamma^6)$, the first ratio at the solver's
floor). The bound level, $\kappa^2(1+0.000253)$ for the soliton at $\gamma=0.05$, is restored to $\kappa^2$ to six figures by $\zeta_2$ alone: the shape
$\zeta_0-\gamma^2\zeta_0'^2/12$ is the finite-step soliton to that order, with its evidence exactly $\gamma\kappa^2$. The series is asymptotic: the $\gamma^4$
term of the potential is not small pointwise beyond $\gamma\approx0.3$ (the eighth derivative of $\mathrm{sech}^2$ at the origin is $1.6\times10^4$), which
is also why script B's $\gamma^4$ correction stopped helping at $\gamma=0.32$. *Part 2, the exact record.* Gauss–Newton on $R(k_j)=0$ at twelve $k_j$ with
the bound level held at $\kappa^2$, the record parametrised as the $\gamma^2$ shape plus $\mathrm{sech}^2\kappa s\sum_{m<10}c_m\tanh^{2m}\kappa s$. At
$\gamma=0.4$ (the frame moves $\sqrt{2D}=0.9$ per sample, the record's width being $1/\kappa=1$): $|R|$ from $3\times10^{-3}$ to $5\times10^{-8}$ at every
$k$, the bound level $\kappa^2$ to eight figures; the exact record is within $2.9\times10^{-2}$ of the soliton and $2.2\times10^{-3}$ of the $\gamma^2$ shape
($\zeta(1)=0.8197$ against the soliton's $0.8400$). At $\gamma=0.8$ (the frame moves $1.26$ per sample, more than the record's width): $|R|$ from
$3.3\times10^{-2}$ to $1\times10^{-6}$ (the ten-function basis is the limit), the bound level $\kappa^2$; the record within $0.10$ of the soliton
($\zeta(1)=0.771$). **So:** the record without reflection, fixed by its invariant and its place, exists at finite step, well beyond the small-step
limit and beyond the range of the series, and the series gives it in closed form to $\gamma^4$. This is what the game needs; the obstruction of script B
concerns only the local flows between such records. The circle (the cnoidal record of a turn, the one-gap record of $\mathcal S$) is the same computation
with Bloch boundary conditions, left for when the turn's game is coded.

### 11.3 For the code

- `Algebra::symmetries(const PolynomialOperator& law, int degree, bool weak=false)`: the Lie algebra of the first-order operators with polynomial
  coefficients up to `degree` that commute with the law (weak: $[X,L]=cL$, $c$ a polynomial): the null space of a linear map on the coefficients
  (`torch::linalg`), returned as `Concept`s, then closed and checked by the existing `close()`, `invariants()`. The letters from the Casimir. Test
  ladder: $\Delta$ in 2D $\to\{p_x,p_y,J\}$ (weak: $+D$ and the two special conformal fields, the polynomial degree bounding the infinite conformal
  algebra of the plane); the Helmholtz law $\Delta+k^2\to e(2)$ only; the Laplacian of the sphere $\to\mathfrak{so}(3)$; a quadratic law with
  variable coefficients $\to$ its Killing fields, counted against $n(n+1)/2$. This is the first new method of `Algebra` after the user's review.
- The one-parameter "field equation" test (11.1e): the 1D game of 3.1 with $D$ unknown; the stationary $D$ of the evidence in its
  accuracy–complexity form; check $\langle p^2\rangle_{\rm posterior}$ against the gradient of the complexity term. A script before a class.
- `Implementation`: the straightened chart of a letter as the natural grid of its pure-state game (the flow box), the change of chart between letters
  as a finite map; one exact 1D solution reused for every letter, the differences in the functions that map the chart to the lattice (the user's
  "bases rather than coordinates"). Periodic letters (turns) as the game on a circle.
- The solver of the game (`Game`/`Closure`): a second-order method, trust region, with the gradient exact from Eq. 9 (Hellmann–Feynman) and the
  Hessian by autograd through the eigen-solve or by second-order perturbation; the unknowns are few, so this is cheap (the user, 12-17).

### 11.4 The prior of the record as a Gibbs density in its invariants (the user, 12-17, 15:00)

The user's point: if the prior of the held record is constrained by the invariants of the hierarchy, the unbiased guess makes it a Gibbs density in them, and the
integral over the record is no longer a functional integral but an integral over a few numbers, with the record in closed form: discrete, analytic, no numerical
error. **The count.** On the records without reflection the invariants are not independent: every one is a power sum of the $\kappa_n$, $I_1=\int u=4\sum\kappa_n$,
$I_2=\int u^2=\frac{16}3\sum\kappa_n^3$, $I_3=\int(u^3-u'^2/2)=\frac{32}5\sum\kappa_n^5$ ($u=\ell/D$), so a record with $N$ structures has $N$ independent invariants,
which determine the $\kappa_n$, and the places carry none. Script `check_record_invariants.py`: two solitons, $\kappa=1,0.6$, overlapping or eleven widths apart, the
three invariants equal the power sums to six figures in both cases; from $I_1,I_2$ the $\kappa$'s come back exactly and $I_3$ is then fixed. **So:** the unbiased
density of such records given the expected invariants is uniform in the places and $\propto\exp(-\sum_n\beta_nP_n(\kappa))$ in the power sums, $N$ multipliers for
$N$ structures, and the integral over the held record in $\ell$ of Eq. 7 is an integral over $2N$ numbers. Noted in red at the closure of 3.2, to be developed with
the game. (Aside: the Gibbs measure of KdV in the literature, $e^{-\beta I_3}$ on functions, is the case without the restriction to reflectionless records; here the
restriction is the user's principle, the record that learns is without reflection, the rest is background.) The closure of 3.2 already estimates the step density
$p_\xi$ and the background $p_e$ nonparametrically (Eq. 16, "with nothing assumed of the form of the two densities"), which answers the question of 14:37 on the
step: the whole shape is estimated; the Gaussian is the special case.

### 11.5 `Algebra::symmetries()` and `Algebra::from_law()`: the letters derived from the law (code, 12-17)

The chain of 11.1(d) in the code. `symmetries(law, degree, weak, tolerance)` returns a basis of the generators $X=\sum_iv_i(x)p_i$ with polynomial coefficients of
degree at most `degree` that commute with the law, or, with `weak`, that obey $[X,L]=c(x)L$ with $c$ a polynomial of degree at most `degree`: the determining equations
of Olver's Chapter 2 for a linear operator, as the null space of the linear map $X\mapsto[X,L]$ (and $(X,c)\mapsto[X,L]-cL$) on the coefficients, with the exact product
of `PolynomialOperator`; each generator scaled to a largest coefficient of one and cleaned; `from_law` returns the basis as an `Algebra` with the names `X1, X2, …`
(it throws when there is none). The symmetries of an operator close under the commutator, so the result is a Lie algebra. **Test G13** (`test_Algebra`, all checks
pass with g++ and clang++, Doxygen clean): the Laplacian of the plane, degree 1 → three letters, which are $p_x$, $p_y$, $J$, closing, with the Laplacian their invariant;
degree 2 → still three (flat: $n(n+1)/2=3$); weak, degree 1 → four, the dilation joining; weak, degree 2 → six, the conformal fields of the plane up to degree two,
closing; Helmholtz $\Delta+1$, weak → the three motions only; the Laplacian of the sphere in the stereographic chart, $\frac14(1+r^2)^2\Delta$, degree 2 → three, closing, the
form of Killing negative definite ($so(3)$); weak → still three, because the multiplier of the plane's translations and special conformal fields is rational in this
chart, $4x/(1+r^2)$, and the multiplier is sought polynomial (a limit of the search, noted in the header); the Laplacian of the half plane, $y^2\Delta$, degree 2 → three
with the signature $(2,1)$ of Killing ($sl(2,\mathbb R)$); $(1+x^2y^2)\Delta$, degree 3 → none; the Laplacian of space, degree 1 → six, $e(3)$, the most for $n=3$, closing,
with the invariants $1$ and $\Delta$ up to degree 2. **So:** given the law, the letters come out, with their algebra, in every case of the ladder; the a posteriori is
gone in the code as in the theory. Next in this direction: the law from the data (Prony, `generators_and_laws.md` §4) feeding `from_law`; and the field equation in the
algebra, the law's coefficients sourced by the stress of the posterior (11.1(e)), which needs the game.

## 12. The law and its two algebras: what the sources say (read 12-20 and 12-22)

The brainstorm of 12-20 (`algebra_primer.md` §9) asked where the algebra of a law is sourced and how a law factors. The sources were read on 12-20 and 12-22
(Ore 1933, Stanley 1980, van der Put–Singer 2003 Ch. 1, 2, 4, 5, 11, Singer 2007, Kovacic 1986, Zeilberger 1990; statuses in `references.bib`). What they say,
with what it means for us. Numbers of theorems refer to van der Put–Singer unless said otherwise.

### 12.1 The ring of the law (Ore; Ch. 2)

The letters and laws of 1D live in $k[\partial]$, polynomials in $\partial$ with coefficients in a differential field $k$ (for us $\mathbb C(s)$, or the field of the
chart) and the rule $\partial a=a\partial+a'$; Ore's ring is the general case $xa=\bar ax+a'$ with a conjugation and a derivation, and the differential case is
$\bar a=a$ (Ore p. 482). Facts: the degree of a product is the sum of the degrees; right division with remainder always holds, left division too in the
differential case (Ore Thm. 6, Lemma 2.1); every left ideal is principal (Cor. 2.3); two operators have a unique monic greatest common right divisor (Ore's
cross-cut) and a least common left multiple (Ore's union), the union given by the Euclid chain (Ore Thm. 8, Eq. (21)), with $\deg A+\deg B=\deg[A,B]+\deg(A,B)$
(Ore (24)); the involution $L\mapsto L^*=\sum(-1)^i\partial^ia_i$, the formal adjoint, exchanges left and right (Ex. 2.2), which is the $\dagger$ of
`PolynomialOperator` up to the sign of $p$. **Ore's transform** $B\,A\,B^{-1}:=[A,B]\,B^{-1}$ (Ore (29)) sends $A$ to a similar operator: $A$ and $A_1$ are
similar when $A_1=BAB^{-1}$ with $(A,B)=1$, and then $k[\partial]/k[\partial]A\cong k[\partial]/k[\partial]A_1$ ("of the same type", Ex. 2.12.7(b): $A_1R=SA$ with
$\mathrm{GCRD}(R,A)=1$). If $AB$ is divisible by $C$ then $A$ is divisible by $BCB^{-1}$ (Ore Thm. 11); the transform of a product is the product of the transforms
(Ore Thm. 16).

**Factorisation** (Ore Ch. II, §2.4). Every monic operator is a product of irreducibles; two factorisations have the same number of factors, similar in pairs, and
one is obtained from the other by interchanging factors (Ore Thm. 1; Jordan–Hölder, p. 58): $AB=[A_1,B]=\,(A_1BA_1^{-1})\,A_1$ when $A=BA_1B^{-1}$. The factorisation is
not unique in the commutative sense, and the number of divisors can be infinite (Ore p. 495): over $\mathbb C(z)$, $\partial^2=(\partial+f'/f)(\partial-f'/f)$ for
every monic $f$ of degree $\le1$ (p. 58), the right factor $\partial-f'/f$ being the solution $f$ (the fact checked symbolically on 12-20 for $f=s+c$). An operator is
**completely reducible** when it is the union (LCLM) of irreducibles (Ore Thm. 2; Ex. 2.39), equivalently when any two prime factors can be interchanged (Ore
Thm. 3), and then it has a unique product of maximal completely reducible factors (Ore Thm. 7) and a unique union of mutually prime indecomposables with
replaceable components (Ore Thm. 13, Krull–Schmidt). The **eigenring** $E(L)=\{R:\deg R<n,\ LR=SL\}$ is the ring of endomorphisms of $k[\partial]/k[\partial]L$
(Prop. 2.13); it is $\mathbb C$ when $L$ is irreducible, a product of matrix algebras $\prod M_{n_i}(\mathbb C)$ when $L$ is completely reducible with isotypic
multiplicities $n_i$ (Prop. 2.40), and a reducible $L$ can still have a trivial eigenring (Ex. 2.14: $(\partial+1+z^{-1})(\partial-1)$).

**For us.** The factorisation of the law is the a posteriori of a solution: a right factor $\partial-u$ is a solution $e^{\int u}$; a right factor of degree $d$ is a
$d$-dimensional space of solutions closed under the group (12.2). Ore's similarity is the change of frame at the level of the law (the map between alphabets of §4),
and the interchange of factors is the non-commutative freedom that the commutative picture of "$\prod_i(p_i-\alpha_i)$" lacks: the factors are determined up to
similarity, not as elements. The exact product of `PolynomialOperator` gives the ring; right division, GCRD and LCLM, the transform, and the eigenring (the rational
solutions of $B'=BA-AB$, §12.3) are the operations to add (plan §3a).

### 12.2 The group of the law and where its algebra is sourced (Ch. 1, 5, 11; Singer 2007)

A law $L$ of order $n$ is the same object as a differential module $M=k[\partial]/k[\partial]L$ of dimension $n$ and as a matrix equation $Y'=AY$ with $A$ the
companion matrix, up to a change of basis $\tilde A=B^{-1}AB-B^{-1}B'$ (§1.2; every matrix equation is a scalar one by a cyclic vector, Prop. 2.9). Its
**Picard–Vessiot ring** is the ring generated by a fundamental matrix with no new constants (Def. 1.15; existence and unicity, Prop. 1.20); its **Galois group** $G$
is the group of differential automorphisms of that ring, a linear algebraic group acting on the solution space $V$ ($\dim V=n$), whose Lie algebra is the algebra of
the derivations of the extension that commute with $\partial$ (Thm. 1.27); the transcendence degree of the extension is $\dim G$ (Cor. 1.30); the Galois
correspondence holds between closed subgroups and intermediate differential fields (Prop. 1.34). The elements of the PV ring are exactly the elements with a
finite-dimensional orbit under $G$, equivalently the ones satisfying a linear law over $k$ (Cor. 1.38).

**Where the algebra is sourced (Prop. 1.31, Cor. 1.32, Remark 1.33(2)).** If $A\in\mathfrak h(k)$ for a connected algebraic group $H$ with Lie algebra
$\mathfrak h$, then $G\subset H$ up to conjugation; and over a $C_1$ field such as $\mathbb C(z)$, when $G$ is connected, **the Lie algebra of $G$ is the smallest
algebraic Lie subalgebra $\mathfrak h\subset M_n(\mathbb C)$ such that a gauge-equivalent $\tilde A$ lies in $\mathfrak h(k)$**: the algebra of the law is read off
the law once the law is written in the right frame. The converse construction is the inverse problem: every linear algebraic group over $\mathbb C$ is the group of a
law over $\mathbb C(z)$ (Tretkoff, Thm. 5.12, by a Zariski-dense finitely generated subgroup realised as monodromy, Thm. 5.15), and for a connected semisimple $G$
**the law is written from the letters** (Mitschi–Singer, Thm. 11.30): $Y'=(A_0+A_1z)Y$ with $A_0=\sum_\alpha X_\alpha$ the sum of the root vectors and $A_1$ a Cartan
element with distinct non-zero values on the roots and weights; "the Lie algebra $\mathfrak g$ is generated by $A_0$ and $A_1$", a polynomial $A$ gives a connected
group (Lemma 11.32), and a Chevalley module separates $G$ from its proper subgroups. Example 11.35: $Y'=\begin{pmatrix}z&1\\1&-z\end{pmatrix}Y$ has group $SL_2$.
For regular singular laws the group is the Zariski closure of the monodromy group (Thm. 5.8; locally $\delta-A\sim\delta-C$ with $C$ constant and monodromy
$e^{2\pi iC}$, Thm. 5.1); the law as a connection with values in the algebra and the group as its holonomy is Singer's Thm. 1.6.12 (the Fuchsian form
$\sum_iA_i/(z-\alpha_i)+A_\infty$, $A_i\in\mathfrak g$).

**The two algebras of a law, made precise.** The Galois group acts on the solution space $V$ by constant matrices; its Lie algebra is a subalgebra of
$\mathfrak{gl}(V)$, dimension at most $n^2$, and it is the group of the *superpositions* (the frames of 11.1(c)): the right factors of $L$ are in bijection with the
$G$-invariant subspaces of $V$ and with the submodules of $M$ (Cor. 2.35; Singer's Prop. 1.3.28 with $L_W=\mathrm{wr}(Y,b_1..b_t)/\mathrm{wr}(b_1..b_t)$); exponential
solutions, i.e. rational solutions $u$ of the Riccati equation of $L$, are the $G$-invariant lines (Lemma 4.8, with a character $\chi$ of $G$); $L$ is completely
reducible iff $G$ is reductive (Ex. 2.38); $L$ is solvable in finite terms (Liouvillian) iff $G^0$ is solvable (Thm. 1.43), and some solution is Liouvillian iff
$u=y'/y$ is algebraic over $k$ (Prop. 1.45). The point symmetries of `from_law` (§11.5) are a different algebra, acting on the coordinates and leaving the law
invariant up to a multiplier; the generic law of order $n$, $L(Y)=\mathrm{wr}(Y,y_1,\dots,y_n)/\mathrm{wr}(y_1,\dots,y_n)$, has group $GL_n$ (Ex. 1.35.4), the group
is in $SL_n$ iff the coefficient $a_{n-1}$ is a logarithmic derivative (Ex. 1.35.5), which is the normal form $y''=ry$ of the kicked operator's orders. Second-order
laws over $\mathbb C(z)$ with $G\subset SL_2$: $G$ is triangular, dihedral, finite (tetrahedral, octahedral, icosahedral) or $SL_2$ (Thm. 4.29; Kovacic's four cases),
decided by an algebraic solution of the Riccati equation of degree $1,2,4,6,12$ (the shortest orbit of a line); Liouville's theorem (Ex. 1.36.4): $y''=ry$ with $r$ a
polynomial has group $SL_2$ unless $\deg r$ is even and the Riccati has a solution $v+F'/F$ with $v$ a polynomial of degree $\deg r/2$; Airy, $y''=zy$, has no
Liouvillian solution (Ex. 1.46; Kovacic's case 4), and $\partial^2+p$ with $p$ of odd degree is irreducible (Ex. 4.16, Kovacic's Eisenstein criterion).

**For us.** (i) Remark 1.33(2) is the Galois side of "the algebra from the law": for a law given as a connection $A$, the algebra is the minimal one in which a
frame-equivalent $A$ can be written; `from_law` does the point-symmetry side. (ii) Thm. 11.30 is the user's picture of 12-20 in the sources: the law is a Cartan
letter times the coordinate plus the sum of the raising and lowering letters, and the group of that law is the whole group; the Weyl algebra of `PolynomialOperator`
holds both (the letters as first-order operators, the law as the connection). (iii) The factorisation of the law sorts the solutions by the invariant subspaces of
$G$: no invariant subspace, no factor (Airy; the generic law). (iv) Open, to discuss with the user: how the two algebras are related in our setting — for the law
$p^2-\kappa^2$ the point symmetries are the shifts and the group is the torus $\mathbb C^*$ acting on $e^{\pm\kappa s}$; for the Laplacian of the plane the point
symmetries are $e(2)$ and the Galois side is a partial differential equation, outside the sources read (the differential Galois theory of the book is for ordinary
laws; PDEs need the parameterised or several-derivation theory, Singer's Section 1.7 as a start).

### 12.3 The algorithms (Ch. 4; Kovacic)

Rational solutions of $L$: the denominator's places are among the poles of the coefficients, the exponent at each place $q$ a negative integer root of the indicial
polynomial of $L$ at $q$, the degree of the numerator from the indicial polynomial at $\infty$, then linear algebra (Prop. 4.1). Exponential solutions = rational
solutions of the Riccati equation $R(u)=0$ ($y=e^{\int u}$, $P_{i+1}=P_i'+uP_i$), of the form $u=P'/P+Q+R/S$ with the zeros of $S$ singular and those of $P$ regular
(4.3): the principal parts at the singular points from the Newton polygon, the gluing by a polynomial (Prop. 4.9, Beke). Right factors of degree $d$: a
$d$-dimensional submodule $N$ gives the 1-dimensional submodule $\Lambda^dN$ of $\Lambda^dM$ generated by a decomposable vector (Plücker relations), so Beke's
algorithm finds the exponential solutions of the exterior power and keeps the decomposable ones (§4.2.1). The eigenring method: the rational solutions $B$ of
$B'=BA-AB$ (the matrices commuting with $\frac d{dz}+A$), the minimal polynomial $I(T)$ of $B$, and $\ker(B-c)$ a submodule for a root $c$; idempotents give the
direct decompositions; it finds every factor of a completely reducible $L$ (§4.2.2). Liouvillian solutions: $u=y'/y$ algebraic of degree $\le I(n)$ by Jordan's
theorem on finite linear groups (Prop. 4.19), found as exponential solutions of the symmetric powers $\mathrm{Sym}^m(L)$, whose solutions are the products of $m$
solutions of $L$ (Prop. 4.24); for order two, $\mathrm{Sym}^n(L)$ has order $n+1$ with the recurrence $L_{i+1}=\partial L_i+iaL_i+i(n-i+1)bL_{i-1}$ (Prop. 4.26), and
Kovacic's algorithm tries $n=1,2,4,6,12$ with his necessary conditions on the orders of the poles of $r$ (case 1: even orders or 1, at $\infty$ even or $>2$; case 2:
a pole of order 2 or odd $>2$; case 3: orders $\le2$), the exponents at the poles, and a polynomial $P$ of degree $d$ by undetermined coefficients (Kovacic
§§2–5). All of this is on $\mathbb C(z)$ with exact arithmetic; our records are not rational in $s$ (12.4), so the use for the code is the structure (right division,
the Riccati form of a right factor, the eigenring), not the algorithms as they stand.

### 12.4 Holonomic functions (Stanley; Zeilberger)

A power series is D-finite when it and its derivatives span a finite-dimensional space over $\mathbb C(x)$, equivalently when it satisfies a linear ODE with
polynomial coefficients, equivalently when its coefficients are P-recursive (Stanley Thm. 1.2, 1.5); in several variables, holonomic when the Weyl-algebra module
$A_n/I_f$ has the least dimension $n$ (Zeilberger §2.4, Bernstein's inequality), the same as D-finite in one variable. The class is closed under sum, product
(Stanley Thm. 2.3), Hadamard product (Thm. 2.10), derivative, integral, evaluation, summation and convolution (Zeilberger Props. 3.1–3.5; the sum or integral of a
holonomic function is holonomic, by elimination of the summed variable), and composition with an *algebraic* inner function (Stanley Thm. 2.7); it contains the
algebraic functions (Thm. 2.1), $e^x$, $\sin$, $\log(1+x)$, $\sum n!x^n$, Bessel, hypergeometric, the orthogonal polynomials; it is **not** closed under reciprocal
($\sec x$, Ex. 2.5), square root or composition of two D-finite functions (Ex. 2.6), or compositional inverse ($\tan^{-1}$ vs $\tan$); a D-finite function continues
analytically outside the zeros of the leading coefficient, so a function with infinitely many poles ($\sec$, $\tan$) or a natural boundary (the partition
generating function) is not D-finite (§4(a)).

**For us.** The general law $L(s,p)F=0$ of the brainstorm annihilates exactly the D-finite functions, and the limit $n\to\infty$ is where the class ends. A point
to settle with the user: the reflectionless records of the 1D game, $\ell=2\kappa^2D\,\mathrm{sech}^2(\kappa s)$, have infinitely many poles on the imaginary axis,
so they are **not** D-finite in $s$, and neither is the law $p^2-\ell(s)$ an operator with polynomial coefficients in $s$, nor are its solutions D-finite in $s$
(they carry $\tanh\kappa s$, with the same poles). In the straightened coordinate $t=\tanh\kappa s$ everything is holonomic: $\mathrm{sech}^2=1-t^2$ is a polynomial,
$p_s=\kappa(1-t^2)p_t$, and the law $-p_s^2-2\kappa^2\mathrm{sech}^2\kappa s-E$ becomes $-\kappa^2(1-t^2)\big[\frac d{dt}(1-t^2)\frac d{dt}+2-\frac{m^2}{1-t^2}\big]$ with $m^2=-E/\kappa^2$, the associated Legendre equation with $\nu=1$ (checked symbolically, 12-22; the bound state $E=-\kappa^2$ is $m=1$, $\mathrm{sech}\,\kappa s=\sqrt{1-t^2}=P_1^1$), whose solutions are the Legendre functions, D-finite in $t$. So the
holonomic class is a statement about the chart: the record and the law of the 1D game are in it in the chart in which the concept is a shift, not in the chart in
which it is written at first; the class is closed under algebraic changes of coordinate only (Stanley Thm. 2.7), and $\tanh$ is not algebraic in $s$. This fits
§11.1(a), and it says which coordinate the general law $L(s,p)$ should be written in.
