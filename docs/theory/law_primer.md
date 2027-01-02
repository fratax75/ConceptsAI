# A primer on the law and its two algebras

*Written 2026-12-22, from the reading of Ore 1933, Stanley 1980, van der Put–Singer 2003 (Ch. 1, 2, 4, 5, 11, App. D), Singer 2007, Kovacic 1986 and Zeilberger
1990 (statuses in `paper/references.bib`; the results as read in `algebra.md` §12). To be gone through point by point with the user, who is not of this
field: each point has a small primer in it, a worked example on two laws we carry throughout, and what it means for us. The user's questions go in
place, under the point they concern, as "**Question (user, date).** … **Answer.**", as in `algebra_primer.md`. Every number and claim marked "(check)"
is produced by `check_law_primer.py` (results in `check_law_primer_results.txt`) or by `check_law_primer_symmetries.cpp` (the code's `symmetries()`).
Theorem numbers refer to van der Put–Singer unless said otherwise. Nothing here changes the code or the paper yet: the point of the primer is to settle
the starting point first.*

## 0. The foundation: the transformer, its letters, and the reduction to one coordinate

*Revised 12-25 and 12-27 after the user's questions (recorded at the end of this section); rewritten 12-27 after his statement of the proposition:
what is learned is a flow, not a scalar function; the practical steps of 0.3 worked 12-29 (checks 0g, 0h, figure); 0.2 (vii), the Casimir and not its values, 01-01; 0.2 (viii), the two spectra of a record, and 0.1's mixtures deferred to §5–§6, 01-02; 0.3 step 2 and (a), (b) revised on the user's questions, 01-02; 0.2 (ix), the conformal ladder, 01-02. Written to be the base of the theory in the paper. Notation: $s$ is the parameter of a flow, as in
the paper; after straightening it is also the coordinate along the letter, which is why one symbol serves.*

### 0.1 The proposition: what is learned is a transformer

The data are **records** $\mathbf x$, continuous fields on $N$ coordinates (an image is the map from the pixel coordinates to the intensities; the
theory is analogue throughout and becomes discrete only in numerics, when the measurement does). What is learned is a **function of the record**,
as in Section 2 of the paper, and it is implemented as a **flow**: a transformer that carries every record to a record of the same dimension,
$$\Psi(s,\mathbf x)=e^{sQ_{\mathrm{tot}}}\,\mathbf x,\qquad Q_{\mathrm{tot}}=\mathbf v(\mathbf x)\cdot\mathbf p,\quad \mathbf p=(\partial_1,\dots,\partial_N),$$
in Olver's form: an infinitesimal generator, a vector field with $N$ component functions, exponentiated. The **unknown of the problem is
$\mathbf v(\mathbf x)$**; the flow of $Q_{\mathrm{tot}}$ generates the orbits of the records, an infinite set, and the parameter $s$ — the **frame**, in the
paper's sense, the parameters $(s_1,\dots,s_k)$ of 0.2 — is what the game fixes. There is no scalar "function to learn" $F(\mathbf x)$ in this
theory, and the earlier text of this primer that spoke of frames as scalar functions came from the practice of networks, where data change
dimension at every block and are samples $x_i\mapsto y_j$ on a grid with no field behind them; here every object is a transformation that keeps the
dimension of the stream, and the only scalar functions that appear are **probabilities**: the densities of the game (the record $\ell$ of 3.1, the
posterior), which project. The paper's notation $x_i$, $y_j$ follows the networks' and is to be revised with the rest.

Three facts about the flow, to state in the paper. (i) **It is reversible**: $e^{-sQ}$ undoes $e^{sQ}$, on points and on functions, for every
letter including the dilation ($e^{s\,x\partial_x}x=e^sx$, invertible for every finite $s$); the one caveat is the domain: the flow of a letter exists
for all $s$ when the field is *complete* (the shift, the dilation, every field on a compact space such as the turn on the circle), and only for $s$
small enough when it is not (the Möbius flow $x\mapsto x/(1-sx)$ of $x^2\partial_x$ leaves the line at $s=1/x$, check 0b); on the space of functions
$e^{sQ}$ is an invertible operator wherever the flow exists. This is why the algebra can be played with: the games go back. (ii) **Dimension is
kept**: a pure system transforms its records into records of the same size; the reduction of dimension one sees in data is, in this theory, the
mark of a *mixed* state — records observed on a background that does not learn — and the system is a composition of pure states of fixed size, so
that the whole transformation theory built on letters that keep the dimension holds (the user's position, to be carried as the proposition of the
paper). (iii) **Points and functions are dual**: the flow $\Psi$ on points and the operator $e^{sQ}$ on functions of $\mathbf x$ ($f\mapsto f\circ\Psi$)
are the same letters in two pictures (the kicked map and the step $S$ of 3.1 are the two faces of one game); the theory is written on the operator
side, where the letters compose linearly, and read on the point side, where the records move. Choosing a basis of functions — matrices, as networks
do — fixes a representation and loses the analytic core; it is done last, in numerics (`implementation`).

**Several pure states together (user, 12-27, 01-02): deferred to §5–§6.** The problem is to find the **held record**, the same record always,
which the transformer $e^{s(t)Q_{\rm tot}}$ moves along its orbit and the game aligns to the data each time, with no label known in advance. What
"several pure states together" is, the user's working statement of 12-27 had as a mixture by a density of records, with any reduction of dimension
made by a density and never by a transformation, to be implemented after the pure game. The two algebras of a law (§6) are where the answer is
to be studied: the point symmetries, the frames, which `from_law` computes and the pure game uses; and the Galois group of the law, the linear
transformations of the solution space that keep every algebraic relation among the solutions — a superposition of solutions is a point of the
solution space, moved by the Galois algebra and not by the frames, and the law sources it. The user takes this up when he reaches §5.

### 0.2 The algebra of letters

The generator is expanded into **letters**: a finite set $Q_1,\dots,Q_k$ of vector fields, each a basic concept, closed under the commutator,
$[Q_a,Q_b]=f_{ab}{}^cQ_c$ (a Lie algebra, `Algebra`; `algebra_primer.md`), and the flow of $Q_{\mathrm{tot}}$ is written as a product of their flows,
$$e^{sQ_{\mathrm{tot}}}=e^{s_1Q_1}\,e^{s_2Q_2}\cdots e^{s_kQ_k},$$
which is possible exactly when $Q_{\mathrm{tot}}$ lies in the algebra they span: near the identity every element of the group is such a product
(canonical coordinates of the second kind), and conversely a product of flows of letters is the flow of one element of the algebra (Baker–Campbell–
Hausdorff; `algebra.md`, the symmetric BCH of 3.1). So **$Q_{\mathrm{tot}}$ is a concept, expressed in letters**, and the parameters $(s_1,\dots,s_k)$
are the frame. That the product is a word, a sentence, or a book — how the letters are organised into higher structures — is not known yet; what
is certain is that it is a combination of letters, and the organisation is left to later sections. Two things fix the letters:

- **The law.** The algebra has Casimirs, elements commuting with every letter; a Casimir with a value is the **law**, $L=C(Q)-c$, an element of the
  ring $k[\partial_1,\dots,\partial_N]$ of partial differential operators (App. D Def. D.2; polynomial coefficients in `PolynomialOperator`) that every
  letter leaves invariant, $[Q_a,L]=0$. The letters of a given law are the solutions of its **determining system** (Olver Ch. 2; `from_law`): a
  vector field $\mathbf v\cdot\mathbf p$ is a letter when $[\mathbf v\cdot\mathbf p,L]=cL$, and collecting the coefficients of the derivatives gives linear
  partial differential equations for the components $v_i$ and the multiplier $c$ — the **vector law** that fixes the vector-valued unknown of 0.1.
  Worked (check 0d), for the Helmholtz law of the plane and $\mathbf v=(a,b)$:
  $$c=-2a_x=-2b_y,\qquad a_y+b_x=0,\qquad \Delta a=\Delta b=0,\qquad \kappa^2c=0,$$
  the conformal Killing equations with harmonic components, $c=0$ as soon as $\kappa\neq0$; its polynomial solutions of degree $\le1$ are the two
  shifts and the turn, $e(2)$. The system is overdetermined and of **finite rank** — for a law of order two the letters are fixed by their value and
  first derivatives at a point, at most $N(N+1)/2$ of them (the Killing bound, `algebra.md` §11) — a linear differential ideal of finite linear
  dimension in the unknowns $v_1,\dots,v_N$ (Kolchin, Remark D.6.2), to which the Picard–Vessiot theory of Appendix D applies; `from_law` finds its
  *rational* solutions (polynomial, in the chart), the case the algorithms of App. D treat (`algebra.md` §11.5: the plane's Laplacian three letters,
  weak four; the sphere's and the half plane's three; the Laplacian of space six). The scalar law $L$, by contrast, has an **infinite-dimensional**
  solution space in $N\ge2$ coordinates (the left ideals of the ring are not principal, App. D Def. D.4: all plane waves of one $\kappa$): it does not
  fix a function, it fixes the letters, through the vector law, and the letters fix it back as their Casimir.
- **The rules of the stream** (`from_rule`): letters read directly from the transformations the stream shows, their commutators closed into an
  algebra, and the law as the Casimir of that algebra. The two routes meet in the law: the algebra determines its Casimir, the Casimir its algebra
  (§4–§5, the weak master equation).

**Casimirs, values and languages (the user's questions of 12-27, answered here).**

(i) *One letter, several values.* The laws of a single letter — the shift $p$, an abelian algebra, every element of which is a Casimir — are the
polynomials in $p$ with constant coefficients, and their values are the **spectrum** of the letter: the modes $e^{\pm i\kappa s}$ of $p^2+\kappa^2$,
and the harmonic analysis of a density along the letter is the spectral theory of its Casimirs (the Fourier transform for the shift, the Fourier
series for the turn, the Mellin transform for the dilation). A superposition of harmonics of different values $\kappa_1,\dots,\kappa_n$ is annihilated
not by one Casimir at one value but by their **LCLM**, Ore's union, $\prod_k(p^2+\kappa_k^2)$ (constant coefficients commute, so the union is the
product; order $2n$, completely reducible, group a torus): check 0e, $(p^2+1)(p^2+4)$ annihilates $e^{is}+3e^{2is}$ and each factor divides it on the
right. One value can be scaled to $1$ by $s\to\kappa s$; the *ratios* of several values cannot, they are the content. On the point side the repeated
letter collapses, $e^{s_1p}e^{s_2p}=e^{(s_1+s_2)p}$: the frame of an abelian algebra is one parameter per letter, and the values $\kappa_k$ are not
frame parameters but the labels of the modes. So the user's picture is right with that correction: the fields of physics and engineering are
represented along one letter by the spectrum of its Casimirs, and the law of a superposition is the union of the laws of its parts (the degree count
of Ore (24): the order of the union is the sum of the orders when the laws share no solution).

(ii) *Several Casimirs of one algebra.* The Casimirs of an algebra are polynomials in its **letters** (elements of its enveloping algebra: $p^2$
and $\mathbf p\cdot\mathbf J$ for $e(3)$), so they share one set of letters; more Casimirs do not give more letters, they give more **labels** of the
representation that the law fixes (a mass and a helicity, a Casimir value for each; `algebra.md` §6, the rank), i.e. more parameters the game fits.
*Different algebras* (different structure constants: $e(2)$, $so(3)$, $sl(2,\mathbb R)$ for the plane, the sphere, the half plane) have different
letters, different Casimirs, different laws and different families of modes (plane waves, spherical harmonics, …): these are the different
**languages**, each with its laws, each dense for approximation, each exact for its own flows. The remark that this is why there are many
languages, each able to fit the game with its own laws, is recorded as the user's conjecture.

(iii) *Mixing algebras, and the best expansion.* Letters of several algebras can be combined: the expansion of 0.2 then lives in the algebra
**generated** by their union under the commutator (the closure, `Algebra::close()`), which can be much larger than the parts (the shifts, the turn
and the dilation of the plane close on $4$ letters; adding the inversions gives the conformal algebra, finite in $N\ge3$ and infinite in the plane:
to cite if used). The analogue of choosing the basis with the fewest terms is to choose, **in a fixed chart and up to a fixed degree**, the algebra
with the fewest letters that contains the flow: any single flow is one letter in its own chart (11.1(a)), so the count has meaning only with the
chart and the degree fixed; the Galois form of the same criterion is Prop. 1.31 (§4), the minimal algebra in which the law can be written. The
growth the user describes — minimise the Casimirs, add letters, the same algebra used more and more — is `concepts_algebra_skills_memory_game.md`
§7: the best complete set is a basis adapted to the chain of subalgebras, the abelian part first, then what acts on it, which is also the order in
which a learner can find the letters from the records. Ideas to develop in the code, later: a *dictionary* of letters (the polynomial vector fields
of degree $\le d$ in the chart, grouped by the algebras they close into); a *sparse fit* of $Q_{\rm tot}$ in the dictionary (fewest letters for a
given residual of the game); a *growth rule* (add a letter when the game fails, close, recompute the Casimirs); and the test, approximation error
against number of letters on known flows, which decides whether an expansion better than the adapted basis exists.

(iv) *The game and the law, on the example* (the user's reading of 12-27, made exact). To learn the record $F=\cos s+3\cos2s$ with the shift: the
game uses one letter, $e^{s(t)p}$, and fits the frame $s(t)$ so that $e^{-s(t)p}$ brings each datum back to the **held record** $F(x_0)$ — the game
moves, and only moves; the held record itself is learned by the closure (Eq. 16 of the paper) from the posterior. The **law**,
$(p^2+1)(p^2+4)F=0$, says what the held record is once learned: it lies in a space of dimension four, so that four numbers fix it. The game does
not use the law, and the learner does not find it first (corrected 01-01, (vii)): the law is the spectrum of the held record along the letter, a
reading of the record after the game, when wanted — for constant coefficients linear prediction, Prony's method (check 0f: the values
$\pm1,\pm2$ recovered from twelve samples; Prony 1795, NOT READ, to cite if used), and for the record of the 1D game the invariants $\kappa_n$,
which come out of the spectrum of the operator of the evidence, $\lambda_n=D\kappa_n^2$ (Eq. 12) — a second spectrum of the record, of another
kind than its law's ((viii), 01-02). So: the letters move, the closure holds the record, and the law is what the record's spectrum is called. The reading "the letters
only move, like toys into a moulded shape" is right: in its own chart every letter is an additive move, and the differences between the kinds
(shift, turn, dilation) are seen in the topology of the orbit (the line, the circle, the half line with its fixed point: `algebra.md` §11.1(d), the
two topologies of 3.1) and in the commutators with the other letters (`algebra_primer.md` §6), not in the move itself.

(v) *Curves, orbits, and what an algebra holds* (the user's second reading, with two distinctions). The flow of one letter traces a **curve** in the
space of records, the orbit $e^{sQ}\mathbf x_0$, and its straightened coordinate is the arc length along it: the orbit of a one-parameter group is a
curve all of whose differential invariants are constant (for the Euclidean group of space, a helix: check 0f, curvature $1/(1+c^2)$ and torsion
$c/(1+c^2)$ along the orbit of $J_z+cp_z$, the Frenet–Serret frame moving with the letter; the general statement is Olver's, Ch. 2–3, on invariants
along orbits, to cite after reading). A word with $k$ parameters traces a $k$-dimensional orbit, of dimension at most the number of letters that
move the record (the letters minus the stabiliser). Two numbers must then be kept apart. The **Casimir values** (as many as the rank $K$) label the
*family*, the representation the law fixes; the eigenvalues of a **maximal commuting set** of letters label the *modes* within the family (for
$e(3)$: $\kappa^2$ and the helicity for the family, $k_x,k_y,k_z$ with $k^2=\kappa^2$ for the modes). So "several Casimirs originate the modes" is to be
read as "several Casimirs label the family, and the commuting letters its modes", and the normal-mode picture is right with that: the modes are
the joint eigenfunctions of the commuting letters, their evolution under the letters is trivial (a phase), and different algebras have different
modes because they have different letters. Every algebra works with the same game — along a letter the game is the 1D move of (iv) — and what
differs between algebras is the family of records they hold exactly (plane waves against spherical harmonics) and how their 1D games are glued
(0.3). On **capacity**: it needs a definition before a claim. Two counts are available — the dimension of the family (the modes: $2j+1$ for a
representation of $so(3)$ with Casimir $j(j+1)$, polynomial in the labels by Weyl's dimension formula, from memory, to cite; infinite for the
plane's $e(2)$, the plane waves of one $\kappa$ being labelled by a continuous angle) and the dimension of the orbit (at most the number of letters).
Neither is exponential in $K\cdot D$; an exponential count in a network comes from the depth of compositions, which here would be the *length of
words*, an open question to test, not to state. Recorded as the user's conjecture, with these two counts as what the code can measure first. (The modes of the letter and the invariants of the evidence are two spectra of one record, (viii).)

(vi) *Two routes, the transform of an algebra, and the names of the values* (the user's last round on §0, 12-29). Two routes lead to a learner, and
they differ by what is known. **Prony's route**: the frame is known (samples at known positions $s$), the values of the law are not; a law that
annihilates the samples is fitted — the "labels" of this route are the known positions. **The game's route**: the law is chosen, so its family and
its letters are known, and the frame is not; the game finds it by the continuity of the stream alone, with no position given. The learner of the
paper (Section 3, Eq. 4) is of the second kind in both of its parts: in teaching the sequence has temporal continuity, so that the frames are easy
to follow, and the letters are chosen by the evidence; in practice the game is played with the letters chosen; the values of the law are an
input of neither ((vii), 01-01). On the game's side the factorisation is not seen, and it is nevertheless done: the factors of the law are a
basis of the family $V$ (the modes), the held record is a vector of $V$ and the frame its position on the orbit, so the game works in $V$ without
choosing a basis of it — the point and operator pictures of 0.1 once more. The user's remark is kept: letters that push data in the straightened
coordinate are the clearer picture for text, and the factorisation theory is what makes it exact.

**The transform of an algebra.** The decomposition of a record along one letter is the harmonic analysis of that letter's Casimirs (i): Fourier for
the shift. For an algebra with more letters the same construction is the decomposition of a record over the **orbit of a fixed function under the
group**: for the affine algebra $\{p,\,sp\}$ (shift and dilation, the weak symmetries of the free law $p^2$, check 0b and `symmetries()`) it is the
**wavelet transform** — a mother function shifted and dilated — for the Heisenberg algebra the Gabor transform, for $so(3)$ the spherical harmonics,
for $e(2)$ the plane waves and Bessel functions of 0.3 (the coherent states of square-integrable representations: Grossmann–Morlet–Paul 1985,
Daubechies' lectures, from memory, NOT READ, to read before citing). So the user's question has a yes: the curves the letters trace are the orbits
along which a record is decomposed, and wavelet analysis is the case of the affine algebra, from the algebraic side. In this theory the mother
function is the **held record** and the transform coefficients are the **frame**: the game computes, by alignment, the position of each datum on
the orbit $\{e^{s\cdot Q}F_0\}$, which is the transform of the stream over the orbit of its held record, and the law fixes which family the mother
function is in. (The orbits are plotted in 0.3 (d), figure `law_primer_orbits.png`.)

**The names of the values.** The Galois group of $p^2+w^2$ is the torus $\{\mathrm{diag}(c,c^{-1})\}$, whose compact form is the circle of phases
$c=e^{iwt}$, the image of the shift on the two modes (§2): a continuous periodic orbit, the circle topology of 3.1. A *discrete* cycle (two states,
sleep and eat) is the finite group $\mathbb Z/n$, the Galois group of $y'=\frac{m}{n}\frac ys$ ($\mathbb Z/2$ for $s^{1/2}$, Singer's example, §2): the
group of the law says which of the two the data show. The value $w^2$ of the sine law is a frequency squared; in the paper the name **mass** for a
Casimir value comes from Wigner (the Casimir $p_\mu p^\mu=m^2$ of the Poincaré algebra; `algebra.md`), the classical picture of a circular orbit
whose radius is set by the energy at rate $w$ is the oscillator's phase-space orbit, the same circle seen on points. The user's view is adopted:
**the name of a Casimir value is the name of what the law fixes in its family** (mass and spin for Poincaré, wavenumber for $e(2)$, $j$ for $so(3)$),
and the names relate to the structure of the algebra, not to the data. The pipeline, as now written: stream → the Casimir, i.e. the algebra, by the
evidence (Eq. 4, the minimisation of surprise, with the count of concepts $L_n$; for a machine the criteria of (iii) can be added; the mechanism
to be made precise, (vii)) → the letters by the determining system, and the Galois group of the 1D law along each letter → the game for the
frames and the alignment; the values of the Casimir, when wanted, read from the held record. Capacity (the spacing of the orbits and what can
be encoded on them) is left for later, at the user's request.

(vii) *The two parts of the learner: the Casimir, not its values* (the user's point of 01-01). To play the game one needs a set of letters
and nothing else: the frames $s_k(t)$ are found by alignment, the held record by the closure (Eq. 16) from the posterior, and $e^{s_kQ_k}$ moves
any record whatever its spectrum — a general record is a superposition over all values of the Casimir (an image, over all $\kappa$ of
$\Delta$), and a law with a value annihilates one sector of it only. So the values of the law are not an input of the game, and the first part of
the learner has to fix the **alphabet**, i.e. the Casimir. What a Casimir fixes with and without its value, a fact of the determining system:
the strict letters do not see the value, $[X,C-c]=[X,C]$; the weak ones do, since $[X,C]=\lambda C$ gives $[X,C-c]=\lambda(C-c)+\lambda c$, so a
value $c\neq0$ removes the scaling letters — the equation $\kappa^2c=0$ of check 0d, the Laplacian's fourth, weak letter $D$ that Helmholtz loses
(0.3 (b)); and a Casimir without a value is fixed up to a constant factor, the choice of a unit (the normalised law of `Concept`). So the
alphabet needs the Casimir and not its value, up to the scaling letters; the value labels the family and sets the scale, and when it is wanted it
is read from the held record ((iv): the $\kappa_n$ from the spectrum of the operator of the evidence; Prony along one letter with constant
coefficients). Where the choice of letters is in the paper now (Section 3, the two steps and Eq. 4): the second step chooses, among the letters of
the alphabet to which the known concepts belong, the ones that account for what is left, shown one at a time by a teacher's sequence and found by
the evidence, with the count of concepts $L_n=L[\hat\theta_n]-\tfrac12d_n\ln B$ and the number of concepts the $n$ of largest $L_n$; the
prototype's numbers are this mechanism at work (a turn in the data gains $1.53\times10^5$ in $\ln p$, a turn not in the data costs $\ln17$,
plan §5). This selects letters *within an alphabet that is given*. The user's point is the step before it: the alphabet itself, the Casimir and
with it the algebra, is to be selected by the same evidence, driven by the data, and this is the master equation's place; §5–§6 give the weak
form (the algebra from the law, Prop. 1.31 and `from_law`; the law from the algebra, Thm. 11.30; each fixes the other up to the gauge) and the
data enter only through the evidence. What exists towards the strong form, as facts: (a) the rule of the Casimir (`check_casimir_as_pheromone.py`,
memory note §10): the Casimir of the letters already learned sources the next letter as the one that keeps it, the turn being the unique affine
letter after the shifts that keeps the Laplacian — `from_law` on the Casimir so far; (b) the quadratic Casimir of the motions is a metric on the
record's coordinates and its letters are the Killing fields (`algebra.md` 11.1(c)–(d)): the unknowns of a quadratic Casimir are the coefficients of
a metric, and the metric fixes the algebra (flat $e(2)$, sphere $so(3)$, half plane $sl_2$, generic none); (c) Hellmann–Feynman (Eq. 9) sources the
coefficients of a quadratic law of the step from the stress of the posterior, $\partial\lambda_0/\partial D^{kl}=\langle p_kp_l\rangle$ (11.1(e);
script C: at the maximiser of the evidence $\langle\Delta^2\rangle_{\rm post}=\langle\Delta^2\rangle_K$), the weak form, coefficient by
coefficient; (d) the ladder of the invariants, $6\to2\to1\to1$ as the letters are added (`check_ladder_of_algebras.py`): a letter learned demotes an
invariant to an amount. What is not there: the evidence written as a function of the Casimir, whose stationarity in the Casimir's coefficients
selects the algebra; and since the type of the algebra changes by jumps with the metric, the choice among algebras is a comparison of evidences
with the count $L_n$, as the paper compares numbers of concepts. Recorded as the item to formulate at §5–§6 and §8. Whether the first part of the
learner needs the value as well as the Casimir is left open, as the user says, with the facts above as what is known: the strict alphabet does
not need it, the scale and the family do.

(viii) *The two spectra of a record: the modes of the letter and the invariants of the evidence* (the user's point of 01-02; check 0i).
Facts, in the 1D game of 3.1, for the held record $\bar{\mathbf z}$ of a pure state, a unitary letter $Q$ and a Gaussian background of variance $v$.

1. *The potential of the game is a function of the modes of the letter; for a Gaussian background it is the autocorrelation of the held record.*
The dependence of $\ell(\mathbf z_t,s)$ on the frame comes through $e^{sQ}\bar{\mathbf z}$ alone, and with the held record expanded in the modes of the letter,
$\bar{\mathbf z}=\sum_na_n\phi_n$, $Q\phi_n=ik_n\phi_n$, the frame moves it by phases, $e^{sQ}\bar{\mathbf z}=\sum_na_ne^{ik_ns}\phi_n$: for any background the
potential is a function of the phases of the modes, and its spectrum in $s$ lies in the sums and differences of the $k_n$ (the user's point, 01-02:
the expansion in modes needs no background, and it is what connects with the algebra). For a Gaussian background of variance $v$ and a unitary
letter the potential is linear in $e^{sQ}\bar{\mathbf z}$: $\ell(\mathbf z_t,s)=-\frac1{2v}\|\mathbf z_t-e^{sQ}\bar{\mathbf z}\|^2+{\rm const}=\frac1v\langle\mathbf z_t,e^{sQ}\bar{\mathbf z}\rangle+{\rm const}$,
and for $\mathbf z_t=e^{s_tQ}\bar{\mathbf z}+\boldsymbol\epsilon$ it is $\frac1vC(s-s_t)$ plus the noise term, with $C(\tau)=\langle\bar{\mathbf z},e^{\tau Q}\bar{\mathbf z}\rangle=\sum_n|a_n|^2e^{ik_n\tau}$
the autocorrelation of the held record along the letter, the Gram function of the orbit of 0.3 (d): the same $k_n$, the powers $|a_n|^2$ for
coefficients and no phase (the relation of Wiener and Khinchin), and $C$ even. So **the potential obeys the law of the record along the letter**: on
the example of (iv), $C(\tau)=\frac12\cos\tau+\frac92\cos2\tau$, annihilated by $(p^2+1)(p^2+4)$ (check 0i (a)). For a background that depends on the
residual through its norm, $\ell=G(C(s-s_t))$ with $G=\ln p_e$ read as a function of $C$, and the harmonics appear: for $G$ quadratic the example's
potential has the frequencies $0,1,2,3,4$, annihilated by $p(p^2+1)(p^2+4)(p^2+9)(p^2+16)$ and not by the record's law (check 0i (a')). The law is in
the game's own potential, as its Fourier spectrum; Prony is not needed. The phases of the $a_n$, the places of the structures along the orbit, are
not in $C$; only the frame $s_t$ shifts it, and the potential of a pure state is even about the true frame. (For the dilation, not unitary for $d^2x$,
the norm term $-\frac1{2v}e^{-2s}\|\bar{\mathbf z}\|^2$ stays in $\ell$, a one-sided wall.) Put into the manuscript after Eq. 10 on 01-02 (user).

2. *The invariants $\kappa_n$ of the evidence are another spectrum of the same potential.* They are the bound levels of $\mathcal L=Dp^2+\ell$ (Eq. 12),
the scattering data of $\ell$, a nonlinear transform of it; the $k_n$ are its Fourier support, a linear one. The two do not coincide: the one-soliton
$\ell=2D\kappa^2\,{\rm sech}^2\kappa s$ has one bound level, $D\kappa^2$, and the continuous Fourier spectrum $\hat\ell(\omega)=2\pi D\omega/\sinh(\pi\omega/2\kappa)$
(check 0i (b)), of width $\kappa$: no finite law annihilates it, and the modes of the letter of a soliton record form a continuum whose width is the
invariant. Conversely a potential with a finite Fourier spectrum does not decay and has no bound level on the line (bands, Hill's equation), and
on the circle the simplest one, $\cos m\theta$, gives Mathieu's equation, all of whose gaps are open (Ince 1922, from memory, NOT READ): the record
with the simplest law along the turn is the farthest from finite-gap. The Fourier transform is the linearisation of the scattering transform at
small $\ell$ (the approximation of Born, the reflection proportional to $\hat\ell(2k)$ at first order; standard, from memory); the solitons and the gaps
are the part with no linear counterpart. So the check the user proposes — whether the spectrum of the modes from the factorised law and the
spectrum of the game's solitons match — is answered on paper: they do not, and need not; they are two transforms of the one potential, Fourier's
and the scattering transform, and the game holds both, the first as its potential and the second as its evidence.

3. *Which linear evolution the game keeps at every order, and which to an order only.* Under the letter itself both spectra move trivially, at every
step size: $e^{ap}\mathcal Se^{-ap}$ is $\mathcal S$ with $\ell(s-a)$, exactly; the first Lax operator of Eq. 11, $M=p$, is the letter, and the Lax equation
with it is the invariance of the evidence under the frame, the algebra's own statement; the modes of the letter take the phases $e^{ik_na}$, the
solitons' places move together. The higher flows of Eq. 11 ($M=4p^3+\dots$) are not in the algebra of the letters: they are generated by the law of
the game, as the positive parts of its fractional powers, $M_{2k+1}\propto(\mathcal L^{(2k+1)/2})_+$ (Gelfand and Dickey 1976, from memory, NOT READ):
check 0i (c) finds $(\mathcal L^{1/2})_+=p$, the letter, and $4(\mathcal L^{3/2})_+=4p^3+\frac3D(\ell p+p\ell)$, the paper's $M$, with $[M,\mathcal L]$ the KdV of
Eq. 11 exactly. Under these flows the scattering data move trivially and the Fourier modes mix (the term $\ell\ell'$): integrability is the
linearisation of a nonlinear flow by the scattering transform, not by Fourier's. So the linear evolution that the algebra of letters demands, along
the letter, is retrieved by the game at every order; what holds to $\gamma^4$ only (scripts A, B; `algebra.md` §11.2) is the higher hierarchy, which
the algebra does not demand and which exists because the small-step law is a differential operator of order two. At finite step $\mathcal S$ is not a
differential operator: its isospectral deformations $e^{aM}\mathcal Se^{-aM}$ exist for every $M$ and keep the evidence, and what is lost is their
locality in the record (the obstruction at $\gamma^6$, script B). So the suspicion separates into two statements: the first flow, the letter's, is
exact at every order; the higher ones, the law's, hold to an order, and the algebra of the letters does not ask for them.

4. *The Lax from the algebra: the commuting operator of a record.* The records fixed by invariants and places are those whose law has a commuting
operator: for the one-soliton, $M=M_3-\kappa^2p$ commutes with $\mathcal L$, and the two obey the relation $M^2=\mathcal L(\mathcal L-\kappa^2)^2$ (check 0i (d);
the same relation as at $\ell=0$). Commuting ordinary differential operators always obey such a relation (Burchnall and Chaundy 1923, from memory,
NOT READ), its curve being the spectral curve; for the $N$-gap records of the circle the commuting operator has order $2N+1$ and the record is a
stationary point of the $N$-th flow (Novikov 1974, in the bib, NOT READ; Krichever 1977, NOT READ). So "the Lax from the algebra" has an exact
form: the centraliser of the law in the ring of §1 is larger than the polynomials in the law exactly for these records, and the relation among the
commuting operators is the Casimir of that commutative algebra, with the edge of the continuum and the invariants for roots — the values of a
record are the roots of a law of the pair $(\mathcal L,M)$, as the values of a Casimir are the roots of the law of the letters. This ties the user's two
points of the day: the ring of the law (§1: right division, the centraliser) is where the commuting operators live; §5 is where the algebra of the
solutions lives.

5. *Integrability at every order.* What survives at finite step exactly: the evidence as $\lambda_0$ (Eq. 8), the invariance under the letter, the
scattering data of $\mathcal S$ and the records without reflection (script D), and the potential as the autocorrelation. What does not: a local
hierarchy for the soliton record. For the classical limit of the kicked game (the map $s'=s+2Dp'$, $p'=p+\ell'$ of 3.1) the maps of the standard
type with a polynomial integral are three families (Suris 1989, from memory, NOT READ), McMillan's rational one among them, whose kick is the
derivative of $\ln(1+bs^2)$, the log-likelihood of a heavy-tailed background (plan §3a); whether the ${\rm sech}^2$ kick falls in one of the three
families is to be checked when Suris is read. Whether a law of the step, or a background, other than the Gaussian gives the finite-step game an
exact hierarchy is open; it is the one direction in which "integrable at all orders" could be regained.
To read before any use: Gelfand–Dickey 1976, Burchnall–Chaundy 1923, Novikov 1974, Krichever 1977, Ince 1922, Suris 1989, McMillan 1971.

(ix) *The weak algebra of a Casimir as a ladder: the conformal algebra of the plane* (the user's point of 01-02, 19:18; check 0m). In the plane,
the solutions of $[Q,\Delta]=c(\mathbf x)\Delta$ with $Q$ a vector field are $Q_f=\mathrm{Re}f\,\partial_x+\mathrm{Im}f\,\partial_y$, $f$ holomorphic (the equations of check 0d
are those of Cauchy and Riemann), with $c=-2\,\mathrm{Re}f'$ and $[Q_f,Q_g]=Q_{fg'-gf'}$; for $f=z^{n+1}$ the relations of Witt, $[Q_m,Q_n]=(n-m)Q_{m+n}$.
Two letters a rung, $z^{n+1}$ and $iz^{n+1}$: the shifts at $n=-1$ (the eye's letters), the dilation and the turn at $n=0$, the special conformal $K_1,K_2$
at $n=1$ ($K_2=Q_{-iz^2}$), cubic fields at $n=2$; $2(N+1)$ letters at degree $\le N$ (2, 4, 6, 8; the code's 4 and 6 continue). The $c$ of rung $n$ is
$-2(n+1)\mathrm{Re}\,z^n$, the local rate of magnification: from $n=1$ on a zoom that varies with the place, the angles kept. **Dimension.** Liouville's
$so(d+1,1)$, of dimension $(d+1)(d+2)/2$, is the algebra of conformal Killing fields; as letters of the Laplacian the special conformal ones in $d\ge3$
need a multiplier on the record, the conformal weight $(d-2)/2$, zero in the plane: without it the count in $d=3$ is 3, 7, 7, 7 (the similitudes), with
a scalar part $\mu(\mathbf x)$ in the ansatz 4, 8, 11, 11, Liouville's 10 plus the constant multiplier, the gain of the record, a letter of every law; in
$d=1$ the pure vector fields give $\{p,sp\}$ alone, the pair of the wavelets (vi), and with the multiplier $sl(2)$ plus the gain (2, 3, 4, 4). The scalar
part is the code item of 12-20 for `symmetries()`; `PolynomialOperator` holds it as a table entry with no $p$. **Not on the ladder.** The shear and
the anisotropic zoom, $[y\partial_x,\Delta]=-2\partial_x\partial_y$, $[x\partial_x,\Delta]=-2\partial_x^2$: the affine letters beyond the similitudes, hence the perspective
letters of a camera, are on no rung, and the affine algebra has no Casimir to grow from (the ladder's count 1); a library grown from the Laplacian
climbs the conformal ladder, and what a camera does beyond the similitude comes from the stream (`from_rule`) or from another law. **How it grows.**
The cut at degree 2 is closed, the six of Möbius, $so(3,1)$ (`G13`); the cut at degree 3 is not, and with the shift the rung $n=2$ alone generates
every rung ($[Q_{-1},Q_2]=3Q_1$, $[Q_1,Q_2]=Q_3$, …): the first rung past Möbius opens the whole ladder, and the degree cut of `Algebra::close` is what
stops it — the growth rule of (iii) with its canonical example. The physics is that of conformal field theory in two dimensions, the algebra of Witt
and its central extension, Virasoro (from memory, NOT READ for the paper); here the letters act on records as vector fields, a true representation
with no central term.

### 0.3 From $N$ coordinates to one

The letters do not commute, and the straightening of 11.1(a) — every letter a shift in its own chart — holds for one letter, or for a commuting
set, not for the whole algebra at once; and the law alone fixes no finite family (0.2). The reduction (App. D, read 12-25; Olver Ch. 1):

1. **Straighten one letter, or a commuting set together**: every letter is a shift in its own chart (Olver 1.29); commuting letters
   $\{Q_1,\dots,Q_r\}$ have a common chart $(y_1,\dots,y_r,\dots)$ with $Q_i=\partial_{y_i}$ (Olver Ch. 1, the flow box for a commuting set: Cartesian for
   the shifts, polar for the turn; for $e(2)$ the maximal commuting sets are $\{p_x,p_y\}$ and $\{J\}$, not conjugate, so the plane has two kinds of
   chart). Along a letter the transformer is a translation of its coordinate, $y\mapsto y+s$: **the frame parameter $s$ of the letter is the
   coordinate along it**, and the two meanings of $s$ coincide.
2. **The Casimir along the set**: add the eigen-equations $Q_i\phi=\lambda_i\phi$ to the eigen-equation of the Casimir, $C\phi=c\phi$, on the
   functions $\phi$ of the operator side. What is needed is the Casimir as an operator, not a law (user, 01-02): $[C,Q_i]=0$ for every letter
   whatever the value, and the value $c$ enters as one more eigenvalue, a label on the same footing as the $\lambda_i$. The system
   $\{C-c,Q_1-\lambda_1,\dots,Q_r-\lambda_r\}$ is integrable — its compatibility, the zero-curvature condition (D.4), is $[Q_i,Q_j]=0$ and $[C,Q_i]=0$ — and of
   finite rank (Def. D.4, D.7), so the Picard–Vessiot theory holds for it (Sec. D.2); in the common chart it separates,
   $\phi=e^{\lambda_1y_1}\cdots e^{\lambda_ry_r}g$, and when the set is maximal $C$ becomes on $g$ a law in **one coordinate** with the $\lambda_i$ and $c$ as
   parameters, tied by the Casimir relation ($k_x^2+k_y^2=\kappa^2$). Worked (check 0c, with $\kappa$ a free symbol, i.e. the Casimir's eigen-equation):
   the Laplacian with $p_y=ik_y$ is the sine law $p_x^2+(\kappa^2-k_y^2)$ in $x$; with $p_\theta=im$ it is Bessel's law in $r$, solved by $J_m(\kappa r)$.
   A held record is a superposition over values of $c$ ((viii) 1: an image, over all $\kappa$); the reduction needs no value in advance, and the sectors
   of a record are read from the data as the $\lambda_i$ are.
3. **The game in one coordinate**, along each letter in its own coordinate $s$, with the theory of §1–§7 for the 1D law: the ring, division, the
   factorisation, the group, the fit. The transformer along the letter is the step $S$ of 3.1; the record of the game, $\ell(s)$, is a density along
   the coordinate, the only scalar in sight, and it enters the 1D law as its coefficient (0.8).

**The practical steps of the reduction** (12-29, revised 01-02; checks 0g, 0h, 0j; figure `law_primer_orbits.png`), worked for the three letters
of the plane that are the paper's three kinds, $p_x$, $J=xp_y-yp_x$ and $D=xp_x+yp_y$. They belong to two algebras (user's question, 01-02): $p_x$
and $J$ to $e(2)$, whose Casimir is the Laplacian; $D$ to the similitude algebra $\{p_x,p_y,J,D\}$, which has no polynomial Casimir (the ladder's
count 1 with the dilation is the constant alone, `check_ladder_of_algebras.py`) and for which the Laplacian is a weak invariant, $[D,\Delta]=-2\Delta$.
The chart of a letter depends on the letter alone; the Casimir in the chart depends on which algebra the letter is taken in, which is why $D$ is
worked with the Laplacian and not with Helmholtz. Notation: $\sigma$ is the coordinate along the letter (the $s$ of step 1 once the chart is
built), $\eta$ the transverse coordinate.

(a) *The chart of a letter from its flow, by the characteristic equations* (the user's steps, 01-02; Olver Ch. 1–2; check 0j). For
$Q=\mathbf v\cdot\mathbf p$, in a region where $v_1\neq0$: (i) the characteristic equations $dx_1/v_1=dx_2/v_2=\dots=dx_N/v_N=dy_1$; (ii) integrate the
$N-1$ equations $dx_i/dx_1=v_i/v_1$ (one ODE for $N=2$, a coupled system for $N>2$), whose constants of integration, written as $I_i(\mathbf x)=c_i$, are
the invariants, $QI_i=0$; (iii) write $x_2,\dots,x_N$ in terms of $x_1$ and the $c_i$, substitute into $v_1$ and integrate $y_1=\int dx_1/v_1(x_1,c_2,\dots,c_N)$;
(iv) replace the $c_i$ by $I_i(\mathbf x)$: $y_1(\mathbf x)$ is the coordinate along, $Qy_1=1$, $(y_1,I_2,\dots,I_N)$ is the chart, and $Q=\partial_{y_1}$ in
it. Two freedoms: the invariants may be replaced by any functions $f_i(I_2,\dots,I_N)$ that keep the chart invertible (Jacobian nonzero), and $y_1$ by
$y_1+g(I_2,\dots,I_N)$, the choice of the origin of $\sigma$ on each orbit — which is the choice of the transverse section in the construction by the flow
(12-29, check 0g: $\Phi(\sigma,\eta)=\Psi_\sigma(\Sigma(\eta))$ gives the same chart). Worked (check 0j): shift, $dy/dx=0$, $I=y$, $y_1=x$; turn,
$dy/dx=-x/y$, $I=x^2+y^2$, $y_1=\int dx/(-\sqrt{c-x^2})=-\arcsin(x/r)$ on $y>0$, where it is $\theta-\pi/2$ and $Qy_1=1$ — on $y<0$ the other branch of the
root gives the other sign, and $\mathrm{atan2}(y,x)$ glues the two: the characteristic method is local, and the chart of the turn needs its two
branches; dilation, $dy/dx=y/x$, $I=y/x$, $y_1=\int dx/x=\ln x$ on $x>0$, $Qy_1=1$, and $\ln x=\ln r-\tfrac12\ln(1+I^2)$, the freedom $g(I)$, with $\ln r$ the
choice that is even in $\theta$ and $f(I)=\arctan I=\theta$ the convenient invariant. In the chart the flow is the translation
$\Psi_s(\Phi(\sigma,\eta))=\Phi(\sigma+s,\eta)$ (check 0g), the statement of step 1 that the frame parameter is the coordinate; on the operator side
$e^{sQ}z=z\circ\Psi_s$ is $\tilde z(\sigma+s,\eta)$ for the record written in the chart, $\tilde z=z\circ\Phi$. The domains: the whole plane for the shift;
the plane without the origin, where the field vanishes, for the turn and the dilation, with $\sigma$ an angle for the turn (the circle) and
$\sigma=\ln r\in\mathbb R$ for the dilation, the fixed point sent to $-\infty$: the two topologies of 3.1. The cost of the chart is the integrations
(ii) and (iii) and the inversion (iv): closed form for these three and for the 1D flows of check 0b, numerical otherwise (`Implementation`, plan §3a).

(b) *The Casimir rewritten in the chart, and what strict against weak says* (user's question, 01-02). By the chain rule $C$ becomes an operator
in $\partial_\sigma,\partial_\eta$ with coefficients $a_\alpha(\sigma,\eta)$, and since $Q=\partial_\sigma$ there, $[Q,C]=\sum_\alpha(\partial_\sigma a_\alpha)\,\partial^\alpha$: **a letter
commutes with the Casimir iff, in the letter's chart, the coefficients of the Casimir do not depend on $\sigma$.** No value is needed, and the same
then holds for every law $C-c$ made from it, since $[Q,C-c]=[Q,C]$. The weak case, $[Q,C]=cC$ with $c$ constant, iff every coefficient is $e^{c\sigma}$
times a function of the invariants (for $c$ a function, $e^{\int c\,d\sigma}$), is what the dilation is: $e^{sD}\Delta e^{-sD}=e^{-2s}\Delta$, so $e^{sD}$ carries
the sector of value $\kappa$ to the sector of value $e^s\kappa$ (the plane wave $e^{i\kappa x}$ to $e^{i\kappa e^sx}$). The notation (user, 01-02, 17:06):
$e^{sQ}Le^{-sQ}$ is the law read after the move — if $Lf=0$ then the moved record $e^{sQ}f$ obeys $e^{sQ}Le^{-sQ}$ — the action of the letter on
operators, one level above its action on points ($\mathbf x\mapsto e^s\mathbf x$) and on records ($f\mapsto f(e^s\mathbf x)$); the adjoint of `algebra_primer.md`
§1. By the chain rule each derivative scales by $e^{-s}$ under the zoom, hence $e^{-2s}\Delta$; a turn gives $e^{sJ}(\Delta-c_0)e^{-sJ}=\Delta-c_0$, the
same law with the same value, which is what strict means. The chain rule, written out (user, 01-02, 18:21; check 0l (1)): $(e^{-sD}g)(\mathbf x)=g(e^{-s}\mathbf x)$;
$\partial_x[g(e^{-s}\mathbf x)]=e^{-s}(\partial_xg)(e^{-s}\mathbf x)$, and twice, $\Delta[g(e^{-s}\mathbf x)]=e^{-2s}(\Delta g)(e^{-s}\mathbf x)$; then $e^{sD}$ in front evaluates at
$e^s\mathbf x$, so $e^{sD}\Delta e^{-sD}g=e^{-2s}\Delta g$. For a turn, $(e^{-sJ}g)(\mathbf x)=g(R_{-s}\mathbf x)$, $\partial_i[g\circ R]=R_{ji}(\partial_jg)\circ R$, and
$\Delta[g\circ R]=R_{ji}R_{ki}(\partial_j\partial_kg)\circ R=(\Delta g)\circ R$ because $R^TR=1$; $e^{sJ}$ in front undoes the $\circ R$: $e^{sJ}\Delta e^{-sJ}=\Delta$. One zoom
on a record of several sectors (user's question; check 0l (2)): the record is a sum over its sectors, $f=\sum_kf_k$ with $(\Delta-c_k)f_k=0$, the zoom is
linear, $e^{sD}f=\sum_ke^{sD}f_k$, and each term lands in the sector $e^{2s}c_k$ — every value scaled at once by the same factor, as every wavelength of
an image scales under one zoom. On the law this is the conjugation distributing over the product, $e^{sD}\prod_k(\Delta-c_k)e^{-sD}=\prod_ke^{sD}(\Delta-c_k)e^{-sD}$
(insert $e^{-sD}e^{sD}=1$ between the factors): on $f=e^{i\kappa_1x}+e^{i\kappa_2y}$, the zoomed record obeys $(\Delta+e^{2s}\kappa_1^2)(\Delta+e^{2s}\kappa_2^2)$ and not
$(\Delta+e^{2s}\kappa_1^2)(\Delta+\kappa_2^2)$. A word $e^{s_1D}e^{ap_x}e^{s_2D}\cdots$ is one element of the group (BCH), the shifts and turns leave every value, so
it scales every sector by $e^{2(s_1+s_2+\cdots)}$; no letter scales one sector and not another, which would be a filter, not a motion. A weak letter is in the algebra of no law
$C-c$, since it moves the value ($[X,C-c]=\lambda(C-c)+\lambda c$, (vii)), but it is in the algebra of the Casimir taken without its value. This is the
information the distinction carries, and it is the one of (vii): the alphabet of the Casimir without a value has the weak letters in addition to
the strict ones, and they are the letters that change the unit; fixing a value drops them (check 0d, $\kappa^2c=0$; check 0g, Helmholtz in the chart
of the dilation has $e^{-2\sigma}$ on the derivatives and $\kappa^2$ constant, two rates). Worked (check 0g): the Laplacian in the chart of the shift is
itself, $\partial_\sigma^2+\partial_\eta^2$; in the chart of the turn it is $\partial_\eta^2+\eta^{-1}\partial_\eta+\eta^{-2}\partial_\sigma^2$, coefficients in $\eta=r$ only, strict;
in the chart of the dilation it is $e^{-2\sigma}(\partial_\sigma^2+\partial_\eta^2)$, weak with $c=-2$ (the fourth, weak letter found by `symmetries()`,
`algebra.md` §11.5).
Where the weak letters come from (user's question, 01-02, 16:11): not from the chart, which only displays the criterion, and not from $[C,Q]=0$,
which has the strict solutions only; they are the solutions of the determining system with $c$ as one more unknown, $[C,Q]=cC$, in whatever
coordinates one works in (`symmetries(law, degree, weak)`; check 0d in Cartesian coordinates: $c=-2a_x=-2b_y$ and $\kappa^2c=0$). So with $[C,Q]=0$
the dilation is never a letter; the alphabet of the bare Casimir that contains the paper's third kind is the weak system's, the strict letters being
its $c=0$ solutions. By Jacobi, $[C,[Q_1,Q_2]]=(c_1c_2-c_2c_1)C=0$: $c$ vanishes on every commutator, the strict letters are its kernel and contain
the derived algebra, and the commutator of a weak letter with anything is strict ($[D,p_x]=-p_x$).
Are the weak letters needed (user, 01-02, 16:28)? Three facts. A weak letter is a letter of one law only, $C-c_0$ with $c_0=0$, since
$[Q,C-c_0]=c(C-c_0)+cc_0$ needs $cc_0=0$; not of a law with any other value. It cannot be replaced by strict letters as a transformation, whatever
the form of its 1D law: the strict letters of the Laplacian are unitary for the measure of the pixels, $e^{sD}$ is not, $\|e^{sD}\mathbf z\|^2=e^{-2s}\|\mathbf z\|^2$
(0.3 (d)), so a zoomed record has a norm no shift or turn reaches, and $[D,p_x]=-p_x$ says $D$ acts on $e(2)$ from outside, a derivation, not a
member; the topology of its 1D game (the line) is what the game sees of the kind, not what the letter does to records. Whether a stream needs it
is a question about the data: the paper's hand-held video has no zoom ("a dilation then adds nothing"), and a stream in which something
approaches the camera has a dilation that $E(2)$ cannot undo. The choice that keeps (vii): source the letters from the weak system, whose $c=0$
solutions are the strict ones, and let the evidence keep or drop the dilation by its Occam term; $[Q,C]=0$ alone is a learner that cannot zoom.
Three more facts (user, 01-02, 16:41; check 0k). The weak letters are Olver's symmetries on solutions, $[X,L]=\lambda(\mathbf x)L$ up to a multiplier
(his heat equation has the dilation and the Galilean boost this way; from memory), the strict ones the case $\lambda=0$. A weak letter acts on the
family of laws, $e^{sD}(\Delta-c_0)e^{-sD}=e^{-2s}(\Delta-e^{2s}c_0)$, so on a record's law $\prod_k(\Delta-c_k)$ it gives $\prod_k(e^{-2s}\Delta-c_k)$, another
member unless every $c_k=0$: a letter of the member $c_0=0$ and of the family as a set, what a zoom does to the scale of every sector. Strict and
weak close into one Lie algebra, $[Q_1,Q_2]$ weak with $c_{12}=Q_1c_2-Q_2c_1$; spelled out (user, 01-02, 18:21; check 0l (3)): the letters are vector
fields, $[Q_1,Q_2]=(Q_1v_2^i-Q_2v_1^i)\partial_i$, a vector field again; "weak with $c$" means $[Q,\Delta]=c(\mathbf x)\Delta$; by Jacobi
$[[Q_1,Q_2],\Delta]=[Q_1,[Q_2,\Delta]]-[Q_2,[Q_1,\Delta]]=[Q_1,c_2\Delta]-[Q_2,c_1\Delta]$, and a vector field past a function gives its derivative,
$[Q,c]=Q(c)$, so $[Q_1,c_2\Delta]=(Q_1c_2)\Delta+c_2c_1\Delta$, $[Q_2,c_1\Delta]=(Q_2c_1)\Delta+c_1c_2\Delta$, and the difference is $(Q_1c_2-Q_2c_1)\Delta$: the
products $c_1c_2$ cancel, and $c_{12}$ is the derivative of $c_2$ along $Q_1$ minus that of $c_1$ along $Q_2$. The table of the six letters of the
plane: $[p_x,p_y]=0$, $[p_x,J]=p_y$, $[p_y,J]=-p_x$, $[p_x,D]=p_x$, $[p_y,D]=p_y$, $[J,D]=0$, $[p_x,K_1]=2D$, $[p_x,K_2]=-2J$, $[p_y,K_1]=2J$, $[p_y,K_2]=2D$,
$[J,K_1]=-K_2$, $[J,K_2]=K_1$, $[D,K_1]=K_1$, $[D,K_2]=K_2$, $[K_1,K_2]=0$, with $c=0,0,0,-2,-4x,-4y$ for $p_x,p_y,J,D,K_1,K_2$; e.g. $[p_x,K_1]=2D$ has
$c_{12}=p_x(-4x)-K_1(0)=-4=2c_D$, and $[p_x,D]=p_x$ has $c_{12}=p_x(-2)-D(0)=0$, strict. With $c$ constant every $c_{12}$ vanishes, so the strict
letters are an ideal and at most one scale letter lies beyond them; with $c$ a function (the code's system) the special conformal $K_{1,2}$ join,
and the strict letters are no ideal. What $c_{12}$ is for (user, 01-02, 18:53): not a new letter nor a new $c$ of one, but the words. It says the commutator of two
letters is a letter of the same family with a $c$ given by a formula, so the algebra closes without solving the determining system again and every
word carries a known scale; and it says whether the scale separates from the motions: with constant $c$ the strict letters are an ideal, $D$
normalises them, and any word can be written with the zoom at one end, $e^{ap_x}e^{sD}=e^{sD}e^{ae^sp_x}$, a word of motions with rescaled amounts
after it (the normal form of `Algebra::word`; the scale of a word the sum of the scales of its letters, commutators changing no scale); with $c$ a
function, $[p_x,K_1]=2D$, the motions do not separate from the rest. The Killing form of $e(2)$ has the signs $(-,0,0)$, a
turn and two shifts; the dilation adds $+2$, the stretch. So: source from $[Q,C]=cC$; the value of the strict letters' law is read from the data;
the weak letters have none to read, their law being the bare Casimir, and they move the values of the others; the evidence decides their use.

(c) *The 1D law along each letter.* Separate along the commuting set (step 2), in the chart, with $c=-\kappa^2$ the eigenvalue of the Laplacian. Shift, set $\{p_x,p_y\}$: with $p_y=ik_y$ the law on
$g(\sigma)$ is the sine law $p^2+(\kappa^2-k_y^2)$; both coordinates of the chart are along letters. Turn, set $\{J\}$, maximal in $e(2)$: with $J=im$
the law separates into Bessel's law in the invariant $\eta=r$ with $m$ as parameter (check 0c), and, for a transverse mode $u(\eta)$ obeying it, the
law along the letter is $p^2+m^2$ on the circle, $m$ an integer because $\sigma$ is an angle (check 0g: $\eta^2L(gu)/u=g''+m^2g$ exactly). Dilation:
$D$ and $J$ commute and the log-polar chart straightens both, $D=\partial_\sigma$, $J=\partial_\eta$; with $J=im$ the Laplace law along the dilation is
$e^{-2\sigma}(p^2-m^2)$, modes $e^{\pm m\sigma}=r^{\pm m}$ with real exponents (check 0g; $r^me^{im\theta}$ is harmonic). So along its own coordinate each
of the three letters has a law of order two with constant coefficients, up to the weak factor: the sine law with $k_x$ continuous and tied to $k_y$ by
the Casimir, the sine law with $m$ an integer, and $p^2-m^2$ with real roots; the three differ in the domain of $\sigma$ and in the spectrum the domain
allows, not in the form of the law, and for the turn the Casimir relation sits in the transverse law (Bessel), not along the letter.

(d) *The orbit of a record, plotted* (figure; check 0h; a record of two Gaussian bumps off the origin, moved exactly, with no interpolation). Under
one letter: in the plane the copies slide along the flow lines of the letter and the centroid traces a line, a circle, a ray; in the chart of the
letter the same copies are the translations of $\tilde z$ along $\sigma$ (rows 1–3, columns 1 and 2). As a curve in the space of records (column 3):
the Gram matrix $\langle e^{sQ}z,e^{s'Q}z\rangle$ depends on $s-s'$ alone for the shift and the turn (its variation along a diagonal $5\times10^{-8}$ and
$10^{-14}$): the orbit is traced at constant speed ($1.2935$ and $1.8163$ per unit of $s$ at every interval) and constant norm, and is the same seen
from any of its points, the constant invariants of 0.2(v); the turn's wraps round, $G(s,s+2\pi-\Delta s)=G(s,s-\Delta s)=0.6751$, the closed orbit of
the circle. For the dilation under the flat measure $d^2x$ the norm is $e^{-2s}\|z\|^2$ ($3.32$ and $0.30$ at $s=\mp0.6$) and the Gram matrix is not a
function of $s-s'$; under the measure $d\sigma\,d\theta=d^2x/r^2$, the flat measure of its own chart, the norm is constant to $10^{-4}$ and the Gram matrix
is a function of $s-s'$ again. A letter is unitary for the measures its flow preserves, those whose density in its chart does not depend on $\sigma$
($r\,dr\,d\theta$ for the turn is one, so the turn is unitary for the pixels' measure; $d^2x=e^{2\sigma}d\sigma\,d\theta$ for the dilation is not); the kind read by
`Concept::kind()` through the flat-measure adjoint of `PolynomialOperator` is the kind with respect to $d^2x$, the measure of the pixels. Under a
word: the orbit of $e^{s_1p_x}e^{s_2J}$ is a surface (row 4; its centroid is $R(-s_2)\mathbf c-s_1\mathbf e_x$, checked); the parallelogram
$e^{ap_x}e^{bJ}e^{-ap_x}e^{-bJ}$ does not close, its defect being the translation by $-a(1-\cos b,\sin b)$, of length $2a\sin(b/2)=0.2474$ for
$a=b=0.5$ against the $ab=0.25$ of the first order $e^{ab[p_x,J]}=e^{abp_y}$, while $e^{ap_x}e^{bp_y}e^{-ap_x}e^{-bp_y}$ closes to $0$; and the Gram matrix
of the word's orbit is a function of the differences $(s_1-s_1',s_2-s_2')$ for the commuting pair ($7\times10^{-16}$) and not for the shift with the
turn (variation $0.335$). The Gram matrix is computed with no chart, and whether two letters commute is read in it.

What stays $N$-dimensional, and where it lives. (i) The **algebra of letters**: which letters, which commuting sets, their charts, and the structure
constants that relate the 1D games of different sets (the turn does not commute with the shifts; the change of chart from Cartesian to polar is the
expansion of a plane wave in Bessel functions, and the two sets give 1D laws with *different groups*, the sine law's torus and Bessel's $SL_2$); this
is kinematics, and `Algebra` holds it. (ii) The **Casimir relation** among the parameters, the one trace of the law that is not in any single 1D
game. (iii) The records of the game that are **not separable** along any commuting set (a density $\ell(x)+\ell(y)$ is, a general $\ell(x,y)$ is not):
the business of numerics in $N$ dimensions, when needed, and the paper says so. Everything else — the ring, the factorisation, the group, the fit,
the master equation of §5–§6 — is done once, in one coordinate: the theory is written in 1D, with the algebra as the only $N$-dimensional object,
and $N$ dimensions appear again only in numerics.

### 0.4 The law in one coordinate

After the reduction, the objects are functions $F(s)$ of one coordinate $s$, the straightened coordinate of a letter (the modes on the operator side, the densities of the game), and the **law** of the letter is
$$L(s,p)\,F=0,\qquad L=\sum_{k=0}^{n}a_k(s)\,p^k,\quad p=\frac{d}{ds},\quad [p,s]=1,$$
with coefficients $a_k$ polynomial in $s$ (the Weyl algebra, `PolynomialOperator`), or rational in $s$ (Ore's ring $k[\partial]$ with $k=\mathbb C(s)$, the ring
of the sources). The order $n$ is finite, so the solutions form a space $V$ of dimension $n$: every function the law creates is a superposition of $n$ of them.
The letters of the algebra are the elements of degree one in $p$ (the vector fields $v(s)p$), the laws are the elements of higher degree, and both live in
the same ring: this is the one structure under everything that follows.

### 0.5 Polynomial or rational coefficients: the same functions, two rings

Rational coefficients create no new function: a law with rational coefficients, multiplied on the left by the common denominator $q(s)$ of its
coefficients, becomes a law $qL$ with polynomial coefficients and the same solutions (wherever $q\neq0$). Worked (check): $p-\frac1{s+c}$ and
$(s+c)p-1$ both annihilate $s+c$. So the class of functions is fixed by the polynomial ring; what the rational ring adds is **division**: in $k[\partial]$ one
can divide on the right and on the left with a remainder (Ore Thm. 6), every left ideal is principal (Cor. 2.3), and the factors of a law live there
— the factor $p-f'/f$ of $y''=0$ has the rational coefficient $1/(s+c)$, not a polynomial one. The Weyl algebra has no division (one cannot divide $p^2$
by $sp-1$ inside it) but has *pseudo-division*: multiply the law by a power of the leading coefficient of the divisor first, and quotient and remainder
stay polynomial (check: $s^2p^2=(sp)(sp-1)+0$). So the paper's position stands as the user put it: the law is polynomial in $s$ and $p$; the ring in
which it is divided and factored is the rational one, and the code divides by pseudo-division or by carrying a denominator.

### 0.6 The functions a law creates, and the three ways out

With polynomial (or rational) coefficients and finite order, the functions the laws create are exactly the **D-finite** (holonomic) functions
(Stanley Def. 1.1, Thm. 1.2; §7): the algebraic functions, $e^s$, $\sin s$, $\log(1+s)$, Bessel, Airy, the hypergeometric functions, the orthogonal
polynomials; closed under sum, product, derivative, integral, Hadamard product and algebraic change of variable; with singularities only at the zeros
of the leading coefficient $a_n(s)$ (and at $\infty$). Outside the class: $\sec s$, $\tan s$, $\tanh s$, $\mathrm{sech}^2s$ (infinitely many poles),
$e^{e^s}$, $\Gamma(s)$, the generating function of the partitions. The three ways out the user listed, and what each costs:

- (a) *A nonlinear law* (terms in $F$, $F'$, …): the superposition of solutions is lost, with it the solution space $V$, the group acting on it (§2) and
  the factorisation (§3); the Lie algebra of the letters survives (point symmetries exist for nonlinear laws, Olver Ch. 2), the Galois side does not.
- (b) and (c) are one way: *coefficients that are not rational in $s$* (a series in $s$, or transcendental functions of $s$). Less is lost than the
  user feared: Ore's ring is defined over **any** differential field $k$, so with $k$ the meromorphic functions one still has division, GCRD and LCLM,
  the factorisation, and the whole Picard–Vessiot theory (the book assumes only that $k$ has an algebraically closed field of constants, Ch. 1). What is
  lost is *finiteness*: the law is no longer a finite table of numbers (no closure of the class under the finite operations of §7, no algorithms, which
  all need $\mathbb C(s)$), and the solutions are no longer D-finite in $s$.

The user's conclusion (his point 3) holds in this form: with polynomial coefficients, raising the degree in $s$ places the singularities of the created
functions where the data need them (the zeros of $a_n$), so that on a bounded interval any continuous function is approximated (the polynomials are
already in the class), while every holonomic function is created *exactly*, and the ring, the group and the factorisation are kept throughout. The
class is a statement about the chart: the record $\mathrm{sech}^2\kappa s$ of the 1D game is outside it in $s$ and inside it in $t=\tanh\kappa s$ (§7),
and the flows of the letters keep the class only when they are algebraic changes of coordinate (Stanley Thm. 2.7): the shift, the dilation and the
Möbius flows are (check, $v=1,s,s^2,s^3,s(s-1)$), the flow of a general polynomial field $v(s)p$ with simple roots $r_i$ is
$\prod_i(s-r_i)^{1/v'(r_i)}=Ce^t$, algebraic only when the exponents are commensurable.

### 0.7 A remark on networks (facts only)

A network represents exactly a different set: with rectified units the continuous piecewise-linear functions, with $\tanh$ units nested compositions
of $\tanh$ and affine maps, neither of which is D-finite ($\tanh$ has infinitely many poles), and neither of which contains Bessel or Airy; both sets
and ours are dense in the continuous functions on a bounded interval (their universal approximation theorems, our Weierstrass). So neither class
contains the other, and the honest statement for the paper is not "larger" but *structured*: the laws form a ring with division, their solutions a
space with a group, and the factorisation of a law is the decomposition of what it creates; a nested nonlinearity has no such structure to read. The
paper states these facts and leaves the comparison of approximation rates to a test.

### 0.8 Where the nonlinearity lives

The law stays linear in $F$ throughout the theory; the nonlinearity of the game is in its *coefficients*. In the 1D game the record $\ell(s)$ is the
coefficient of the law $p^2-\ell(s)$ (the potential), the solutions $F$ of that law are the modes the step operator acts on, and the game — the
condition that the law be reflectionless, KdV — is a nonlinear equation on $\ell$, not on $F$. This is how a linear ring creates a record that is not
in its own class in $s$ (0.6): the record is not a solution, it is a coefficient, selected by a condition on the group of its law (§3).

### 0.9 The cast, and the dictionary

Two laws are carried through every point, at the two ends of what a law can be: **the sine law** $L=p^2+1$ ($y''+y=0$, solutions $e^{\pm is}$: constant
coefficients, the 1D Helmholtz law of the paper with $\kappa=1$, the one the shift $p$ leaves invariant) and **the Airy law** $L=p^2-s$ ($y''=sy$,
solutions $\mathrm{Ai},\mathrm{Bi}$: the simplest law whose solutions cannot be written in closed form, with no continuous symmetry in the chart $s$).
Side examples: $y'=y$, $y'=\frac\alpha sy$, $y''=0$, $y'=y/s$, $y''+y'/s=0$.

| in the sources | here | the physical picture |
|---|---|---|
| $k[\partial]$, Ore's ring | the laws and letters of `PolynomialOperator` in 1D | the operators of a quantum mechanics with $[p,s]=1$ |
| a law $L$, $Ly=0$, order $n$ | the law | an equation of motion of order $n$ |
| the solution space $V$, $\dim V=n$ | the modes of the law on the operator side | the state space of the motion |
| a right factor $R$ of $L$, $L=QR$ | a solution (order 1) or a family of solutions (order $d$) | a sub-motion closed in itself |
| the Picard–Vessiot field | the field of the coefficients with the solutions adjoined | the observables built from the solutions |
| the Galois group $G$ of $L$ | the group of the superpositions of 11.1(c) | the transformations of the states that no observable with known coefficients can see (a gauge freedom) |
| $Y'=AY$, $A\in\mathfrak g(k)$ | the law written from the letters | a gauge potential with values in the Lie algebra |
| an integrable system (D.4) | the law with a commuting set of letters | a flat connection; the 1D games along the set |
| a vector field $\mathbf v\cdot\mathbf p$, its flow | a letter, a concept; the transformer | the infinitesimal generator and its one-parameter group |
| monodromy, Stokes matrices | — | the phase picked up around a singular point; the jump between sectors at an irregular point |
| the point symmetries of $L$ (Olver) | `Algebra::symmetries()`, `from_law()` | the motions of the coordinate that leave the law invariant |

The two algebras of the title are the last two rows but one: the point symmetries act on the coordinate, the Galois group on the solutions; §6 says
how they are related and which one the game needs where.

### Questions recorded under §0

**Question (user, 12-22).** Reading §0–§1: Lie is already off the root; the peeling off, like Michelangelo's, is earlier in the root; this theory
should give the fitting from first principles; a factorisation with constant coefficients looks like imposing the weights of a network, and this
approach like doing the field theory of it. Practical question: finish `algebra_primer.md` first, or go over this primer first and build the algebra
over it?

**Answer.** Go over this one first, §0–§3, which need nothing from the algebra primer (a ring, division, a field, a group of matrices). Before §4–§6,
read of `algebra_primer.md` only what they use: §1 (a letter as a matrix in a representation, $(\mathrm{ad}\,Q)X=[Q,X]$) and §6 (the kinds of letters,
the Cartan and ladder letters, the Casimir as the law); the form of Killing, derivations, ideals and words can wait, they come back when the algebra
is built over the law, on the point side. On the remarks: Lie is not off the tree but at its first fork; the ring is the root, and from it two
algebras grow, the point symmetries (Lie, Olver: the letters the game plays, `from_law`) and the Galois group (Picard–Vessiot: the solutions and the
factors); §6 says how they meet. The peeling is right division, and it is the operation at the root. The analogy with the weights holds in §4: a
factor $p-\alpha$ with $\alpha$ constant is a fixed weight; a factor $p-u(s)$ with $u$ obeying the Riccati equation of the law is the same weight as a
field, and the gauges $B(s)$ are its gauge transformations; the field theory proper, the source of the law in the stress of the posterior, is Eq. 9 of the
paper (`algebra.md` §11.1(e)), still to be built. The fitting from first principles is the Riccati remainder: zero iff the record is a solution, so a
fit of the law to records is the search for a law with vanishing remainders on them; to be made precise at §3 and §8.

**Observation (user, 12-22, before reading on).** The game played with the frame is the only way to learn from continuous output data alone;
any other way needs the input as well, not the stream. How is this knowledge innate in babies and then lost in adults, who do not play this game
much and learn in an unnatural way? There has to be a real last chain: a single master equation that sets this into motion.

**Answer (to keep as a conjecture, not a fact, until shown).** In the terms of this primer the claim has a precise form: learning from the stream
alone is finding the law whose solutions are the records, with no coefficient known in advance — the Galois side (§2: what the solutions can do that
the coefficients cannot see), and the gauge of the connection is the only freedom the law leaves (§4). Whether it is the *only* way is a theorem to state and prove,
not to assert; the paper states facts. The innate/lost question is developmental psychology, outside the sources read; it stays a remark for the
discussion of the paper, with sources read before it is cited. The master equation: §5–§6 give the weak form from the sources (an algebra and its
law determine each other through the connection, up to the gauge); the strong form, one equation from which every algebra of concepts comes, is
open, and §8 lists what has to be built before it can be tested.

**Questions (user, 12-25), after studying the material.** (1) The basic proposition is creating $F$ from $L(p,s)F=0$; the sources use rational $s$,
which does not enlarge the space of functions but gives flexibility in the factors: clarify. (2) The space is the D-finite functions; the ways to add
the others — a nonlinear $L$, an infinite series in $s$, transcendental coefficients — and what each loses. (3) With polynomial coefficients of high
enough degree we approximate any function (as many poles as needed) while keeping the algebra: the best of both worlds; what networks represent, and
whether our base is as large as theirs. (4) Factorisation: the factors $p-a(s)$ from a Riccati equation, two types of irreducible factors, $p^2+1$
and $p^2-s$; which theorems of the factorisation theory are worth keeping. (5) 1D versus $N$D: every letter is a shift in its own chart, so the game can
be played in 1D letter by letter once the law says how many letters there are; is this sound, and what is lost?

**Answers.** (1) is 0.5; (2) is 0.6, with one correction: the series and the transcendental coefficients are one way out, and they lose finiteness, not
the algebra. (3) is 0.6–0.7: the approximation claim holds (density, with the degree in $s$ placing the singularities), the exact class is the holonomic
one, and the comparison with networks is "a different exact set, both dense, ours with a structure to read", not "larger". (4) is §1, with one
correction: $p^2+1$ is not irreducible, it is completely reducible, $(p+i)(p-i)$; the irreducible factors are of order one (a rational solution of the
Riccati equation) or of higher order with no invariant subspace (Airy); the theorems to keep are listed at the end of §1. (5) is 0.3: sound along one
commuting set of letters at a time, by Appendix D of the book and the straightening of commuting fields; what is not 1D is the Casimir tying the
separation constants and the non-commuting letters changing the chart, i.e. the algebra itself.

**Question (user, 12-25, second).** Structure it: start from $N$ coordinates, define how the $N$-dimensional problem becomes a 1D one, then the
1D structure; we will work only in 1D, with $N$ dimensions in numerics only when needed. Agreed?

**Answer.** Agreed, and done (now 0.1–0.3 after the rewrite of 12-27, 0.4 onwards in one coordinate). One boundary
to keep in the paper: what stays $N$-dimensional is the algebra (which commuting sets, their charts, the structure constants, the Casimir relation
among the parameters), which is kinematics and is already what `Algebra` holds; and the records that do not separate along any commuting set, which
are the numerics. The game, the ring, the factorisation, the group and the fit are 1D, once.

**Question (user, 12-26).** In $N$ coordinates what we build is a transformer: a vector $\mathbf x$ into another of the same dimension. So the
starting object must be a vector-valued $F$, a flow of $\mathbf x$, and to fix it uniquely one needs a vector law, a system, since a single scalar law
creates an infinite set; the reduction should start from that flow. Should the steps change?

**Answer.** Yes, and they have (0.1–0.2 rewritten 12-27; after the user's statement of the proposition the same day, the vector law is in 0.2 and the reduction in 0.3). The vector-valued unknown is the generator of the transformer, a vector field $\mathbf v$,
and its vector law is the determining system of the scalar law, $[\mathbf v\cdot\mathbf p,L]=cL$: linear, overdetermined, of finite rank (the Killing
bound), with the letters as its solutions and the algebra as its solution space (check 0d: for Helmholtz, the conformal Killing equations with
harmonic components, $c=0$, three letters). This is what `from_law` already solves, and Appendix D's theory applies to it (Kolchin's linear
differential ideals of finite linear dimension in several unknowns). The scalar law is the Casimir of those letters, fixes a family of functions (infinite
rank) and comes from the stream; the vector law fixes the transformers. The reduction now runs: scalar law from the stream → vector law → letters and
their algebra → straighten a letter or a commuting set → the scalar law separated along the set, 1D with the Casimir tying the parameters → the game
in one coordinate. The flow on points and the operator on functions are the same letters in two dual pictures (the kicked map and the step $S$ of 3.1).

**Question (user, 12-27).** The proposition: we learn a function of the record, as in Section 2, implemented as a flow $\Psi(s,\mathbf x)=e^{sQ_{\rm tot}}\mathbf x$
that keeps the dimension (a transformer), reversible for every letter, the dilation included, because the space is infinite-dimensional; $s$ as in
the paper, since later $s(t)$; the expansion into letters is a combination of letters, whether a word or a book is not known yet; the unknown is
$\mathbf v(\mathbf x)$; there is no scalar function $F(\mathbf x)$ to learn, that notion comes from networks; dimension reduction is only apparent (mixed
states, a background that does not learn); the theory is analogue, matrices come last; anything that projects is a probability. First clarify
this, then how the letters are created (0.2), then the 1D problem (0.3). Also: finish this chat or open a new one?

**Answer.** Taken as the proposition, 0.1–0.3 rewritten in that order, the scalar "frames" removed throughout (frame now means only the parameters
$(s_1,\dots,s_k)$, as in the paper; the book's "frame" for a change of basis is now called a gauge in §4). Three precisions kept in 0.1: reversibility
holds wherever the flow exists, for all $s$ when the letter's field is complete (shift, dilation, the turn on the circle) and for small $s$
otherwise (the Möbius flow leaves the line, check 0b); the point and operator pictures are dual, and the theory is written on the operator side;
after straightening, the frame parameter of a letter is the coordinate along it, so the one symbol $s$ serves. The expansion into letters is the
canonical coordinates of the second kind, exact when $Q_{\rm tot}$ is in the algebra, with BCH the converse. On the chat: a few more iterations here
until §0 is settled, then a new chat for §1 onwards, starting from the primer as it stands in the repository.

**Questions (user, 12-27, second round on §0).** (1) The dimension statement is a working statement: the problem is to find the held record
moved along its orbit, no labels; mixtures as a probability density of superposition of pure states; reduction only by a density, never by a
transformation; to implement after the pure game. (2) Reversibility: clear. (3) The algebra of letters: (i) a superposition of letters from the same
Casimir at different values is the same law with $c=1$ and different scalings of $s$ — a Fourier representation, enough for the fields of physics
and engineering; (ii) more Casimirs of one algebra, more sets of letters? different families of functions, like different languages? (iii) mixing
algebras; the expansion with the fewest letters; the growth by minimising Casimirs and adding letters (memory note §7); can we devise a better
expansion and automatise it?

**Answers.** (1) Recorded in 0.1 as the working statement. (3) In 0.2, "Casimirs, values and languages": (i) right with one correction — one value
scales to $1$, several do not, and the law of a superposition is the LCLM of the laws, not one law at one value (check 0e); the values are the
spectrum of the letter, the frame of an abelian letter is one parameter; (ii) the Casimirs share the letters, more Casimirs are more labels, not
more letters; different *algebras* are the different languages (recorded as the user's conjecture); (iii) mixing is the closure of the union; the
fewest letters has meaning in a fixed chart and degree, the Galois form is Prop. 1.31; the adapted basis of the memory note; four ideas for the
code listed there.

**Questions (user, 12-27, third round on §0).** (1) Learning $e^{is}+3e^{2is}$: the law $(p^2+1)(p^2+4)F=0$ fixes the modes; the game uses one
letter, the shift, and the frame $s(t)$, aligning the data to the held record; so the game implements the law, fitting the modes without spectral
analysis, and the letters only move, the differences being the topology (additive, periodic, multiplicative). Correct? (2) Several Casimirs
originate the modes, as in a normal-mode decomposition; the algebras create curves in several dimensions and need the Casimir values to fix the
mode evolution; any algebra works with the same game; the 1D straightening comes from always being on a curve (Frenet–Serret); the merit of an
algebra is also the dimension of the space of the curve and a memory capacity exponential in $K\cdot D$. Correct?

**Answers.** (1) Right on the move, with one correction, (iv) of 0.2: the game does not implement the law, the law is found once from the stream
and is the spectral analysis (Prony in the constant-coefficient case, check 0f); the game holds the position on the orbit, the law holds the family
and its spectrum. (2) Right on curves and on "any algebra, the same game", with two distinctions, (v) of 0.2: Casimir values label the family,
the commuting letters' eigenvalues label the modes; the dimension of the orbit is bounded by the number of letters, not by the number of
Casimirs; the orbit of a letter has constant invariants (a helix for a screw motion, check 0f); capacity needs a definition, two counts are given,
neither exponential in $K\cdot D$; word length is where an exponential count could come from, open.

**Questions (user, 12-29, last round on §0).** (1) Two ways to learn: Prony, which needs the samples with their positions (labels), and the game,
which needs a chosen law and the continuity of the output alone; the game does the factorisation from another perspective without forming it;
any algebra, the simplest being $p^2+c^2$ with Fourier as its factorisation; pushing letters as the clearer picture for text. (2) The law chosen by
the human's minimisation of surprise, a weak master equation; a machine can do better. (3) The names of the values: the torus of $p^2+w^2$, its
circle, "mass", the baby's two-stage cycle; the pipeline data → law → letters and group → game; the curves of the letters as an algebraic wavelet
analysis? (4) Capacity: later.

**Answers.** All in (vi) of 0.2: the two routes differ by what is known (the frame or the law) and the learner uses both in turn (superseded on this point by (vii), 01-01: the learner's two parts are teaching and practice, and the values are an input of neither); the game works in
the family $V$ without choosing its basis, which is why the factorisation is done and not seen; the transform of an algebra is the decomposition
over the orbit of a fixed function, wavelets being the affine algebra's case, and in this theory the mother function is the held record and the
coefficients are the frame; the circle is the compact form of the torus and the image of the shift on the modes, a discrete cycle is a finite
group $\mathbb Z/n$; "mass" is Wigner's, and the user's rule for names is adopted; the pipeline is as he wrote it; capacity later. Practical steps of
the reduction: 0.3 (a)–(d), worked 12-29 with the orbit plots.

**Question (user, 01-01).** 0.2 cites Eq. 1 of the paper for fixing the law, an old numbering. On the point itself: to play the game one needs
only a set of letters of the algebra, then the frames $s_k(t)$; to know the letters one needs to know which Casimirs, not the values of the law,
since any superposition of letters gives a decomposition $e^{s_{k_1}Q_{k_1}}e^{s_{k_2}Q_{k_2}}\cdots$ in the letters of the algebra the Casimir
sourced; so Prony is not needed to fit values at this stage. Humans use the training sequence first; ideally all one needs is which concepts to
bring in, the minimal set that represents the data; the only quantity maximised is the evidence, so the Casimirs have to come from the analysis
of the evidence, and a mechanism to choose them, hence the algebra, from the minimisation of surprise driven by the data is what the master
equation has to give (§5–§6). The learner has two parts: it sources the algebra (the Casimirs) on a training sequence where the frames are easy
to get, then plays; whether the first part needs a law or just Casimirs is to be found, since Casimirs fix the algebra but acquire values with
respect to the data.

**Answer.** Eq. 1 is now the law of the samples; the evidence is Eq. 4, the count of concepts follows Eq. 5, the closure is Eq. 16 (corrected in
(iv) and (vi)). The point is taken into 0.2 as (vii), with (iv) and (vi) reworded: the game needs the letters and not the values; the law is the
spectrum of the held record, read after the game when wanted, not a step of the learner; the strict letters of a Casimir do not depend on its value
and only the scaling letters do (check 0d), so the alphabet needs the Casimir up to its unit; the paper's evidence already selects letters within
a given alphabet (Eq. 4, $L_n$, the prototype's numbers), and the selection of the alphabet itself is the open strong form, with the facts (a)–(d)
of (vii) as what exists towards it; the value's role is left open as the user says.

**Question (user, 01-02).** (1) The working statement of 0.1 on mixtures can be dropped or referred to §5–§6: the two algebras of a law, the
point symmetries (frames, the pure game, `from_law`) and the Galois group (the linear transformations of the solution space keeping every algebraic
relation; a torus for $p^2+\omega^2$, $SL_2$ for Airy), say that a superposition of solutions is a point of the solution space moved by the Galois
algebra, not a mixture of concepts: the general object behind "several pure states together", which the law sources; to be developed at §5.
(2) On (iv): no Prony, and better, the spectra of the modes come out of the game (Eq. 12); but that is the soliton, whose coefficients have the
trivial evolution. From the factorised law $\prod_n(p^2+k_n^2)$ the modes evolve by a linear eigenvalue problem; in the game the problem is
nonlinear (the frame unknown, $e^{sQ}$ nonlinear in $s$) yet there is still a linear eigenvalue problem, the Lax equation, behind the soliton. There
must then be a relation between the soliton evolution and the mode eigenvalues of the linear problem — between the Lax operator of the 1D
nonlinear equation and the mode equation from the algebra with its Casimirs — and the Lax, or part of it, should be inferable from the algebra
without the game. The paper's Lax holds to an order only; if the modes of the letters evolve with a spectrum from a linear eigenvalue problem, the
nonlinear game must retrieve the same linear evolution at every order, so the route may not be the real one; or else it is the solitary wave that
has the trivial evolution and complete integrability is lost to the nonlinearity. A check: whether the spectrum of the modes from the factorised law
and the one from the game's solitons match. Then the game sources the law from its own soliton analysis, no Prony, and only the Casimirs are fixed.

**Answer.** (1) Done: the working statement is replaced by a pointer to §5–§6, in the user's words. (2) In (viii), with check 0i. The potential of
the game is the autocorrelation of the held record along the letter and obeys the record's law (the law is in the game, as the Fourier spectrum
of $\ell$: no Prony); the invariants $\kappa_n$ are the scattering data of the same $\ell$, another transform, nonlinear, and the two spectra do not
match, on paper (the soliton has a continuous Fourier spectrum of width $\kappa$; a finite law has no bound level, and all gaps open on the circle);
the linear evolution the algebra demands, along the letter, is the first Lax flow and holds at every order exactly, while the higher flows are the
law's, by its fractional powers, and are the ones that hold to an order only — so the route is consistent and the second alternative is the
case; the commuting operator of a record and its relation $M^2=R(\mathcal L)$, with the invariants for roots, is the exact form of "the Lax from the
algebra"; and what could regain integrability at finite step is a law of the step or a background other than the Gaussian (Suris's families),
open.

**Question (user, 01-02, second round).** On (viii): the expansion of $C(\tau)$ in modes needs no Gaussian background, and that is what connects
with the algebra — correct? Point 1 to go into the paper after Eq. 10; points 2–5 need no change there (4 once §5–§6 are worked; 5 is the cases
already stated as integrable). On 0.3: step 1 clear; step 2, is the law needed or only the Casimir, since $[C,Q_k]=[L,Q_k]=0$, so that §5–§6 source
a Casimir and everything follows from it; step 3 clear; the practical steps — the plane's algebra is $\{p_x,p_y,J\}$, and $D$ is not invariant under
the Laplacian: three letters of different algebras? (a) the derivation by Olver's characteristic steps is clearer (the $N$ equations
$dx_1/v_1=\dots=dy_1$; the $N-1$ invariants from $dx_1/v_1=dx_i/v_i$; $y_1=\int dx_1/v_1(x_1,c_i)$; the $c_i$ replaced; any invertible $f(c_i)$
without poles for the invariants) — right? (b) is the law needed or just a Casimir, and does strict against weak carry information, since we
work with the letters of the algebra, which commute with the Casimir; if not, drop it.

**Answer.** Correct: the expansion in modes is a property of the record and the letter; the Gaussian is needed only for the potential to be linear
in them, $\ell=C/v$, and any other background gives a function of the phases with the harmonics of the $k_n$ ((viii) 1 rewritten, check 0i (a')); the
paragraph is in the manuscript after Eq. 10, archived first (`equation_check.md` §59). Step 2: the Casimir as an operator suffices, the value being
one more eigenvalue, a label like the $\lambda_i$ (rewritten). The three letters are the paper's three kinds, of two algebras, $e(2)$ and the
similitude algebra, which has no polynomial Casimir; the chart needs the letter alone, the Casimir in the chart needs the algebra (said at the
head of the practical steps). (a) Your steps are right, with three precisions: a region where $v_1\neq0$; the two freedoms, $f_i(I)$ on the invariants
(invertible) and $y_1+g(I)$ on the coordinate along, the latter being the choice of the section in the flow construction; and the method is local,
the turn needing its two branches glued by $\mathrm{atan2}$ — rewritten in your steps, check 0j. (b) The Casimir suffices, with no value; and strict
against weak does carry the one piece of information of (vii): the weak letters are those of the Casimir without its value and not of any law
made from it, since they move the value between sectors ($e^{sD}$ carries $\kappa$ to $e^s\kappa$); with a value fixed only the strict letters
remain. Kept, shortened, said in those terms.

**Question (user, 01-02, 16:11).** On (b): the strict letters from $[C,Q]=0$ are those of the Casimir at any value; the weak ones, $[C,Q]=cC$, do not
hold for a law with a general value; they are not found by setting $[C,Q]=0$ — correct? Do they arise in the straightened chart? Normally one does
not work in that chart, so should one be fine?

**Answer.** Correct on the first two; on the third, the weak letters come from the determining system $[C,Q]=cC$ with $c$ unknown, in any
coordinates, not from the chart, which only displays the criterion; one never needs the chart to find letters, only to play the 1D game along
one. The consequence: $[C,Q]=0$ never yields the dilation; the alphabet of the bare Casimir that includes it is the weak system's, the strict
letters its $c=0$ part; $c$ vanishes on commutators (Jacobi), so the strict letters contain the derived algebra. Added to (b).

**Question (user, 01-02, 16:28).** The algebra of a Casimir has strong and weak letters; the strong exist for any value, the weak for specific
values only; since the strong letter gives the same factor of the 1D law, the weak ones look superfluous — the dilation a multiplicative shift with
the line's topology, an equivalent solution for that value — so work from $[Q,C]=0$ only? But then zoom is never needed: opinion wanted.

**Answer.** One correction and three facts, in (b): weak letters belong to the law of value zero only ($cc_0=0$); they are not replaceable by
strict letters as transformations (the norm argument; $D$ a derivation of $e(2)$, not a member; the 1D topology is what the game sees, not what
the letter does); whether a stream needs the dilation is a question about the data (no zoom in the paper's video; approach to a camera is a
zoom). Recommended: the weak system for sourcing, the evidence for keeping; $[Q,C]=0$ alone is a learner that cannot zoom.

**Question (user, 01-02, 16:41).** So the weak letters are the law of the bare Casimir, which might be a factor $C\prod_k(C+p_k)$ of a record's law; the
data decide; do they exist in the algebra and close it? Not noticed in Olver. The Killing form needs them for the signs the strict algebra cannot
represent. Source from $[Q,C]=cC$, strict ($c=0$) and weak; the law of the strict to be found, that of the weak set by the Casimir; their use a
fitting problem for the game — right?

**Answer.** Right, with one rewording: a weak letter is not a letter of a product law with nonzero factors; it acts on the family of laws, carrying
$c_0$ to $e^{2s}c_0$ (the zoom of every sector), and is a letter of the member $c_0=0$ alone. They close with the strict ones (Jacobi), they are
Olver's symmetries on solutions, and they bring the positive Killing sign (check 0k). The rest as stated: in (b).

**Question (user, 01-02, 18:21).** Add the chain-rule computation to the note. Does one weak letter change one factor, $e^{2s}\Delta-c_k$, or all
of them at once, $\prod_k(e^{-2s}\Delta-c_k)$ — to change every factor must one apply $e^{s_1D}e^{ap_x}e^{s_2D}\cdots$ in order? And how do the commutators
read, and how does $c_{12}=Q_1c_2-Q_2c_1$ enter?

**Answer.** Chain rule in (b). One zoom changes every sector at once, by the same factor: the record is a sum over sectors, the zoom is linear, each
term lands in $e^{2s}c_k$ — the conjugation distributes over the product; a word of letters is one group element, the shifts and turns leave the
values, so it scales all sectors by $e^{2\sum s_i}$; no letter scales one sector alone (check 0l (2)). The commutators: in (b), with the derivation
by Jacobi and $[Q,c]=Q(c)$, and the table of the six (check 0l (3)).

**Question (user, 01-02, 18:53).** The mathematics of $c_{12}$ is clear, but what does it give beyond the single $c_k$, which are already known?

**Answer.** Nothing about single letters; two things about words: the algebra closes with every word's scale known without solving the
determining system again, and, for constant $c$, the scale separates from the motions (the strict letters an ideal, the zoom movable to one end of
any word, the normal form of `Algebra::word`), which fails when $c$ is a function. In (b).

**Question (user, 01-02, 19:18).** The weak formulation $[C,Q]=c(x,y)C$ in the plane has for general solution any conformal map,
$Q=\mathrm{Re}f\,\partial_x+\mathrm{Im}f\,\partial_y$ with $f$ holomorphic; the letters of the primer are the expansion in $z^{n+1}$: $n=-1$ the eye's $p_x,p_y$,
$n=0$ the turn and the dilation, $n=1$ the special conformal $K_1,K_2$, and in general $[Q_m,Q_n]=(n-m)Q_{m+n}$, an infinite set; in $d\ge3$ Liouville
restricts to $so(d+1,1)$ of dimension $(d+1)(d+2)/2$. Deep physics; a way of building the algebra library?

**Answer.** Right for the plane, checked rung by rung, with $c=-2\,\mathrm{Re}f'$ (the other order of the commutator gives the user's sign); the
correction: in $d\ge3$ the special conformal letters of the Laplacian need a multiplier on the record (the conformal weight), and in 1D the pure
vector fields give the affine pair alone; the ladder holds no shear and no perspective; the cut at degree 2 is closed (Möbius) and the rung $n=2$
opens the whole ladder. Recorded as (ix); a way to build the library within those bounds.

**Question (user, 12-29, closing).** Different algebras use different families of functions from different laws and approximate the same
unknown differently. With the pipeline (law by evidence and surprise), can we read the "law" of different languages from training sequences of
texts that mean the same in different languages — are languages different algebras that were chosen — and what generated the different sense of
surprise in those populations: what they had seen and trained on in images before?

**Answer (a conjecture, with its test).** In the theory's terms the mechanism exists: the law the evidence selects depends on the prior of the
record (the Gibbs prior in the invariants, 3.2) and on the letters the learner already has (the adapted basis grows from what came before, (iii)),
so two learners with different initial algebras, given the same stream, can settle on different laws — that is the theory's version of the
hypothesis that earlier training (images) shaped the surprise. Whether languages are different algebras, and whether parallel texts would reveal
it, is a test and not a fact: the experiment is two learners, two initial algebras, one stream, compared on the law they reach; it is recorded in
the plan for the code, after the pure game. Nothing in the sources read speaks to the populations; the paper would state only what the test shows.

## 1. The ring of the law: division and factorisation

**Primer.** A *ring* is a set in which one can add and multiply, with the usual rules except that the product need not commute. The polynomials in one
letter $p$ with coefficients that are functions of $s$, multiplied with the rule $pa=ap+a'$ (the Leibniz rule, $[p,a]=a'$), form such a ring: it is the
algebra of the differential operators, Ore's "non-commutative polynomials", $k[\partial]$ in the book, the Weyl algebra of `PolynomialOperator` when the
coefficients are polynomial (0.5). What survives from ordinary polynomials: the *degree* (the order in $p$) of a product is the sum of the degrees; one
can **divide with remainder on the right**: for $L$ and $R$ of orders $n\ge m$ there are unique $Q$ and $\mathrm{rem}$ with
$$L=Q\,R+\mathrm{rem},\qquad \mathrm{order}(\mathrm{rem})<m,$$
(Ore Thm. 6, Lemma 2.1; also on the left in the differential case); Euclid's algorithm then gives a greatest common right divisor (Ore's *cross-cut*) and
a least common left multiple (Ore's *union*), and the degrees add up, $\deg A+\deg B=\deg\mathrm{LCLM}+\deg\mathrm{GCRD}$ (Ore (24)). What does not
survive: a product can be factored in several ways, and the factors are not even determined as elements, only up to a *similarity* (Ore's transform,
below). The non-commutativity is the whole content: $pa\neq ap$ is $[p,s]=1$, the canonical commutator of quantum mechanics with $\hbar=1$ and
$p=\partial_s$ (no $-i$; the $i$ is a matter of convention, our letters are real vector fields).

**Why division matters: a right factor of order one is a solution.** Divide $L$ by $p-u$ with $u$ a function:
$$L=Q\,(p-u)+\mathrm{rem},\qquad \mathrm{rem}\ \text{a function of } s.$$
Apply both sides to $y=e^{\int u}$, which obeys $(p-u)y=0$: $Ly=\mathrm{rem}\cdot y$. So $e^{\int u}$ solves the law **iff the remainder vanishes**, and
the remainder is a differential polynomial in $u$, the *Riccati equation* of the law (Def. 4.6, Ex. 4.7). Dividing is "peeling off a solution". Worked
(check):
- sine law: $p^2+1=(p+i)(p-i)+0$: the remainder is zero, $e^{is}$ is a solution, and $p-i$ is a right factor; likewise $p+i$.
- Airy law: $p^2-s=(p+u)(p-u)+(u'+u^2-s)$: the remainder is Airy's Riccati expression $u'+u^2-s$; no rational $u$ makes it vanish (Kovacic's
  case 4, §2), so the Airy law has no right factor of order one over $\mathbb C(s)$: it is *irreducible*.
- free law: $p^2=(p+\tfrac{f'}{f})(p-\tfrac{f'}{f})$ for every $f=s+c$ (check), and also $p\cdot p$ ($f=1$): **infinitely many factorisations**, one for
  each solution $f$ of $y''=0$, each right factor $p-f'/f$ *being* the solution $f$ written as an operator (Ore p. 495; the book p. 58).

**What a factor of order one can be** (the book, (4.3), Prop. 4.9). A rational solution of the Riccati equation has the form
$$u=\frac{P'}{P}+Q+\frac{R}{S},$$
with $P$ a polynomial whose zeros are at regular points of the law (simple poles of $u$ with positive integer residue: $e^{\int u}$ has a zero there), $S$
a polynomial whose zeros are the singular points of the law, and $Q$ a polynomial (the behaviour at $\infty$): a factor is a logarithmic derivative plus a
rational function supported at the singular points. This is the shape a "peeled" solution can have, and the shape a fit of a factor should assume.

**Three kinds of second-order laws** (Thm. 4.29; Kovacic). Over $\mathbb C(s)$ a law of order two with $G\subset SL_2$ is of exactly one of three kinds:
*reducible*, with a right factor of order one, a rational solution $u$ of its Riccati equation, a group inside the triangular matrices (Kovacic's
case 1; the sine law, with two such factors and a diagonal group); *irreducible with a Liouvillian solution*, no factor over $\mathbb C(s)$ but a solution
$u$ of the Riccati equation algebraic of degree $2,4,6,12$, the group dihedral or finite (cases 2 and 3; the solutions are in closed form after an
algebraic extension of the coefficients); *irreducible with no Liouvillian solution*, $G=SL_2$ (case 4; the Airy law). So "$p^2+1$ and $p^2-s$" are
not two kinds of irreducible factor: the sine law is completely reducible, $(p+i)(p-i)$, and the irreducible factors of any law are of order one (a
peeled solution) or of order $\ge2$ with no invariant subspace (§3).

**Factorisation in general (Ore Ch. II; Jordan–Hölder, p. 58).** Every law is a product of irreducible laws, $L=L_1L_2\cdots L_r$; any two such
factorisations have the same length, with factors *similar* in pairs, and one goes from one to the other by interchanging neighbouring factors:
$AB=(BA_1B^{-1})\,A_1$ when $A=BA_1B^{-1}$. Ore's **transform** $B\,A\,B^{-1}:=\mathrm{LCLM}(A,B)\,B^{-1}$ is the operator that $B$ carries $A$ to: $A$ and
$BAB^{-1}$ have isomorphic solution spaces (the book, Ex. 2.12.7(b): $A_1R=SA$ with $\mathrm{GCRD}(R,A)=1$ is an isomorphism of the modules), and it
behaves like a conjugation: the transform of a product is the product of the transforms (Ore Thm. 16), and if $C$ divides $AB$ then $BCB^{-1}$ divides
$A$ (Ore Thm. 11). A law is *completely reducible* when it is the LCLM of irreducible laws, equivalently when any two of its prime factors can be
interchanged (Ore Thms. 2, 3); every law has a unique product of maximal completely reducible factors (Ore Thm. 7), and the sine law is completely
reducible, $p^2+1=\mathrm{LCLM}(p-i,p+i)$, while the free law is too (LCLM of $p$ and $p-1/s$, say), and the Airy law is irreducible.

**The theorems to keep** (the user's question 4), each with its use for us:
- (a) the right division with remainder and the Riccati remainder (Ore Thm. 6; Def. 4.6): the exact test "is this function a solution of this law", the
  residual of a fit;
- (b) Jordan–Hölder (Ore Ch. II Thm. 1): infinitely many factorisations, the same number of irreducible factors, similar in pairs: the *content* of a
  law is its list of irreducible factors up to similarity, not one factorisation;
- (c) Ore's transform and similarity (Ore (29), Thms. 11, 16): the change of basis at the level of the law;
- (d) complete reducibility = LCLM of primes = interchangeable factors (Ore Thms. 2, 3, 7): the laws whose solutions split into independent families;
- (e) factors $\leftrightarrow$ invariant subspaces of the group, $L_W=\mathrm{wr}(y,b_1..b_t)/\mathrm{wr}(b_1..b_t)$ (Cor. 2.35; §3): the bridge from
  the ring to the group;
- (f) the shape of a factor of order one, (4.3): what to fit;
- (g) the eigenring, $E(L)=\{R:\deg R<n,\ LR=SL\}$ (Prop. 2.13; §4.2.2): the computable test of reducibility, by linear algebra;
- (h) the degree bound $I(n)$ for Liouvillian solutions (Props. 4.18–4.19; Kovacic's $1,2,4,6,12$): the finite list of closed forms a law of order two
  can have;
- (i) the symmetric powers $\mathrm{Sym}^m(L)$, whose solutions are the products of $m$ solutions (Prop. 4.24, 4.26): the law of a product of records;
- (j) the adjoint $L^*$ and the exterior power $\Lambda^{n-1}$ (Ex. 2.2, 2.30): the dual law, our $\dagger$;
- (k) the degree count $\deg A+\deg B=\deg\mathrm{LCLM}+\deg\mathrm{GCRD}$ (Ore (24)): the dimension count of common and joined solutions.
The algorithms themselves (Beke, Kovacic, the rational-solution search of §4.1) are what the game replaces by peeling and fitting; the theorems above
are what it keeps.

**For us.** (a) This is the ring the user named on 12-20 as the root below Lie: the letters (order one in $p$) and the laws live in it, the exact
product of `PolynomialOperator` is its product, and the operations to add are right division with remainder (pseudo-division in the polynomial ring,
0.5), GCRD and LCLM, the transform, and the Riccati remainder (plan §3a). (b) "The law factors into $\prod_i(p_i-\alpha_i)$" of the brainstorm is right
in spirit and wrong in detail: the factors exist, one per solution peeled off, but they are not commuting constants $\alpha_i$; they are functions
$u_i(s)$ of the shape (4.3), the factorisation is not unique, and the factors are determined only up to Ore's similarity, which is a change of basis at
the level of the law (the map between alphabets of `algebra.md` §4, seen from the law). (c) The reducibility of a law is a property of its *solutions*,
not of its coefficients: the next point says which solutions.

## 2. The group of the law: what the solutions can do that the coefficients cannot see

**Primer.** Take the field $k$ of the coefficients ($\mathbb C(s)$, the rational functions: "what is known") and *adjoin* the solutions of the law and
their derivatives: the field $K$ so obtained is the **Picard–Vessiot field** of the law (Def. 1.15; it exists and is unique up to isomorphism, Prop.
1.20, provided no new constants are adjoined). The **Galois group** $G$ of the law is the group of the automorphisms of $K$ that fix $k$ element by
element and commute with $\partial$ (Def. 1.25): the transformations of the solutions that preserve every algebraic and differential relation among
them with coefficients in $k$. Since an automorphism sends solutions to solutions, $G$ acts linearly on the solution space $V$: it is a group of
$n\times n$ matrices, and a *linear algebraic group* (a group cut out by polynomial equations in the matrix entries, Thm. 1.27). The fewer relations the
solutions obey, the bigger the group; precisely, the number of transcendental quantities among the solutions and their derivatives (the transcendence
degree of $K$ over $k$) equals $\dim G$ (Cor. 1.30). Worked:
- $y'=y$: solution $e^s$; it obeys no algebraic relation over $\mathbb C(s)$, and $e^s\mapsto c\,e^s$ preserves the law; $G=\mathbb C^*$ ($GL_1$),
  $\dim G=1$: one transcendental, $e^s$.
- $y'=\frac{\alpha}{s}y$: solution $s^\alpha$. If $\alpha=m/n$ there is a relation, $(s^\alpha)^n=s^m\in k$, and only $c^n=1$ is allowed: $G=\mathbb Z/n$,
  finite, $\dim G=0$ (the solution is algebraic). If $\alpha$ is irrational there is none: $G=\mathbb C^*$.
- the sine law: solutions $e^{is},e^{-is}$ with the relation $e^{is}e^{-is}=1$ (the Wronskian is constant), so $(e^{is},e^{-is})\mapsto(c\,e^{is},c^{-1}e^{-is})$:
  $G=\{\mathrm{diag}(c,c^{-1})\}=\mathbb C^*$, a *torus* inside $SL_2$, $\dim G=1$.
- the Airy law: the only relation is the constant Wronskian, $G=SL_2$ (Ex. 1.46; Kovacic's example of case 4), $\dim G=3$: three transcendentals,
  $\mathrm{Ai},\mathrm{Ai}',\mathrm{Bi}$.
- $y''=0$ and $y'=y/s$: the solutions are already in $k$; $K=k$, $G=\{1\}$.

**What the group tells.** (i) *Solvability in closed form*: the law has a solution by quadratures, exponentials and algebraic functions (Liouvillian)
iff $G^0$, the connected component of the identity, is solvable (Thm. 1.43; Kolchin); for $SL_2$ it is not, which is the precise sense in which Airy
cannot be written in closed form, while every solvable group gives closed forms. (ii) *The Galois correspondence*: closed subgroups of $G$ correspond
to intermediate fields between $k$ and $K$ (Prop. 1.34). (iii) *What is in the Picard–Vessiot field*: exactly the elements whose orbit under $G$ spans a
finite-dimensional space, equivalently the elements satisfying a linear law over $k$ (Cor. 1.38): so the field is the closure of the solutions under
the constructions of linear algebra (sums, products, symmetric and exterior powers, Sec. 2.3), and the group is the symmetry of that whole tower.

**Where the group comes from, analytically.** Around a singular point of the coefficients, continuing a solution along a loop brings it back as a
linear combination of the solutions: the *monodromy* matrix (§5.1; for $y'=\frac\alpha sy$ it is $e^{2\pi i\alpha}$, check). For laws whose singular
points are *regular singular* (solutions of moderate growth, Thm. 5.4, Fuchs's criterion) the Galois group is the **Zariski closure** of the group
generated by the monodromy matrices (Thm. 5.8): the smallest algebraic group containing them. That is the physicist's picture: the group is the
holonomy of the law, the Aharonov–Bohm phases around the singularities, completed to an algebraic group. At an *irregular* singular point (the sine and
Airy laws at $\infty$, where $e^{is}$ and $\mathrm{Ai}\sim e^{-\frac23s^{3/2}}$ grow faster than any power) the group also receives the exponential torus and
the Stokes matrices, the jumps of the asymptotic expansions between sectors (Ch. 8, not read); for the sine law the torus $\mathrm{diag}(c,c^{-1})$ is
exactly the exponential torus of $e^{\pm is}$.

**For us.** The shift $s\to s+t$ is a symmetry of the sine law; on its solutions it acts as $\mathrm{diag}(e^{it},e^{-it})$ (check), which **is** an element
of the Galois group $\mathrm{diag}(c,c^{-1})$. The point symmetry of the law (our letter $p$) and the Galois group act on the solutions by the same
matrices in this case; §6 says when this happens. The group is a property of the pair (law, field of coefficients): change what counts as known (the
chart, the coefficients one allows) and the group changes, which is what §7 says about the chart $t=\tanh\kappa s$.

## 3. The factors of the law are the invariant subspaces of its group

**Primer.** A subspace $W\subset V$ of the solution space is *invariant* under $G$ when $gW=W$ for every $g\in G$. The central fact (Cor. 2.35; Singer's
Prop. 1.3.28): the monic right factors of $L$, the submodules of $k[\partial]/k[\partial]L$, and the $G$-invariant subspaces of $V$ are in bijection; the
factor of a subspace $W$ with basis $b_1,\dots,b_t$ is
$$L_W(y)=\frac{\mathrm{wr}(y,b_1,\dots,b_t)}{\mathrm{wr}(b_1,\dots,b_t)},$$
the law of order $t$ whose solutions are exactly $W$ (the Wronskian quotient is a law with coefficients in $k$ precisely because $W$ is invariant). In
particular: an invariant *line* $\mathbb Cy$ is a right factor $p-y'/y$ of order one, i.e. an *exponential solution* ($y'/y\in k$), i.e. a rational
solution of the Riccati equation (Lemma 4.8, with a character $\chi$ of $G$, $gy=\chi(g)y$); and the law is irreducible iff $G$ acts irreducibly on $V$.
Worked:
- sine law: $G=\mathrm{diag}(c,c^{-1})$ has exactly two invariant lines, $\mathbb Ce^{is}$ and $\mathbb Ce^{-is}$, hence exactly two right factors of
  order one, $p-i$ and $p+i$, and the law is their LCLM: completely reducible (and the eigenring, the endomorphisms of the module, is
  $\mathbb C\oplus\mathbb C$, Prop. 2.40).
- Airy law: $SL_2$ has no invariant subspace of $\mathbb C^2$: no factor, irreducible (and the eigenring is $\mathbb C$, Prop. 2.13).
- free law: $G=\{1\}$, every line is invariant: a right factor $p-f'/f$ for every $f=a+bs$, the infinitely many factorisations of §1.
- $y''+y'/s=0$, i.e. $(p+\tfrac1s)\,p$ (the book's Ex. 2.39(4)): solutions $1$ and $\log s$, group $\begin{pmatrix}1&a\\0&1\end{pmatrix}$ (unipotent,
  $\log s\mapsto\log s+a$), one invariant line $\mathbb C\cdot1$ with no invariant complement: *reducible but not completely reducible*, with the
  single factor $p$ on the right; the book's Ex. 2.14, $(\partial+1+s^{-1})(\partial-1)$, is such a law with a trivial eigenring.

Completely reducible laws are those whose group is *reductive* (Ex. 2.38), and then the module splits into isotypic blocks with the eigenring a product
of matrix algebras (Prop. 2.40); a reducible law with a non-reductive (unipotent part) group has factors that cannot be interchanged. The group also
bounds the search for closed forms: some solution is Liouvillian iff $u=y'/y$ is algebraic over $k$ of degree at most $I(n)$, a number from Jordan's
theorem on finite linear groups ($J(2)=12$, $J(3)=360$; Props. 4.18–4.19), which is where Kovacic's $1,2,4,6,12$ come from (the shortest orbit of a
line under the possible subgroups of $SL_2$: triangular, dihedral, tetrahedral, octahedral, icosahedral; Thm. 4.29).

**For us.** The factorisation of the law *is* the decomposition of its solution space under its group. A reflectionless record, the a posteriori of the
1D game, is in these terms a law $p^2-\ell(s)$ whose group has invariant lines at every energy: in the chart $t=\tanh\kappa s$ of §7 the Jost solutions
$e^{iks}(t-ik/\kappa)=\big(\tfrac{1+t}{1-t}\big)^{ik/2\kappa}(t-ik/\kappa)$ have a rational logarithmic derivative in $t$, so each is an exponential solution
and a right factor of order one, and the law factors at every energy; this is the Galois reading of "reflectionless", to be made precise there.
The eigenring is the thing to compute to find the factors when they exist (§4.2.2: the rational solutions of $B'=BA-AB$), and the Riccati remainder of
§1 is the test for a factor of order one.

## 4. Where the algebra of the law is sourced: the law as a connection

**Primer.** Any law of order $n$ is a first-order system $Y'=AY$ for the vector $Y=(y,y',\dots,y^{(n-1)})$, with $A$ the *companion matrix* (zeros,
a superdiagonal of ones, the coefficients in the last row); conversely every system is a scalar law by a cyclic vector (Prop. 2.9). A change of basis
of $Y$ by a matrix $B(s)$ with entries in $k$ (a *gauge transformation*; the book says a change of basis, not to be confused with the paper's frame, the parameters of the flow) changes $A$ into
$$\tilde A=B^{-1}AB-B^{-1}B',$$
exactly as a gauge potential transforms, and the group does not change. Now the fact the brainstorm asked for. Let $H$ be a connected linear
algebraic group with Lie algebra $\mathfrak h$ (a set of matrices closed under the commutator). **If $A$ takes its values in $\mathfrak h$ — every entry a
function of $s$, the matrix in $\mathfrak h$ at every $s$ — then the Galois group is contained in $H$** (Prop. 1.31), and over $\mathbb C(s)$, when $G$ is
connected, **the Lie algebra of $G$ is the smallest algebraic Lie algebra $\mathfrak h$ such that some gauge brings $A$ into $\mathfrak h(k)$** (Cor. 1.32,
Remark 1.33(2)). The algebra of the law is read off the law once the law is written in the right gauge. Worked (check):
- sine law: $A=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$, a constant matrix generating a one-dimensional algebra; the constant gauge of its eigenvectors
  makes it $\mathrm{diag}(i,-i)$: the Lie algebra of the torus $\mathrm{diag}(c,c^{-1})$, $\dim 1$, as in §2.
- Airy law: $A=\begin{pmatrix}0&1\\s&0\end{pmatrix}=E+sF$ with $E$, $F$ the raising and lowering matrices, which generate $\mathfrak{sl}_2$ (dimension 3),
  and no gauge lowers it: $G=SL_2$.
- $y'=y/s$: $A=1/s$ lies in $\mathfrak{gl}_1$ (dimension 1), but the gauge $B=s$ gives $\tilde A=B^{-1}AB-B^{-1}B'=0$: the algebra is $0$, $G=\{1\}$. The
  algebra generated by the coefficient matrices in a given gauge is only an *upper bound*; the gauge that lowers it is the rational solution.

The physicist's reading: $A$ is a gauge potential on the line with values in a Lie algebra, the law is the parallel transport $Y'=AY$, the Galois
group is the holonomy group of the connection (completed to an algebraic group), and the proposition says that the holonomy algebra is the smallest
algebra in which the potential can be written in some gauge — the analogue, on a one-dimensional base where there is no curvature, of the
Ambrose–Singer theorem that the holonomy algebra is generated by the curvature (from memory; to read before citing). On the line the holonomy comes
from the singular points (monodromy, §2) and from the transcendence of the solutions (Stokes), not from curvature.

**For us.** This is the Galois side of "the algebra from the law" (the user's point 2 of 12-17 and the brainstorm of 12-20): the algebra of the
Galois group is sourced from the law as the minimal algebra of its connection matrix over all gauges. `from_law` is the other side: the algebra of the
point symmetries of the scalar law in the chart. The two are different objects (§6), and the first one is what governs the factorisation (§3). A
computable piece for the code: the algebra generated by the coefficient matrices of $A(s)=\sum_iA_is^i$ (an upper bound for the Galois algebra, exact
when no gauge lowers it), from `Algebra::from_rule` on the matrices.

## 5. The law written from the letters

**Primer.** The converse of §4: given a group, write a law that has it. For a connected semisimple group $G$ with Lie algebra
$\mathfrak g=\mathfrak h\oplus\bigoplus_\alpha\mathbb CX_\alpha$ (a Cartan subalgebra $\mathfrak h$, the commuting letters that can be diagonalised
together, and the root vectors $X_\alpha$, the raising and lowering letters, $[h,X_\alpha]=\alpha(h)X_\alpha$), Mitschi and Singer's Theorem 11.30 says:
$$Y'=(A_0+A_1s)\,Y,\qquad A_0=\sum_{\alpha\ne0}X_\alpha,\quad A_1\in\mathfrak h\ \text{generic},$$
has Galois group exactly $G$. Why: $A$ takes values in $\mathfrak g$, so $G_{\mathrm{law}}\subset G$ (§4); a polynomial $A$ gives a connected group
(Lemma 11.32: the only singular point is $\infty$); and "the Lie algebra $\mathfrak g$ is generated by $A_0$ and $A_1$", so that no proper subgroup can
contain the group of the law (the argument uses a representation, a *Chevalley module*, in which every proper subgroup fixes a line and $G$ does not,
Def. 11.33, Lemma 11.34). Example 11.35: for $SL_2$, $A_0=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ (raising plus lowering), $A_1=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$
(the Cartan letter), and
$$Y'=\begin{pmatrix}s&1\\1&-s\end{pmatrix}Y\quad\text{has group }SL_2.$$
Worked (check): eliminating $y_2=y_1'-sy_1$ gives the scalar form $y''=(s^2+2)\,y$, a Weber (parabolic cylinder) law. Kovacic's test confirms the group:
$r=s^2+2$ has no finite pole and order $-2$ at $\infty$, so only cases 1 or 4 are possible; in case 1 the exponents at $\infty$ are
$\alpha_\infty^\pm=\frac12(\pm\frac ba-\nu)=\frac12,-\frac32$, not non-negative integers, so case 1 fails and the group is $SL_2$; the same numbers come
out of the Hermite ansatz $y=e^{\pm s^2/2}P(s)$, whose polynomial $P$ would need degree $\frac12$ or $-\frac32$. (For Weber's law $y''=(\frac{x^2}4+a)y$ the ansatz $e^{\mp x^2/4}P$ needs $a=\mp(d+\frac12)$, a half odd integer, the Hermite case,
check; here, in the variable $x=\sqrt2\,s$, $a=1$.)

**For us.** This is the user's picture of 12-20 in the sources, and it is more specific than the picture: the law of a group is *one Cartan letter
times the coordinate, plus the sum of the ladder letters*, and nothing else is needed. In our words: the letters of an `Algebra` in a representation
(the matrices $Q_{\mathrm{mat}}$ of `implementation`), one of them multiplied by $s$, the others summed, give the connection of the law of that algebra;
the law is linear in the coordinate. For the general group the same holds with poles added, $Y'=(\sum_iA_i/(s-a_i)+A_\infty)Y$, $A_i\in\mathfrak g$
(Thm. 11.28; Singer's Thm. 1.6.12), the number of poles being the number of generators the group needs beyond its connected part. Not every law of a
group is of this form (Airy is $E+sF$, the two ladder letters without the Cartan one, and has $SL_2$ too); the theorem gives one law per group, the
simplest. The inverse question — given the law, the group — is §4; the two together are the weak master equation of the brainstorm: the group and
its law determine each other, through the Lie algebra, with the gauge as the only freedom.

## 6. The two algebras of a law, and when they coincide

**Primer.** The *point symmetries* of a law (Olver Ch. 2; `Algebra::symmetries()`) are the vector fields $X=v(s)p$ on the coordinate whose flow maps
solutions to solutions, $[X,L]=c\,L$; they act on the independent variable (and, for Olver, on the dependent one too). The *Galois group* acts on the
solutions by constant matrices and fixes the coordinate. They answer different questions: "which motions of the coordinate leave the law as it is"
versus "which rearrangements of the solutions are invisible from the coefficients". Two facts set them apart:
- (a) For ordinary laws, the point symmetries in the full sense of Lie do not see the law: every linear second-order ODE is mapped to $y''=0$ by a point
  transformation built from two of its solutions, so all share the same eight-dimensional algebra $\mathfrak{sl}_3$ (Lie's theorem on linearisable
  equations; Olver's example of $y''=0$; from memory, to read before citing). What makes `symmetries()` informative is the *filter*: generators acting
  on $s$ only, with polynomial coefficients, in a fixed chart. With that filter (check, `check_law_primer_symmetries.cpp`, degree $\le3$): the sine
  law has one letter, $p$ (the shift), strict and weak; the Airy law none; the free law $p^2$ has the shift strictly and the shift plus the dilation
  $sp$ weakly; the Weber law $p^2-s^2-2$ of §5 none.
- (b) The Galois algebra does not depend on the chart within the field (any rational change of $s$ gives an isomorphic group) but depends on the field
  of coefficients; it has dimension $1$ for the sine law, $3$ for Airy, $0$ for the free law, $3$ for Weber.

So the two algebras are not even of the same size: the sine law has one of each (and they *coincide* on the solutions, §2: the shift acts on $V$ as the
Galois torus); the Airy law has no point letter and a three-dimensional Galois algebra; the free law has two point letters and no Galois algebra. The
rule behind the sine case: when a point symmetry $X$ commutes with $L$ *and* leaves the field of coefficients fixed (constant coefficients: the shift
moves $s$ but not the coefficients of $p^2+1$), its action on $V$ is a differential automorphism over $k$ of the solutions' field, hence an element of
$G$; its generator is then in the Galois algebra. For Airy the coefficient $s$ moves under every motion of the coordinate, so no point symmetry lands
in $G$, and the three transcendentals of $\mathrm{Ai},\mathrm{Ai}',\mathrm{Bi}$ give $G$ its dimension with no coordinate motion behind them.

**For us.** (i) The letters of the game are motions of the coordinate: concepts are shifts in their own chart (11.1(a)), and the law is their Casimir
with a value; this is the *point* side, and `from_law` is right to look there. (ii) The Galois side governs what the law's solutions are and how it
factors, i.e. the a posteriori: which records are reflectionless, which laws are solvable in closed form (the soliton series), which are not (Airy-like
records: a law whose solutions are new transcendentals). (iii) The bridge is the case of §2: for a law with constant coefficients in the straightened
chart — our laws, by 11.1(a) — the letters act on the solutions as elements of the Galois group, and the Galois algebra of the law *is* the algebra
of the letters restricted to the solution space (for $p^2+\kappa^2$: one letter, one-dimensional torus). The master equation of the brainstorm, if it
exists, lives in the relation between the two algebras: the point algebra fixes the chart and the law, the Galois algebra fixes the solutions. To
settle with the user: whether the game needs the Galois algebra as an object in the code (the eigenring, the factors), or only the point algebra and
the factorisation as a test.

## 7. The chart: the holonomic class

**Primer.** A function is *D-finite* (holonomic in one variable) when it satisfies a linear law with polynomial coefficients, equivalently when it
and its derivatives span a finite-dimensional space over $\mathbb C(s)$ (Stanley Def. 1.1, Thm. 1.2), equivalently when the coefficients of its series
obey a recurrence with polynomial coefficients (Thm. 1.5); in several variables, when its annihilator in the Weyl algebra leaves a module of the least
possible dimension (Zeilberger, Bernstein). The class is closed under sum, product, derivative, integral, Hadamard product, and composition with an
*algebraic* inner function (Stanley Thms. 2.3, 2.7, 2.10; Zeilberger Props. 3.1–3.5), and not under reciprocal, square root, composition of two of its
members, or compositional inverse ($\sec$, $\tan$, Stanley Ex. 2.5–2.6); a D-finite function continues analytically outside the zeros of the leading
coefficient, so a function with infinitely many poles is not D-finite (Stanley §4(a)). This is the class of functions that a finite law $L(s,p)F=0$
annihilates, the "general law" of the brainstorm, and the limit $n\to\infty$ is where the class ends.

**Worked (check).** The reflectionless record $\ell=2\kappa^2D\,\mathrm{sech}^2\kappa s$ has poles at $s=i\pi(2m+1)/2\kappa$ for every integer $m$: not
D-finite in $s$, and neither are the solutions of its law (they carry $\tanh\kappa s$). In the straightened coordinate $t=\tanh\kappa s$,
$\mathrm{sech}^2=1-t^2$ and $p_s=\kappa(1-t^2)p_t$, and the law $-p_s^2-2\kappa^2\mathrm{sech}^2\kappa s-E$ becomes
$-\kappa^2(1-t^2)\big[\tfrac d{dt}(1-t^2)\tfrac d{dt}+2-\tfrac{m^2}{1-t^2}\big]$ with $m^2=-E/\kappa^2$: the associated Legendre law with $\nu=1$, polynomial
coefficients, D-finite solutions (the Legendre functions; the bound state $E=-\kappa^2$ is $m=1$, $\mathrm{sech}\,\kappa s=\sqrt{1-t^2}=P_1^1$).

**For us.** The holonomic class is a statement about the chart: the law and the records of the 1D game are in it in the chart in which the concept is
a shift (11.1(a)), not in the chart in which they are first written, and the class is closed under algebraic changes of coordinate only ($\tanh$ is
not algebraic in $s$). So the general law $L(s,p)$ of the brainstorm is to be written in the straightened chart, and the Galois group of §2 is to be
taken there: for the Legendre law with $\nu=1$, $m=1$ the solutions are algebraic and Liouvillian (a finite or solvable group), which is the Galois
reading of "the bound state is simple".

## 8. What this suggests for the code and the paper (to settle with the user, not done)

**Code.** In `PolynomialOperator` (1D first): right division with remainder, the Riccati remainder of $p-u$, GCRD and LCLM by Euclid, Ore's transform;
in `Algebra`: the algebra generated by the coefficient matrices of a connection $A(s)=\sum_iA_is^i$ (`from_rule` on matrices; the upper bound of §4),
and the eigenring of a law (the rational solutions of $B'=BA-AB$) as the test of reducibility (§3). `symmetries()` stays as it is, with the scalar part
to add. The game's records: the Galois reading of reflectionless (§3), to be checked on the soliton law in the chart $t$.

**Paper.** The rewrite of 3.2–3.4 in 1D, planned, now with a starting point: the law in the straightened chart, written in the ring of §1; the letters
from the law (point side, `from_law`) and the group of the law (Galois side) as the two algebras, with the bridge of §6 for laws with constant
coefficients; the factorisation as the a posteriori (§3); the law from the letters (§5) as the statement that an algebra determines its law up to the
gauge, which is the weak master equation. All of it to cite at the base: Ore 1933, Picard–Vessiot via van der Put–Singer, Kovacic 1986, Mitschi–Singer
(Thm. 11.30), Stanley 1980, Zeilberger 1990; the Lie-theorem and Ambrose–Singer remarks only after reading.
