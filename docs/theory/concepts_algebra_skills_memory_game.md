# Concepts, algebra, skills, memory, and the game

A working paper opened on 2026-12-12 from the user's message of the morning (09:27), to refine what the algebra adds to
the understanding of concepts before the manuscript is updated. It rests on `algebra.md` (the algebra of the concepts,
records as representations), `algebra_primer.md` (the notions) and `text_in_transformers.md` (where text sits, the run
on GPT-2). Every number comes from `check_ladder_of_algebras.py` (results in `check_ladder_of_algebras_results.txt`);
statements from the literature are from memory and marked, and nothing enters the manuscript before it is checked.

---

## 1. The thesis (the user's, in his words made short)

An invariant is a polynomial in the elements of an algebra, and the algebra has to close for the invariants to be
finite in number. The closure, with the dimension $K$ of the algebra, is then what sets the stages of learning: the
smaller the algebra, the fewer the elements to combine, and a set of letters that does not close is the hard case. The
simplest algebra that can be learned from data is the one of $x$, $p$ and $1$ (G2: the data are $x$, and a shift is the
one concept beside the identity). To learn a concept one has to play the game, and to play the game one needs a
**skill**, something that aligns the record to the held record. A child's first skill is the eyes, which align without
memory, because the world holds the held record in front of them; this is why images come first. The next skill is the
hands, which select and turn, with the molded shape of a toy as a teacher: the invariants of G3. Text comes last because
it is a flow that nothing outside holds: the skill it needs is memory, the hardest to learn how to use. So concepts and
algebra go together, and the natural classification of concepts is by the algebra in which they are invariants and its
dimension, which sets the ladder of learning seen in humans. Software learns otherwise, one skill (gradient descent)
and everything in memory: fast, and expensive in resources; humans, many skills and time. The question is the optimum
between the two: given an algebra and its closure, the best complete set of concepts and invariants to learn, at the
least resources and the fastest execution; and for text, a 1-D flow with the algebra of shifts, whether a bump with a
shift is that best skill.

## 2. The ladder of algebras, computed

Each rung adds a concept to the ones before. (In the names of `generators_and_laws.md`, 12-12: a rung adds a generator $Q_{\rm op}$, and
the invariant that it demotes to an amount is a law $Q_{\rm law}$ of the algebra below, whose value was fixed and becomes a coordinate.) On the exact tables, for the plane, and for one coordinate:

| rung | $K$ | signs of Killing | commutators | derivations | index | invariants up to degree 2 |
|---|---|---|---|---|---|---|
| the shifts $p_x,p_y$ | 2 | (0, 0, 2) | 0 | 4 | 2 | 6 of 6 products |
| + the turn $J$ | 3 | (0, 1, 2) | 2 | 4 | 1 | 2 of 10 |
| + the dilation $D$ | 4 | (1, 1, 2) | 2 | 4 | 0 | 1 of 15 |
| + the shears and stretches (affine) | 6 | (3, 1, 2) | 5 | 6 | 0 | 1 of 25 |
| Heisenberg $x,p,1$ (one coordinate) | 3 | (0, 0, 3) | 1 | 6 | 1 | 1 of 6 |
| degree two $1,x,p,x^2,xp,p^2$ | 6 | (2, 1, 3) | 6 | 6 | 2 | 1 of 15 |

(The index is the number of independent invariants an algebra has in all, $K$ minus the generic rank of
$\sum_cf_{ab}{}^c\xi_c$; the last column counts those among the products of at most two letters, the constant 1 included.)

Four things the table says, which are the thesis in the algebra's own terms.

1. **Learning a concept demotes an invariant to an amount.** With the shifts alone, every product of $p_x$ and $p_y$ is
   an invariant: the whole spectrum of a picture, its orientation included, is what the learner holds as "the thing";
   two turned copies are two things. Once the turn is learned, orientation becomes a coordinate of the frame, the two
   copies are one thing, and the invariants fall to one, $p_x^2+p_y^2$. With the dilation, that one goes too: at the
   similarities nothing polynomial is invariant, and what the learner holds of a thing is its orbit. Each rung has fewer
   invariants and more frame: this is abstraction, and it is a number of the algebra.
2. **How many invariants a stage must learn is the index.** Two for the shifts (the spectrum in each direction), one
   for the plane, none for the similarities and the affine maps, one for Heisenberg (the constant: nothing to learn but
   the representation), two for degree two. The question "what is the complete set" has an answer at each rung, and it is
   finite because the algebra closes (§6 of `polynomial_concepts.md`: degree two closes, three does not, and there the
   learner must cut: the packet).
3. **The order within a rung is the structure of the algebra.** The part that commutes comes first (the shifts, a bag:
   zero commutators, Killing zero) and the part that turns it after (the turn, one compact direction). This is the
   decomposition of an algebra into its radical and its semisimple part (Levi, from memory), and it is the eyes-then-hands
   order, derived.
4. **Closure is the criterion of a stage.** A rung whose letters close has finitely many invariants and a finite
   grammar (the constants); a letter that does not close generates without end (G5), and the learner has to cut, which
   is the hard case the thesis names. Degree two in $(x,p)$ is the last finite rung; beyond it, the packet.

So the ladder by $K$ is $2\to3\to4\to6$ for the plane, and the thesis that the stages of learning follow it is a
hypothesis with a precise content: *at each stage the learner holds the invariants of the current algebra, and a new
concept is learned when one of them is given up for an amount.*

## 3. Skills: an implementation supplied by the body

Section 3.1 of the manuscript separates the concept from its implementation. A **skill**, in the thesis, is an
implementation that the body supplies: a way to apply $e^{sQ}$ without computing a matrix.

- **The eyes implement the shifts**, and they do it on the sensor: moving the eye by $-s$ is the same as moving the
  record by $+s$ (the group law), and the world keeps the held record in front of the child. No memory is needed, and
  the game of Section 3.5 runs with the stream itself as the held record. The moment the two eyes are aligned and move
  together is the moment the first concept is implemented; the invariants of that stage are everything else.
- **The hands implement the turns and the selections.** Grasping is a selection (a part of the scene, with its support);
  turning the object in the hand is $e^{\theta J}$ applied to the thing instead of the picture. The molded shape of the
  toy is a held record *told*: a teacher, in the sense of §8a of the note (a rule told saves a concept learned); what the
  child fits into it are the invariants of G3, and the stage is supervised by the toy.
- **Memory implements a flow that nothing outside holds.** A text, heard or read, goes by; no eye can hold it in front
  of the learner, and the held record has to be kept inside. This is why the skill is harder: the eyes and the hands are
  driven by movements the body already has; memory is a representation the learner has to make.

**What memory must be, for a 1-D flow with the algebra of shifts.** The algebra is Heisenberg ($x$ the position in the
flow, $p$ the shift, $1$), its invariants are trivial (index 1, the constant), so there is nothing to learn at this rung
but the *representation* itself; and that representation is unique up to a change of basis (the theorem of Stone and
von Neumann, from memory), so the question is which basis holds a shift-invariant flow on finitely many numbers at the
least cost. The answer of `algebra.md` §5 and §10: the shift has no exact finite representation except through its
compact part, rotations $e^{i\omega t}$; the state of least uncertainty between $x$ and $p$ is a Gaussian bump; the
representation that holds both a place and a phase is the bump with a wave, the Gabor frame; and no orthonormal basis
of that kind exists (Balian and Low), so the representation is redundant, and the redundancy is the memory. *The bump
with a shift is the optimal skill for this rung in the sense of the uncertainty, and the resource it cannot avoid is
the one the thesis names.* What rhythm is, in this picture (§9 of the text note), is the phase of that wave.

## 4. The developmental record (from memory; to read before any of it enters the paper)

| landmark | age | in the thesis |
|---|---|---|
| the two eyes coordinated, binocular vision | 3 to 4 months | the shifts implemented: G1, G2 |
| reaching and grasping | 4 to 6 months | selections |
| hearing: the categories of the sounds of the mother tongue; words cut out of the flow by transitional probabilities (Saffran, Aslin and Newport 1996; Kuhl) | 8 to 10 months | the auditory flow learned *as a flow*: shifts and rhythm, before any meaning |
| first words | about 12 months | words placed in the frame of the senses |
| shape sorters | about 18 months | the invariants of G3, with the toy as teacher |
| conservation of number, volume, mass (Piaget) | 5 to 7 years | invariants under transformations learned late: the upper rungs |
| a model trained on one child's own video and audio learns grounded words (Vong et al. 2024, read in the package) | | grounding before meaning |

Where the record agrees with the thesis: the order eyes, hands, shapes, and the late conservation. Where it asks for a
refinement: hearing is learned early and *as a flow* (the sounds, the segmentation, the rhythm) before the eyes have
finished; what comes after vision is not text but the **meaning** of words, their place in the frame of the senses. So
the ladder is better stated as *grounding before meaning* than as *images before text*: the flow of sound is a 1-D
flow learned with the same algebra of shifts as the first rung of vision, and memory for it (the sounds of one's
language) is in place early; the hard, late step is the map from that flow to the frame, which is Section 3.6.

## 5. The fixed points in a transformer, and the line for the manuscript

The run of `text_in_transformers.md` §7a says what the fixed points of a transformer are: the pairs of a key and a value
of its feed-forward layers, a pattern of the input and the step it asks for, stored one by one, and read by a gate that
interpolates between them; the attention of a head reads the records of the context in the same way, with keys made
from the data (the feed-forward layer is attention over persistent vectors: Sukhbaatar et al. 2019, from memory). Points
that are one record moved by a transformation are stored as many: this is what Section 3 saves, and what the memories-
as-orbits reading of 12-11 claims.

**The line proposed for Section 2 of the manuscript** (the passage "The matrices that a network learns ... are fixed
points as well", lines 187 to 189 of the source), to be applied when the user says so, after the archive:

> In a transformer the fixed points can be named: its feed-forward layers hold pairs of a key and a value, a pattern of
> the input and the step it asks for, stored one by one and read by a gate that interpolates between them [Geva et al.
> 2021]; the attention of a head reads the records of the context in the same way. Points that are one record moved by a
> transformation are stored as many.

## 6. Software against humans, and the optimum

A network learns with one skill, gradient descent, and puts everything in memory: the fixed points of §5, one per
pattern, with the growth of the memory that Section 2 counts. A human learns with many skills and time, and keeps
concepts. The algebra says what the optimum between the two is made of: for each rung, the number of invariants to hold
(the index), a basis adapted to the chain (the commuting part first, the part that turns it after), and a representation
chosen for the machine rather than for the body. A machine is not bound to eyes and hands; it is bound, as the body is,
to the rule $[p,x]=1$, which is why its best representation of a 1-D flow is the same bump with a wave, and why its memory
is redundant by the same theorem. The choices that remain free are those of §8c of the note: the centre, the scale and
the axes of the window, which the data fix.

## 7. The question, and how far the theory answers it

*Given an algebra of concepts with its closure, what is the best complete set of invariants and concepts to learn?*

- The invariants: finitely many, as many as the index, generated by polynomials of bounded degree (for the compact
  algebras, of degrees fixed by the algebra: 2 for the turns, $2,\dots,n$ for $\mathfrak{su}(n)$); `Algebra::invariants`
  finds them up to a degree and the index says when the set is complete.
- The concepts: a basis of the algebra; the best one is adapted to the chain of subalgebras (abelian part first, then
  what acts on it), which is also the order in which a learner can find them from the records (a bag, then the
  constants that bind it).
- The representation: fixed by the algebra up to the symmetries of its grammar (G11, Schur) and by the uncertainty of
  $x$ and $p$; what the data fix is the window.
- Open: whether the learner can *find* the rung it is at (the dimension of the closure of what it has learned, measured
  by `close()` on the concepts found from the records: G7 measured on pictures); how a stage ends and the next begins (an
  invariant that stops being invariant across the data: a turned copy that is the same thing); the resource cost of each
  rung for a machine, against its cost for a body.

## 8. What this asks of the code, later

| class | addition | for |
|---|---|---|
| `Algebra` | `index()`: the number of independent invariants; `radical()` and `chain()`: the commuting part and the order of the letters | §2, §7 |
| `Game` | an active alignment: move the sensor (the window of the stream) instead of the record; a mode with no memory, where the stream holds the held record | §3, the eyes |
| `Implementation` | the hands: $e^{\theta J}$ applied to a part with its selection | §3 |
| `Frame` (text) | the frame of a 1-D flow as a Gabor frame: bumps with phases, redundant by design | §3 |
| `Potential` | the orbit form of the memories, one bump moved by the concepts | §5, text note §9 |

Nothing changes in `Concept` or `Algebra` now.

## 9. What might enter the manuscript (to discuss), and names to check

1. Section 2: the line of §5 (the fixed points of a transformer named).
2. Section 3.1 or the SI: the ladder of algebras as the classification of concepts by the algebra in which they are
   invariants, with the table of §2; learning a concept as demoting an invariant to an amount.
3. Section 3.5 or a new short section: skills as implementations supplied by the body; why the game can run without
   memory for the senses and not for a flow; memory as the representation of Heisenberg.
4. Section 3.6: grounding before meaning, with the developmental record once read.

**Names quoted from memory, to check on sources:** Levi (the decomposition); the index of a Lie algebra (Dixmier);
Stone and von Neumann; Gabor 1946; Balian and Low; Sukhbaatar et al. 2019 (persistent memory); Saffran, Aslin and
Newport 1996; Kuhl (the sounds of the mother tongue); Piaget (conservation); the ages of binocular vision, grasping and
shape sorting (a textbook of child development).

## 10. The turn of 2026-12-14: the Casimir as what is felt and kept, the concept as a letter, teaching as a fixed sequence

*The user's picture of 12-14 (16:16), in his order, with Claude's precisions in brackets. Every number from
`check_casimir_as_pheromone.py` (results in `check_casimir_as_pheromone_results.txt`). Olver §1.3 (pp. 24–34, the user's PDF) read
on 12-14 for the definitions used here and in the manuscript: the flow $\Psi(\varepsilon,x)$, (1.9)–(1.11); the generator from the
flow, (1.12); $\exp(\varepsilon\mathbf v)x\equiv\Psi(\varepsilon,x)$, (1.13)–(1.15); the linear vector field
$\mathbf v_A=\sum_{ij}a_{ij}x^j\partial_i$ with flow $e^{\varepsilon A}x$ (p. 29); the rotation $-y\partial_x+x\partial_y$ (p. 29); the
straightening, Prop. 1.29; the action on functions and the Lie series, (1.17)–(1.18); the bracket, (1.27)–(1.28), Prop. 1.32.*

**10.1 The correction.** A concept is a generator, $Q_{\rm op}$, a letter of an algebra. The law is not a property of one concept:
it is a Casimir of the algebra, which commutes with every letter and is therefore shared by all of them, with a value on a
family of records. "One law, many $Q_{\rm op}$" is the definition of a Casimir. What was wrong in `generators_and_laws.md` §1 and
in 3.1 as rewritten on 12-12 was the attribution, not the mathematics: the pair (generator, law) is (letter, invariant of the
alphabet), and the invariant belongs to the alphabet. The law was not used in training, which was the sign. [Precision: for one
generator alone every polynomial in it commutes with it, so the Casimir is degenerate; the invariant is a real thing only for an
algebra of at least two letters. The two shifts of the eye are the first one, and their invariant that survives the next rung is
the Laplacian, $p_x^2+p_y^2$ (check 1).] Harnad's invariants (the manuscript's 3.6) are then not our concepts: many concepts map
one invariant. What they are is the subject of this section.

**10.2 Why the turn after the shifts, and what drives the choice of the next game (the user's questions a, b).** When a concept is
learned something persistent begins to be built: the invariants of the algebra it belongs to, its Casimirs. They are felt, as a
pheromone is: the ant that returns has passed twice on its path and its trace is stronger; the next ant follows the stronger
trace; the colony finds the food as a byproduct. The next game a child plays is the one that feels the strongest Casimir, the
one that keeps building what already pervades its senses; closing the algebra is following the trace; learning is the byproduct.
[The rule is computable: the next letter is one that *keeps* the Casimir already built, i.e. commutes with it, the centralizer.
Among the six affine motions of the plane the ones that commute with the Laplacian are exactly $p_x$, $p_y$ and $J$ (check 2): the
turn is the unique next letter after the shifts; the dilation rescales it, $[\Delta,D]=2\Delta$, the Casimir demoted to an amount,
as §2 found; the shears break it. The invariants of degree $\le2$ along the ladder are 6, then 2 (the constant and the
Laplacian), then 1 (check 5): the Laplacian is what the turn keeps and the dilation demotes. So "the turn feels the same Casimir
as the shifts" is a theorem, and the order of the ladder follows from it.]

**10.3 How the turn game is taught.** A parent takes a shape, shows the rotation, shows the motions that put it in the mould.
No labels, no key–value pairs: a temporal sequence, fixed by the teacher, $z(t)=e^{s(t)Q}\bar z+$ noise, with the concept shown
and the frame $s(t)$ unfolded slowly and repeated. The child is attracted to it because the game feels the Casimir it has built.
What the child fits is not a new free $R$ as in the second step of Eq. 8 as written, but *which letters act*, from a library, the
alphabet of the algebra that shares the Casimir it feels, with the frame $s(t)$ the teacher shows; by repeating, it builds the
Casimir and learns to close the algebra. This is a simpler game (alignment from a library) with a harder mathematics (a sequence
of operators chosen from an algebra, fitted to a stream), the same step as from the Fourier transform to the inverse scattering
transform: a spectral transform on an operator rather than on a function. [The Lax pair of Eq. 16 is already that setting; what
changes is that the unknown is the membership of the operator in the library, not its entries. In the code: `Algebra` gives the
alphabet, the game selects the letters and their frames.] **A concept, in this view: an operator $Q_{\rm op}$ that is a letter of an
alphabet made by an algebra that shares an invariant, a Casimir, a shape that pervades the senses and can be kept building.**

**10.4 The law, as an adult: the harmonic oscillator.** The Casimir keeps building after the algebra is closed. The most used
equation of physics is the harmonic oscillator; every model is derived the same way, from general equations by peeling away
the concepts in excess, the approximations, until the familiar shape appears, and the applications live in that limit. [One
word to change: $p^2+x^2$ is not a Casimir of the Heisenberg algebra $[1,x,p]$, whose only Casimir is the central 1 (check 4).
What is true, and stronger: the oscillator is the **Casimir of the translations with its value**: on the line $p^2=-\omega^2$, the
shifts of time, with solutions $\cos\omega t,\sin\omega t$ (check 3); on the plane $p_x^2+p_y^2=-k^2$, the Casimir of the eye's
algebra fixed, the Helmholtz equation of waves and harmonics (check 3). So the oldest and strongest Casimir is the one of the
first algebra the eye closes, and the oscillator is that Casimir fixed. The peeling is, in these terms, restricting to the sector
of the lowest root near a fixed point: linearization, the matrix $A$ of p. 29 of Olver and its minimal polynomial.] The tendency
of the field to reduce phenomena to a few models that are always the same is, in this view, the feeding of the Casimirs most of
us have grown since babies.

**10.5 One Casimir shared by different algebras: meaning, and translational research.** The Casimir is what says "these mean the
same": concepts from different fields with the same Casimir can be used in the same game of peeling to the same held record,
which is why translation between fields is fruitful (a letter never used in a field, with the right Casimir, fits where the
field's own letters do not). How to choose the letters and when to stop is open; the simplest principle is to grow the Casimir:
the best set is the one spanning the fewest Casimirs, a few strong ones rather than many weak. [The number of independent
Casimirs of an algebra is its index, computed in §2 (2, 1, 0, 0 along the ladder); whether "few and strong" is best for a
machine is where the theory may take a turn that humans did not, and it is not for the paper until it has a computable form.]

**10.6 Training and learning.** There is no labelled against unlabelled; there is temporal continuity, and a teacher who fixes a
sequence and points to the letters and the frame. For a baby the pointing is easy, few letters; for an adult it is a
combinatorial fit from a large library, with the memory as the library (its algebra, §3–§5 of `algebra.md`); the advantage of
the adult is that the form of the letters is fixed in advance by the library, and the library underpins the Casimirs being
grown. Claude's own steps in mathematics are this game: a temporal sequence of abstract letters unfolded on a frame the reader
replicates. What AI does today is read input–output pairs as key–value; what it must do is read them as a temporal succession
with letters and a frame: the game behind the data. Labels are selections, concepts with their own $Q_{\rm op}$, $s(t)$ and held
record.

**10.7 For the manuscript (applied 12-14, see `equation_check.md` §44).** The opening of Section 3: temporal data
$z_i(t)$ with noise only; teaching data first (a sequence fixed by a teacher, from which the letters and $s(t)$ are learned),
then practice on sequences one sorts alone or leaves unsorted; no $F$, no labels. Section 2 stays, with the remark that the
predictor fixes its sequence by the pair $(x,y)$, a key and a value, which is a different model of learning. 3.1: Eq. 6 with its
first two parts only; the concept defined as a generator in the sense of Lie ((1.12) of Olver in our notation, $Q=v(x)\cdot p$
with its flow), the linear vector field of p. 29 as the matrix, its minimal polynomial the differential equation of the orbit;
the invariant of an algebra as its Casimir; the text cut to the core. 3.2: one game, peeling the letters to see the same held
record; the library game to be developed. 3.3: the first step only, with temporal data. 3.4 as it is; 3.5, 3.6, 3.7 kept until
the library game is set. The notes `generators_and_laws.md` and `lie_primer.md` corrected in their attribution of the law.

**10.8 Questions to search later, not for the paper.** (i) Whether the Casimirs appear in the brain as a few persistent rhythms,
reinforced by every game that rests on them (Buzsáki is in `text_in_transformers.md` §9; nothing read on this point). (ii) Whether
repetitive patterns unrelated to any Casimir, loud repetitive music for one, weaken learning: the user recalls reading so; no
sound literature known to either of us; a hypothesis, not a claim. (iii) What Harnad's invariants are in these terms, with the
paper re-read.

**10.9 For the code (applied 12-14).** The law leaves `Concept`: a concept is `op()` with its kind, `shift()`, `turn()`, the bracket,
and `implementation(family)` as $Q_{\rm mat}$; the polynomial invariants are `Algebra::invariants()`, where they belong, and the
minimal polynomial of an implementation (the law with its value and unit) returns there when the game needs it. Later: the
library game (the selection of letters from an alphabet over a stream) and the centralizer as the rule for the next letter
(`Algebra::centralizer(C)`), both after the user's reading of `Algebra`.

**10.10 Three points of the user, 12-14, 16:47.** (i) *Helmholtz:* the waves, the simplest algebra a wave physicist ever built, are the
Casimir of the eye's algebra with a value; a sign of the right turn. (ii) *The pheromone rule is learning the alphabet:* first the ABC of
$[p_x,p_y,J]$, then, on text, the same again: letters, then words, then sentences, the algebras of each. (iii) *Teaching gives no frame:* a
teacher can only give temporal continuity, a sequence ordered so that $s(t+1)$ from $s(t)$ is easy to follow; the frame stays to be found.
Eq. 9 of the manuscript corrected accordingly (archive `games_of_concepts_before_teaching_term_2026-12-14.tex`): one sum $\ln p(\mathbf z_t)$
over teaching and practice alike, the two stages differing only in who ordered the stream. (iv) *For the code, to assess when `Implementation`
comes:* every reversible concept is $Q=v(\mathbf x)\cdot p$ and is a shift in its own coordinates (Prop. 1.29 of Olver), so the game could be
played in the straightened coordinates of one concept at a time, which is what active alignment does and what spares memory; whether it
is better than a basis in which the generator is diagonal, or the same thing, is to be measured, not assumed.

## 11. The game as the constant of the theory (user, 2026-12-15, 12:20): Eq. 6 and Eq. 7 reconciled, 3.1 to 3.3 one subsection

**The clash the user found.** Eqs. 6 and 7 of the manuscript have the same form, $e^{sQ}$ on a held record, and were read as one thing;
but in Eq. 6 the data are on $s$ (the input $y$ of the function is the position along the orbit) and in Eq. 7 the data are the record values
with the frame hidden. **Resolved:** they are the same equation in two situations, the frame given and the frame hidden, and the game
carries the first into the second. The problem of Section 2, learn $y(x)$ from pairs, is turned into a game by ordering the samples in time
so that the input moves continuously; the output stream is then one held value moved by one concept, $F(y(t))=e^{s(t)p}F(y_0)$ with
$s(t)=y(t)-y_0$; the game is to find the step of the frame and the held value from the outputs alone; the input is never formed, and all
that is needed of it is what temporal continuity gives, that the step is small. A teacher orders the samples so that the step is easy;
then the learner plays alone. Prediction at a new input is the flow by the frame, no sample consulted. The game, not the concept, is what
does not change from one task to the next, as the field equation is for the predictor: a theory of learning needs a constant, and this
one is a game.

**Why the game is advantageous (user), with Claude's precision.** By changing the frame one generates a large space of functions. Precise
form: the orbit of one held record under the motions of the plane is a three-parameter family, small; the sector of the invariant, all
functions on which the Casimir has one value $-k^2$, is every solution of Helmholtz at that wavenumber, and the orbit spans it (from one
plane wave the shifts give every phase and the turn every direction; sums give the rest; sums over $k$ give everything, Fourier). So the
exponential reach needs records that are sums of parts on one orbit, which is the mixed states: the two claims need each other.

**The physical principle of the attraction to the invariant, as a number.** The alphabet is grown by letters that keep its invariant,
and the reason is what a held record must carry: with the two shifts six invariants of degree two, with the turn two (the constant and the
Laplacian), with the dilation one; a letter that keeps the invariant cuts the labels of a held record (the index, 2 → 1 for the turn), a
letter that does not keep it adds a number. The algebra that plays the game with the least to hold is the smallest one that keeps its
invariant: the principle of §10.5 in computable form (`check_casimir_as_pheromone.py`, now also `paper/theory_figures/check_invariants_ladder.py`
for the SI).

**Selections (user).** No selection is a letter: every letter of the game is reversible, since the frame is unfolded to see the held
record and folded back to make the stream. A record may be a sum of parts, each with its own letters and frame; which part a sample is on
is one more thing to find, a mixed state when not told and a pure state when a teacher's sequence tells it; that is what a label is. The
three kinds of the old 3.2 are two, unitary and invertible, and the tree of branches is the parts of a record.

**Words dropped from the text.** "Implementation" and $Q_{\rm mat}$: the concepts act as differential operators, and the matrix of Olver
p. 29 is not needed in the text (kept in the code as `Concept::implementation()`, the matrix of a generator on a basis, for `Implementation`).
"Description": the frame is what the game finds for each sample, not a description; one clause keeps what 3.6 needs, that the frame with
the part a sample is on is what a word reads of a record.

**For text (user).** The ladder of §4 will guide the algebra of text step by step: repetition with the invariant of G2, simple words with
G3; a higher algebra with more invariants may be what meaning needs, to be found when text is reached.

**Applied** (`equation_check.md` §45): Section 3's opening and one subsection, *The game* (labels `sec:C-game`, `sec:C-triad`,
`sec:C-hidden` all on it, so that every reference resolves), in the order: the example as the problem of Section 2 turned into a game;
the concept in the sense of Lie and the two reversible kinds; the setting with the frame hidden, the held record, one game, the parts and
the mixed states; the algebra, Chen's integrals, the frame as what a word reads; the invariant, the law, the sector it spans, the counts
6, 2, 1 and the principle; the languages; the two steps; the evidence, the bound, the count of concepts, the prediction. Every equation
label kept (C-sine, C-setting, C-evidence, C-F, C-prediction). 3.4 to 3.7 untouched.
