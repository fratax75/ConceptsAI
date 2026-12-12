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
