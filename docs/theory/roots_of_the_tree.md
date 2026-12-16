# The roots of the tree: the unifying ideas we build on, to credit at the base

*2026-12-13, from the user's instruction of 12:33. The narrative of the paper stays on what we do; what we take is cited at the base
of the tree, and the leaves (related methods) come at the end. This note keeps the base: the ideas from other fields that, under a
wide lens, are pieces of the same picture, each with how it enters our work and what is to be read before it is cited. Status for
each: **read** (cited already, in the bib with its reading note), **from memory** (not to be cited before it is read in full).
Additions go here; nothing goes into the manuscript from here without the reading.*

| idea | in one line | how it enters our work | to read, status |
|---|---|---|---|
| **Lie: generators and flows** | a continuous group is known by its infinitesimal generators, vector fields whose exponentials move functions as a whole; the generators close under the bracket | a concept is a generator $Q_{\rm op}$; the record moves by $e^{s_kQ^k}$; the algebra of the concepts is their bracket (`lie_primer.md`) | Olver 1993, *Applications of Lie Groups to Differential Equations*, ch. 1–2 (in the bib as `olver1993`; see its reading note); Hall 2000 (`hall2000`, read in part: structure constants). To be read in full before use |
| **Klein's Erlangen programme** | a geometry is a group acting on a space, and its objects are the invariants of the action | the held record is an orbit; its labels are invariants; learning a concept enlarges the group (the ladder of algebras, `concepts_algebra_skills_memory_game.md`) | Klein 1872 (the Erlangen programme); a modern account (Sharpe, *Differential Geometry: Cartan's Generalization of Klein's Erlangen Program*). From memory |
| **Casimir, Wigner: representations labelled by invariants** | an invariant operator commutes with every generator and is a number on each irreducible family; a particle is a representation labelled by its Casimir values (mass, spin) | the law $Q_{\rm law}$ is a Casimir with its value; the sectors of a record are its families; the roots are the labels (`generators_and_laws.md`, `Concept::law()`) | Wigner 1939 (`wigner1939`, read in part: Section 1, invariant manifolds and irreducible representations; not cited yet); any angular-momentum chapter (Sakurai ch. 3). To be read in full before use |
| **Prony: the minimal polynomial of a signal** | a sum of exponentials obeys a linear recurrence; its characteristic polynomial, found from the data, gives the frequencies | the law of one generator on a family is the minimal polynomial of its implementation; the second step of the game fits what the data carry to zero (`literature_learning_a_concept.md` §1) | Prony 1795; Peter and Plonka 2013, Stampfer and Plonka 2020 (operator form). **Read** (bib) |
| **Noether** | a one-parameter symmetry of an action gives a conserved quantity | the value of the law is conserved along the orbit; the Lax pair of Eq. 16; the precise correspondence through the evidence is for later (`lie_primer.md` §6) | Noether 1918; Olver ch. 4. From memory |
| **Fibre bundles and connections (Cartan, Ehresmann; Yang–Mills)** | a space on which a group acts fibre by fibre; a connection says how to carry a frame from one point to the next; the curvature is the failure of transport around a loop, and it is the bracket of the generators | records = total space, held records = base, frames = fibre; the step model is a connection; the structure constants are the curvature of the frame space; a learner that knows the algebra knows the curvature (chat of 12-13, 12:23) | Kobayashi and Nomizu vol. 1 ch. 2; Sharpe; for the gauge view, any Yang–Mills introduction. From memory |
| **General relativity as the model of "the same object seen through a deformed space"** (user, 12-13) | free motion is straight; what we see as force is the shape of the space, set by its content | the held record is the same; its appearances are its orbit; the shape of the frame space is set by the record and the background through the potential $\ell(s)$ (next two rows) | Einstein 1915 (the field equations); Misner–Thorne–Wheeler for the geometry. From memory; the analogy to be made precise or dropped |
| **Information geometry (Fisher, Rao, Amari)** | a family of distributions has a natural metric, the Fisher information, invariant under reparametrisation | the family $\{e^{s_kQ^k}\bar{\mathbf z}\}$ with the background $p_e$ has the Fisher metric $g_{kl}=\langle Q_k\bar{\mathbf z},Q_l\bar{\mathbf z}\rangle/\sigma^2$ (Gaussian): the record sets the metric on the frame space; the posterior over the frame is the geometry of the game | Amari 1998 (`amari1998`, the natural gradient, in the bib; see its note); Amari, *Information Geometry and Its Applications*; Rao 1945. From memory beyond the bib |
| **Jacobi–Maupertuis: motion in a potential as a geodesic** | a particle in a potential $V$ at energy $E$ moves on the geodesics of the metric $(E-V)\,g$ | the path of the frame in the potential $\ell(s)$ of Eq. 12 is a geodesic of a metric the record makes: "the source curves the space" made precise | Arnold, *Mathematical Methods of Classical Mechanics* §45; Lanczos. From memory |
| **Quantum mechanics: operators, representations, mixed states** | observables as operators without a grid; the same algebra in every representation; density operators for what is not known | the operator of the evidence (Eq. 12), the Lax pair, the kinds of concept, the oscillator basis, the mixed states of Section 3.7 (`algebra.md` §10) | Dirac; Sakurai; the manuscript cites what it uses. **Read in part** (bib) |
| **Bayesian inference as the game** | the evidence of a model over its parameters; the posterior over what is hidden | Section 3.3; the loop of the first step | MacKay 2003; Zdeborová and Krzakala 2016. **Read** (bib) |
| **Straightening (the flow box)** | every nonvanishing vector field is a shift in suitable coordinates, locally | a concept is a shift in its own coordinate (`polynomial_concepts.md` §5); active alignment as the choice of that coordinate, one concept at a time when they do not commute | Olver th. 1.2 (from memory); Arnold ODE. From memory |
| **Hopfield, Geva: memories as fixed points and as key–value pairs** | a network keeps attractors; a transformer's feed-forward layers keep key–value memories | Section 2 of the manuscript, the fixed points of a learner; `text_in_transformers.md` | Hopfield 1982, Geva et al. 2021. **Read** / read in part (bib) |

## How this base is used

1. A root enters the manuscript only after it is read in full, with the reading note in the bib, as the rules say, and only where the
   text takes something from it (a definition, a theorem, a form). The connection itself is not discussed in the text.
2. The leaves (symmetry discovery, equivariant networks, equation discovery, Koopman, principal differential analysis, ...) are
   listed in `literature_learning_a_concept.md` and `literature_text.md`; they are addressed at the end, politely, as particular
   cases, not here.
3. The user's aim (12:33): the more of the tree rests on ideas that other fields already hold as unifying, the firmer it stands, and
   the more readers recognise the work of unification as theirs too. The picture to make precise, if it holds: one theory of learning
   that combines what humans and machines do best, as pieces of one puzzle placed correctly.

## Added 2026-12-15: the introduction's citations

| idea | in one line | how it enters | to read, status |
|---|---|---|---|
| **The field's own view of itself** | machine learning as the method of choice (Jordan and Mitchell 2015), deep learning (LeCun, Bengio, Hinton 2015), AI in science (Wang et al. 2023) | the Introduction; Jordan and Mitchell's second question, the laws that govern every learning system, is taken as ours | all three READ IN PART (abstract and opening, 12-15); **to be read in full before submission** |
| **A game as the thing that teaches** | *WarGames* (1983): the machine learns from a game with no winner that the war has none | the opening of the Introduction | plot verified (Wikipedia, 12-15) |

## Added 2026-12-15, evening: the path stated in the introduction

| idea | in one line | how it enters | to read, status |
|---|---|---|---|
| **Self-organisation: simple local rules, coordinated groups** | one rule of alignment with the neighbours gives a flock (Vicsek 1995); a trace each ant leaves and follows gives the colony's shortest path (Goss et al. 1989) | the Introduction's path; the user's pheromone picture of the Casimir (working paper §10) | vicsek1995 read in part; goss1989 not read in the original (two pages, to read); Camazine et al. 2001, *Self-Organization in Biological Systems*, a candidate general reference, from memory |
| **Simplicity as the principle (Gibbs 1881)** | the object of theoretical research is the point of view from which the subject appears in its greatest simplicity | the Introduction's last sentence; the whole programme | gibbs1881, wording from a secondary source citing Proc. Am. Acad. 16, 420; the original page to be checked |

## Parked as leaves, 2026-12-15 (evening): the predictors that reach the law

With the field equation out of the manuscript (`equation_check.md` §49–50) the law of the samples rests on the count of modes and the tail of the spectrum, and the SI shows
by the same count that the interpolation of least oscillation reaches it. Nothing is taken from the predictor literature any more, so it moves from the base to the leaves, to be
cited at the end, politely, as the predictors of practice that reach the law: splines, kernel methods and Gaussian processes (the least-oscillation interpolants), their Bayesian
form (mackay1992, the evidence; bialek1996, periwal1997, nemenman2002, lemm1999, lemm2003, Bayesian field theory; ensslin2009, ensslin2011, information field theory;
lindgren2011, Matérn fields), and the base of the field term that went with it (bishop1995, chapelle2001, nadler2009, zhou2011). All in the bib, all read (verified). The
sampling theorem is used as common knowledge.

## Added 2026-12-16: the introduction's examples, limits and problems

| Idea | Source | Where used | Reading |
|---|---|---|---|
| Problems that resisted every other attempt | protein structure from sequence (Jumper et al. 2021); Go (Silver et al. 2016) | Introduction, second paragraph | both read in part (abstracts) |
| Faster than the field expected | Grace et al. 2024/2025, the survey of 2,778 authors: the even-odds date moved 13 years closer in one year | Introduction | read in part |
| The limits of the present trend (friends) | Thompson et al. 2020, compute; Villalobos et al. 2024, the stock of human text | Introduction | read in part |
| The problems the field has set itself | medicine (Topol 2019); climate (Rolnick et al. 2022); fusion (Degrave et al. 2022) | Introduction, third paragraph | read in part |
| The theories brought together | the base already cited in Section 3, plus the theory of filtering (Kalman 1960, Zakai 1969) | Introduction, last paragraph | as in the bib |
| Practice over being told, in the classroom | Freeman et al. 2014 (225 studies: +0.47 SD, failure odds doubled under lecturing); Roediger & Karpicke 2006 (retrieval retains longer than restudy) | Introduction, third paragraph, "how we teach ourselves" | read in part |
| The same in two more fields | Karpicke & Roediger 2008 (a language: 80% vs a third a week later); Larsen, Butler & Roediger 2009 (residents: 39% vs 26% at six months) | Introduction, third paragraph | read in part |
