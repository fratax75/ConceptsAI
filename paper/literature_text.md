# Literature on text — reading notes (opened 2026-12-07)

Plan B of 2026-12-07. The question: who has studied language bottom-up, from what a word or a sentence *is*, and with what mathematics; and how close it comes to concept,
implementation and description in the sense of Lie. Each entry: the reference, a link, how much was read, what it says, and what it is for us. "Read in part" means the pages
named, not the whole paper. Nothing here is cited in the manuscript yet.

## 1. The ten PDFs of 2026-12-07 (read in part, from the user's files)

**1.1 Shannon, "Prediction and entropy of printed English", Bell Syst. Tech. J. 30, 50 (1951).** Read: abstract, introduction, Section 3.
The entropy of a language is measured by how well the next letter is predicted from the text before it. A person guesses letter by letter; the "reduced text" (which guesses were
right) holds the same information as the text, since an identical twin of the guesser rebuilds the text from it. With statistics over up to 100 letters the entropy is "of the
order of one bit per letter", a redundancy of about 75%. "Anyone speaking a language possesses, implicitly, an enormous knowledge of the statistics of the language."
*For us.* This is the game that every language model plays: $\ln p(w_1\dots w_n)=\sum_t\ln p(w_t\,|\,w_{<t})$, the evidence of a stream, made largest. It is our Eq. 9 with
nothing hidden. Shannon's twin is "read the other way": a text is kept, and made again, from the predictor and what the predictor missed.

**1.2 Harris, "Distributional structure", Word 10, 146 (1954).** Read: Sections 1 and 2.
"The distribution of an element will be understood as the sum of all its environments." Words do not occur arbitrarily relative to each other, and "difference of meaning
correlates with difference of distribution" (oculist and eye-doctor occur in almost the same environments).
*For us.* The root of word vectors and of prediction as the way to learn meaning: a word is known by the probability it gives to its surroundings. In our words, a symbol is known
by its $\ell_w$, the logarithm of the probability it gives to each frame.

**1.3 Chomsky, "Three models for the description of language", IRE Trans. Inf. Theory 2, 113 (1956).** Read: abstract, introduction.
(i) No finite-state Markov process is a grammar of English, and approximations of order $n$ do not come closer as $n$ grows. (ii) Phrase structure, a tree, does better and is
still limited to simple sentences. (iii) Transformations carry sentences with their phrase structure into new sentences; the grammar is much simpler if phrase structure is kept
for "a kernel of simple sentences from which all other sentences are constructed by repeated transformations".
*For us.* A product of operators on a frame of fixed size is a finite-state source: by (i) it is not enough, and what is missing is the tree (our tree of concepts) and the
transformations (our reversible concepts acting on a held record).

**1.4 Harris, "Co-occurrence and transformation in linguistic structure", Language 33, 283 (1957).** Read: Summary, §1.3, §5.2, §5.4.
A transformation is *defined by what it keeps*: "If two or more constructions which contain the same $n$ classes occur with the same $n$-tuples of members of these classes in the
same sentence environment, we say that the constructions are transforms of each other" (active and passive; question and answer). Transformations compose into an algebra, in
which not every product is defined (the passive cannot be applied twice). Every sentence has "a factorization into transformations and elementary underlying sentences", the
**kernel**; "kernels generally contain very few constructions", seven for English (N v V; N v V P N; N v V N; N is N; N is A; N is P N; N is D).
*For us.* **The closest of the ten, in concept.** It is our Eq. 8 for sentences: a sentence is transformations acting on a kernel sentence, and a transformation is known, as a
concept in the form of Lie, by what it does not move, here the set of words that can occur together. The kernel is the record that is held; the transformations applied are the
description. What is not there: numbers. The transformations are a list found by a linguist, with no generator, no probability and no way to learn them from the sentences.

**1.5 Vendler, "Verbs and times", Philos. Rev. 66, 143 (1957).** Read: the four time schemata.
Verbs are of four kinds by how they sit in time. Activities ("running"): at any instant of a stretch, with no set end. Accomplishments ("drawing a circle"): a stretch that is
unique and definite, with an end that has to be reached. Achievements ("winning a race", "reaching the top"): a single definite instant. States ("loving", "knowing"): any
instant of a period, with nothing going on.
*For us.* These are four kinds of path $s_k(t)$: at rest (state), moving with no end set (activity), from one place to another (accomplishment), a jump (achievement). A verb
names the law of the path of a description, which is what Section 3.1 says a word does.

**1.6 Lambek, "The mathematics of sentence structure", Amer. Math. Monthly 65, 154 (1958).** Read: Sections 1–2, Table I.
Two primitive types, $s$ (sentence) and $n$ (name); from them $x/y$ and $y\backslash x$, with $(x/y)\,y\to x$ and $y\,(y\backslash x)\to x$. *works* is $n\backslash s$, *poor*
is $n/n$, *here* is $s\backslash s$, *likes* is $(n\backslash s)/n$, *and* is $(s\backslash s)/s$. A string of words is a sentence when its types reduce to $s$; whether they do
can be decided.
*For us.* A word is an operator with a domain and a range, and its place in the sentence, left or right, is part of its type: the algebra does not commute. It is the algebra of
*which operator can act on what*, with no numbers. Our products $\mathcal T_{w_n}\cdots\mathcal T_{w_1}$ have the order and not the types.

**1.7 Schützenberger, "On the definition of a family of automata", Inf. Control 4, 245 (1961).** Read: Introduction, Definitions 1 and 1′.
"An automaton is given by a (homomorphic) representation $\mu$ of the monoid $F$ [of words] in the ring of the integral $N\times N$ matrices together with the rule
$F_\alpha=\{f:\ (\mu f)_{1,N}\ne0\}$." A word is the product of the matrices of its letters, and what is said of it is one entry of the product.
*For us.* The source of "a symbol is an operator, a sentence is a product". Our operator of the evidence for a stream of symbols is of this family, with real entries.

**1.8 Talmy, "Force dynamics in language and cognition", Cognitive Science 12, 49 (1988).** Read: abstract, §0.1, the basic definitions.
Language describes how things interact through four notions: two entities, the Agonist (in focus) and the Antagonist (opposing it); the *intrinsic tendency* of each, toward
action or toward rest; the *balance of strengths*; and the *resultant*, action or rest. Causing, letting, hindering, helping and keeping are patterns of these; so are the modals
(must, may, can), and the same patterns are used for physical, psychological and social matters.
*For us.* A grammar of forces on a path. Our packet has both terms: a tendency (the step, and the velocity $-2D\nabla\sigma$) and a force (the record, $-2D\avg{\partial\ell}$ in
the equation of the mean frame). Talmy's patterns are qualitative statements about which wins.

**1.9 Smolensky, "Tensor product variable binding…", Artif. Intell. 46, 159 (1990).** Read: abstract, introduction, Definitions 2.4, 2.9, 2.16.
A structure is a set of bindings of *fillers* to *roles*; a binding is the tensor product of the vector of the filler and that of the role, and a structure is the sum of its
bindings. Roles can be fillers, so that structures nest.
*For us.* One answer to "who did what": the binding is a product, the structure a sum. In our two rules (what is told multiplies, what is not told is summed) the tensor product
is the first and the superposition the second.

**1.10 Jaeger, "Observable operator models for discrete stochastic time series", Neural Comput. 12, 1371 (2000).** Read: Sections 2, 3, 6, 8, 9.
For a hidden Markov model with transition matrix $M$ and, for each symbol $a$, the diagonal matrix $O_a$ of the probabilities of $a$ in each state, $T_a=M^{\!\top}O_a$ and
$P[a_0\dots a_k]=\mathbf 1\,T_{a_k}\cdots T_{a_0}w_0$. Jaeger takes the operators as the model and drops the positivity of their entries: "trajectories as sequences of
actions". Proposition 5: two minimal models give the same process if and only if $\tau'_a=\varrho\,\tau_a\varrho^{-1}$ for one invertible $\varrho$. The operators are learned
from counts of short sequences by solving linear equations; some processes need a model of small dimension where a hidden Markov model needs a large one, or does not exist.
*For us.* **The closest of the ten, in mathematics.** $T_a=M^{\!\top}O_a$ is our $\mathcal T_t=e^{\ell}e^{D^{kl}p_kp_l}$ on a discrete frame: a step and then a multiplication by
the probability of the symbol, and the probability of a sentence is our evidence. Proposition 5 is implementation against concept: the matrices are fixed up to a change of
basis, and the process is what they share. What is not there: generators (a general matrix for each symbol, not the exponential of a potential on a frame and of one step common
to all), invariants, the pair forwards and backwards as a wave function, a tree, and the closure.

## 2. Read from the web (abstract and opening only, unless said)

**2.1 Hsu, Kakade, Zhang, "A spectral algorithm for learning hidden Markov models", J. Comput. Syst. Sci. 78, 1460 (2012).** https://arxiv.org/abs/0811.4413
The operators of 1.10 learned by one singular value decomposition, with a proof, up to a change of basis and without the search of EM. The paper names Schützenberger and Jaeger
as its sources. *For us:* an implementation can be learned exactly and cheaply when only the operators are wanted; a test to compare with on streams of symbols.

**2.2 Lin, Tegmark, "Critical behavior in physics and probabilistic formal languages", Entropy 19, 299 (2017).** https://arxiv.org/abs/1606.06737
The mutual information between two symbols falls exponentially with their distance in any Markov or hidden Markov source, and can fall as a power law in a context-free (tree)
grammar; texts fall as a power law. The physics: no long-range order in one dimension with short-range couplings. *For us:* a product of operators on one frame of fixed size has
a gap, $\lambda_0-\lambda_1$, and correlations that die in $1/(\lambda_0-\lambda_1)$ samples. Language asks for the tree: descriptions of descriptions.

**2.3 Pestun, Vlassopoulos, "Tensor network language model" (2017).** https://arxiv.org/abs/1710.10248
A language as a quantum state on the sites of a text, written as a tree of isometric multilinear maps, to have the power law ($I(l)\sim l^{-0.37}$ for $25<l<1000$ on two
books, as they quote). *For us:* the same diagnosis from physicists, answered with a tensor network; no concepts or generators.

**2.4 Coecke, Sadrzadeh, Clark, "Mathematical foundations for a compositional distributional model of meaning" (2010).** https://arxiv.org/abs/1003.4394
Lambek's types and vector spaces with the tensor product have the same structure. A noun is a vector, an adjective a matrix, a transitive verb a tensor of rank three, and the
reduction of the types is the contraction that gives the vector of the sentence. They note that this takes up Smolensky's tensor products. **2.5 Baroni, Zamparelli** (EMNLP
2010; https://aclanthology.org/D10-1115/ ; not read, known through two accounts) fitted the matrices of adjectives from data. **2.6 Piedeleu, Kartsaklis, Coecke, Sadrzadeh**
(2015; https://arxiv.org/abs/1502.00831): an ambiguous word is a density matrix, a mixture over its meanings. *For us:* 1.6 and 1.9 with numbers, in the language of quantum
mechanics, and a mixed state where a label is not told. The types come from a grammar that is given; they are not learned.

**2.7 Mikolov, Yih, Zweig, "Linguistic regularities in continuous space word representations", NAACL 2013.** https://aclanthology.org/N13-1090/
A relation between words is one vector offset: King − Man + Woman ≈ Queen. **2.8 Park, Choe, Veitch, "The linear representation hypothesis…", ICML 2024.**
https://arxiv.org/abs/2311.03658 What "a concept is a direction" means, in three senses (a subspace, a linear probe, a vector added to steer the output), and when they agree.
**2.9 Hernandez et al., "Linearity of relation decoding in transformer language models", ICLR 2024.** https://arxiv.org/abs/2308.09124 For some relations and not others, the
object is read from the subject by one affine map, $o\approx W_rs+b_r$. *For us:* in the trained models a concept shows up as its simplest implementation, a shift by a fixed
vector, or one matrix; the "concept" of these papers is our implementation.

**2.10 Xie, Raghunathan, Liang, Ma, "An explanation of in-context learning as implicit Bayesian inference", ICLR 2022.** https://arxiv.org/abs/2111.02080
Documents are drawn from a mixture of hidden Markov models, each with a latent "concept" that sets its transitions. A model trained to predict them has to infer the concept, and
$p(\text{output}|\text{prompt})=\int p(\text{output}|\text{concept},\text{prompt})\,p(\text{concept}|\text{prompt})$. **2.11 Shai et al., "Transformers represent belief state
geometry in their residual stream", NeurIPS 2024.** https://arxiv.org/abs/2405.15943 Trained on a hidden Markov source, a transformer holds, linearly embedded in its
activations, the posterior of the hidden state given the tokens so far. *For us:* two statements from inside the field that what a language model does when it works is the
inference we write explicitly. The belief state is our $\pi_t$, normalised; their "concept" is the parameter of the operators. The model is not given the operator: it rebuilds
its action, layer by layer, from examples.

**2.12 Siskind, "Grounding the lexical semantics of verbs in visual perception using force dynamics and event logic", JAIR 15, 31 (2001).** https://arxiv.org/abs/1106.0256
A working system that recognises *pick up, put down, stack, unstack, move, assemble, disassemble* in video, from the changes of support, contact and attachment between objects
(after Talmy), with a logic of intervals in the place of hidden Markov models on the motion. *For us:* the one work found that goes from video to verbs through forces and not
through the profile of the motion. With logic, not operators.

## 3. Not read; found today and wanted

- **Gärdenfors, Warglien, "Using conceptual spaces to model actions and events", J. Semantics 29, 487 (2012).** https://lup.lub.lu.se/record/3401333 (abstract read). An action is
  a pattern of forces; a category of actions is a convex region; an event is a *force vector* and a *result vector*, the change of the properties of the patient. The nearest in
  spirit to "a verb is the law of a path in the space of the description", with vectors.
- **Harris, "A theory of language structure", Amer. Philos. Quart. 13(4) (1976).** https://zelligharris.org/A.Theory.of.Lg.Str.76.pdf (abstract read). The late form of 1.4:
  sentences are made by words entering in order as *operators on arguments*, with inequalities of likelihood, and by the reduction of words of high likelihood; a base set of
  sentences carries all the information.
- **Gruber (1965) and Jackendoff (1972, 1983, 1990)**, known today only through secondary accounts: verbs decomposed into GO(thing, from, to), BE(thing, at), STAY(thing, at), with
  LET and CAUSE, and the same functions used for place, possession and identity ("gave the book to the library" is GO in possession). A reference and a PDF are to be chosen;
  a short paper of Jackendoff that sets out GO, BE and STAY is open at https://preview.aclanthology.org/moar-dois/T75-2006.pdf (found today, not read).
- **Vaswani et al., "Attention is all you need" (2017)**, arXiv:1706.03762: what is said of the transformer in `equation_check.md` §30 is from memory and is to be read against it
  before anything is written in the manuscript. I can fetch it.

## 4. PDFs of 2026-12-07, afternoon (from the user; read in full unless said)

**4.1 Friston, "The free-energy principle: a unified brain theory?", Nat. Rev. Neurosci. 11, 127 (2010).** https://doi.org/10.1038/nrn2787
An agent stays alive by keeping the surprise of its sensations, $-\ln p(s|m)$, low on average; it cannot evaluate surprise, and minimises a bound on it, the free energy $F$, a
function of the sensations and of a *recognition density* $q$ held by its internal states. Three forms of $F$: energy minus entropy; surprise plus the divergence of $q$ from the
posterior; *complexity* (divergence of $q$ from the prior) minus *accuracy*. Perception changes $q$; action changes the sensations so that they fit; learning is the same descent
for the parameters (it comes out Hebbian), and attention the same for the precisions. The causes are hidden states with equations of motion, parameters, and precisions, in a
hierarchy of levels. In practice $q$ is taken Gaussian (the Laplace assumption) and the descent is predictive coding. Value is minus surprise, and goals are priors.
*For us:* `equation_check.md` §32.1.

**4.2 Dayan, Hinton, Neal, Zemel, "The Helmholtz machine", Neural Comput. 7, 889 (1995).** https://doi.org/10.1162/neco.1995.7.5.889
$\ln p(d|\theta)=-F(d;\theta,Q)+\mathrm{KL}(Q\|P)$ with $F$ the Helmholtz free energy of a recognition distribution $Q$; $Q$ is given by a second network, factorial in each
layer, learned with the generative one. Figure 2 is our Section 3.3 in a picture: EM climbs $-F$ by turns in $\theta$ and in $Q$, and can stop at a local maximum. The test is the
*shifter*: a row of random bits and its copy shifted by one pixel to the left or to the right. *For us:* the bound with an approximate posterior, where ours is exact; and a test
made for us, since what the shifter hides is one unitary concept and one selection.

**4.3 Gärdenfors, Warglien, "Using conceptual spaces to model actions and events", J. Semantics 29, 487 (2012).** https://doi.org/10.1093/jos/ffs007
A state of a thing is a point in a space of its qualities, a change of state a vector, a path a concatenation of changes. An *event category* is a map $A\times P\to P$: the action
of the agent parametrises a vector field of changes on the space of the patient, and events chain by composition. Manner verbs (*push, hit*) name the force, result verbs
(*move, stretch*) the change. Adjectives are regions of one domain, nouns regions in several with their correlations; categories are convex (Voronoi cells of prototypes).
Evidence: people see the forces in the motion of a dozen dots, and morphs between walking, running, limping and marching are classed in convex sets. *For us:* **an event category
is a generator**: a vector field on the frame of the thing acted on, with the amount of the action as its parameter, which is our $e^{a_\mu M_\mu}$ with $M_\mu=v^\mu_k(\mathbf s)p_k$; a
path is our $s_k(t)$, and chaining is the ordered product. No probability and nothing learned.

**4.4 Harris, "A theory of language structure", Amer. Philos. Quart. 13, 237 (1976).**
The late form of 1.4, and closer to us. A sentence is a partial order of *entries* of operators on arguments, and the order of the words derives from it. A word asks of its
arguments only whether they are operators or not (classes $N$, $O_n$, $O_{nn}$, $O_o$, $O_{no}$, $O_{oo}$…). Each operator has *inequalities of likelihood* over its arguments, and
this selection is its meaning ("unicorn" and "centaur" differ in selection though both name nothing). *Reductions* (zeroing, pronouns, affixes) act on entries of high likelihood,
"low information", and change no information; the transformations are the maps of sentences that preserve the inequalities; the unreduced sentences carry all the information.
"Language is a structure for transmitting information", not truth. *For us:* a transformation is defined by what it keeps, and what it keeps is an ordering of probabilities:
the reductions are a gauge of the evidence, and the base sentence is the record that is held. What is dropped is what is nearly certain, which is Shannon's reduced text. No
numbers: the likelihoods are estimated by speakers.

**4.5 Jackendoff, "A system of semantic primitives" (1975).** https://preview.aclanthology.org/moar-dois/T75-2006.pdf (read only through a summary by the fetch tool)
Verbs are built from GO(x, from y, to z), BE(x, at y), STAY(x, at y), with CAUSE and LET, and the same three serve for place, for possession (*gave the book to the library*) and
for identity (*the coach changed into a pumpkin*). *For us:* three kinds of path of a description, and three kinds of frame it can be a path in: a place, an owner, a kind. The
last is a path among the outcomes of a selection.

**4.6 Marcolli, Port, "Graph grammars, insertion Lie algebras, and quantum field theory", Math. Comput. Sci. 9, 391 (2015).** https://arxiv.org/abs/1502.07796
**4.7 Marcolli, Chomsky, Berwick, "Mathematical structure of syntactic Merge" (2023).** https://arxiv.org/abs/2305.18278
**4.8 Senturia, Xiao, Marcolli, "A Lie-algebraic perspective on tree-adjoining grammars" (2025).** https://arxiv.org/abs/2507.03234
In all three the elements of the algebra are the *structures themselves*: graphs or trees. Inserting one tree into another, summed over the places where it can go, is a pre-Lie
product, and its antisymmetric part a Lie bracket (4.6, 4.8). In 4.7 Merge, $\{a,b\}$, makes the binary trees with unordered leaves; workspaces are forests with a coproduct that
lists every way of taking a subtree out and what is left; the order of the words is not in this structure and is added afterwards, language by language ("externalization").
*For us:* `equation_check.md` §32.2. Not our Lie algebra (generators acting on records, with a probability), but the algebra of the tree on which ours are hung.

**4.9 Vaswani et al., "Attention is all you need", NIPS 2017.** https://arxiv.org/abs/1706.03762 (user's PDF; pages 1–7 of 15 read)
An encoder and a decoder of six layers each, for translation. A layer: attention, $\mathrm{softmax}(QK^{\!\top}/\sqrt{d_k})\,V$ in eight heads, each position taking a weighted
mean of linear images of the others (in the decoder, of the earlier ones only); then the same small network at every position, $\max(0,xW_1+b_1)W_2+b_2$; each added to its input
and normalised. Output: a linear map and a softmax. Positions are coded by sines and cosines of wavelengths in geometric progression, so that a shift of position is a linear map
of the code. *For us:* the weights of attention are a probability over the earlier positions, a label that is not told and is summed; the function is nonlinear, the readout
linear; and the one concept built in is the shift of position, as rotations on a ladder of frequencies (`equation_check.md` §33).

## 5. Read on 2026-12-07, night

**5.1 Baroni, Zamparelli, "Nouns are vectors, adjectives are matrices", EMNLP 2010.** https://aclanthology.org/D10-1115/ (user's PDF; abstract, introduction, Section 3, method, table
of ranks) An adjective before a noun is a linear function from the vector of the noun to the vector of the pair: one matrix for each adjective, fitted by regression on the pairs
found in a corpus. The observed pair is at median rank 170 among the neighbours of the predicted one; adding the two vectors gives 257, the noun alone 448, multiplying them and
one matrix for all adjectives more than 1000. *For us:* a word that is a map of the frame, learned from pairs as our second step learns a concept; a finite map, with no
generator and no amount (`equation_check.md` §34.5).

**5.2 Arora, Li, Liang, Ma, Risteski, "A latent variable model approach to PMI-based word embeddings", TACL 4, 385 (2016).** https://arxiv.org/abs/1502.03520v8 (abstract and the
opening of Section 2 only) A discourse vector walks slowly, and each word is emitted with probability proportional to $e^{\langle c_t,v_w\rangle}$. From the prior of the walk they
get the statistics of co-occurrence in closed form, and with them a justification of PMI, word2vec and GloVe and of the linear analogies. *For us:* **our frame and our operator
for text in their simplest form are this model** (§34.3); they compute averages over it; that they do not run the inference is to be confirmed on the full text.

**5.3 Belanger, Kakade, "A linear dynamical system model for text", ICML 2015.** https://arxiv.org/abs/1502.04081 (abstract only) A Gaussian linear dynamical system on word
vectors, inference by the Kalman filter. *For us:* the harmonic limit of §34.4.

**5.4 Wanted, with links (not read).** Mnih, Hinton, "Three new graphical models for statistical language modelling", ICML 2007, 641–648:
https://www.cs.utoronto.ca/~hinton/absps/threenew.pdf · Chapoton, Livernet, "Pre-Lie algebras and the rooted trees operad" (2001): https://arxiv.org/pdf/math/0002069v2 ·
Gubinelli, "Ramification of rough paths", J. Differential Equations 248, 693–721 (2010): https://arxiv.org/abs/math/0610300

## 6. Transformers: what attention is, and why they scale (list of 2026-12-07; abstracts only, from searches; **first** = to gather first)

**6.1 Attention as the inference of a selection**
- **first** Movellan, Gabbur, "Probabilistic Transformers" (2020). https://arxiv.org/pdf/2010.15583 Transformers as maximum a posteriori estimators of mixtures of Gaussians.
- Ramsauer et al., "Hopfield Networks is All You Need", ICLR 2021. https://arxiv.org/abs/2008.02217 Attention as the update of a Hopfield network with continuous states.
- **first** Singh, Buckley, "Attention as Implicit Structural Inference", NeurIPS 2023. https://papers.neurips.cc/paper_files/paper/2023/file/4e8a74988bc611495c2d3a5edac8493f-Paper-Conference.pdf
  and "Attention: Marginal Probability is All You Need?" (2023). https://arxiv.org/abs/2304.04556v1 Attention as an expectation over structures of connection; from the group of predictive coding.
- **first** Agarwal, Dalal, Misra, "The Bayesian Geometry of Transformer Attention" (2025–26). https://arxiv.org/html/2512.22471 and the second paper, "Gradient Dynamics of Attention:
  How Cross-Entropy Sculpts Bayesian Manifolds". https://arxiv.org/html/2512.22473 Small transformers reproduce exact posteriors; the weights of attention as an E step.
- Chang, Mehta (2025), an essay on the transformer as a filter for a hidden Markov model (title to confirm). https://arxiv.org/html/2508.20211v1
- arXiv:2602.22271 (February 2026), causal self-attention as a probabilistic model on the embeddings (title and authors to confirm). https://arxiv.org/pdf/2602.22271

**6.2 Learning in context as inference**
- Müller et al., "Transformers Can Do Bayesian Inference", ICLR 2022. https://arxiv.org/abs/2112.10510v4
- von Oswald et al., "Transformers learn in-context by gradient descent", ICML 2023. https://arxiv.org/abs/2212.07677v1 One layer of linear attention is one step of gradient descent.
- Akyürek et al., "What learning algorithm is in-context learning? Investigations with linear models", ICLR 2023. https://arxiv.org/abs/2211.15661
- Goel, Bartlett, "Can a Transformer Represent a Kalman Filter?" (2023). https://arxiv.org/abs/2312.06937v3 A block of attention is a kernel smoother, which approximates the filter of our §34.4.
- Falck, Wang, Holmes, "Is In-Context Learning in Large Language Models Bayesian? A Martingale Perspective", ICML 2024. https://arxiv.org/abs/2406.00793 The case against.
- Already read: Xie et al. 2022 (§2.10), Shai et al. 2024 (§2.11).

**6.3 The mechanism**
- **first** Elhage et al., "A Mathematical Framework for Transformer Circuits" (2021). https://transformer-circuits.pub/2021/framework/index.html The two matrices of a head; one layer as skip-trigrams.
- Olsson et al., "In-context Learning and Induction Heads" (2022). https://arxiv.org/abs/2209.11895
- Bietti et al., "Birth of a Transformer: A Memory Viewpoint", NeurIPS 2023. https://arxiv.org/abs/2306.00802v2 The matrices as associative memories.
- **first** Nichani, Damian, Lee, "How Transformers Learn Causal Structure with Gradient Descent", ICML 2024. https://arxiv.org/abs/2402.14735 The hidden graph in the first layer of attention.

**6.4 Transformers as dynamics**
- Lu et al., "Understanding and Improving Transformer From a Multi-Particle Dynamic System Point of View" (2019). https://arxiv.org/pdf/1906.02762 A layer as one step of the splitting of Lie and Trotter.
- Geshkovski, Letrouit, Polyanskiy, Rigollet, "A mathematical perspective on Transformers" (2023). https://arxiv.org/abs/2312.10794v4 Tokens as interacting particles.

**6.5 Groups**
- **first** Chughtai, Chan, Nanda, "A Toy Model of Universality: Reverse Engineering How Networks Learn Group Operations", ICML 2023. https://arxiv.org/abs/2302.03025v2 Networks trained on
  the composition of a finite group learn the matrices of its representations.
- Hutchinson et al., "LieTransformer: Equivariant Self-Attention for Lie Groups", ICML 2021. https://arxiv.org/abs/2012.10885v1 The group is given, not learned.

**6.6 Scaling laws**
- **first** Kaplan et al., "Scaling Laws for Neural Language Models" (2020). https://arxiv.org/abs/2001.08361v1
- Michaud, Liu, Girit, Tegmark, "The Quantization Model of Neural Scaling", NeurIPS 2023. https://arxiv.org/abs/2303.13506v3
- "On the origin of neural scaling laws: from random graphs to natural language" (2026; authors to confirm). https://arxiv.org/pdf/2601.10684
- In the manuscript already: Hestness et al. 2017, Sharma and Kaplan 2022, Bahri et al. 2024.

## 7. Read on 2026-12-08 (the user's nine PDFs)

- **Movellan, Gabbur, "Probabilistic Transformers" (2020), arXiv:2010.15583v3.** READ IN FULL (6 pages). Notes in `equation_check.md` §36.2.
- **Singh, Buckley, "Attention as Implicit Structural Inference", NeurIPS 2023.** Read: abstract, introduction, §5 (two new mechanisms), §6 (discussion, limitations). Attention
  $=\mathbb E_{p(E|Q,K)}[V]$, the posterior over the edges of a graph of queries and keys; the feed-forward layer as a memory of keys and values in the weights; positional codes
  and temperature as changes of the prior of the edges; "limited to the attention computation of a single transformer head".
- **Agarwal, Dalal, Misra, "The Bayesian Geometry of Transformer Attention" (arXiv:2512.22471v5).** Read: abstract, introduction, §8, §9. Tasks with the posterior known in closed
  form (a bijection, a hidden Markov model, a regression, a recall); transformers of 2 to 3 million parameters match the posterior to $10^{-3}$–$10^{-4}$ bit; three "primitives"
  (accumulation, transport, binding by content); transformers have the three, Mamba two, LSTM one, MLP none.
- **Agarwal, Dalal, Misra, "Gradient Dynamics of Attention" (arXiv:2512.22473v5).** Read: abstract, introduction. $\partial L/\partial s_{ij}=\alpha_{ij}(b_{ij}-\mathbb E_{\alpha_i}[b])$,
  $\Delta v_j=-\eta\sum_i\alpha_{ij}u_i$: the weights as responsibilities, the values as prototypes, "a two-timescale EM".
- **Nichani, Damian, Lee, "How Transformers Learn Causal Structure with Gradient Descent", ICML 2024.** Read: abstract, introduction, §2.2. See §36.3.
- **Elhage et al., "A Mathematical Framework for Transformer Circuits" (2021).** Read: summary of results; the passages on the QK and OV circuits and on skip-trigrams.
- **Chughtai, Chan, Nanda, "A Toy Model of Universality", ICML 2023.** Read: abstract, introduction. Composition of a finite group through its representations; "for a given network
  the precise circuits learned, as well as the order they develop, are arbitrary".
- **Kaplan et al., "Scaling Laws for Neural Language Models" (2020).** Read: abstract, §1.2. $\alpha_N\sim0.076$, $\alpha_D\sim0.095$, $\alpha_C^{\min}\sim0.050$.
- **Arora et al. 2016.** Read further: the passages on the most probable discourse vector of a window (the average of the word vectors, CBOW).

## 8. Wanted after 2026-12-08 (abstracts only, from searches; **first** = to gather first)

**Transformers derived from a principle**
- **first** Wu, Tu, "Probabilistic Transformer: A Probabilistic Dependency Model for Contextual Word Representation", Findings of ACL 2023. https://arxiv.org/abs/2311.15211v1
- **first** Lu, Yang, "Free Energy Mixer", ICLR 2026. https://arxiv.org/html/2602.07160v1
- Yu et al., "White-Box Transformers via Sparse Rate Reduction: Compression Is All There Is?", JMLR 2024. https://arxiv.org/abs/2311.13110
- "Revisiting Transformer Layer Parameterization Through Causal Energy Minimization" (2026; authors to confirm). https://huggingface.co/papers/2605.07588.md

**Language and the senses**
- **first** Harnad, "The symbol grounding problem", Physica D 42, 335–346 (1990). https://arxiv.org/html/cs/9906002
- **first** Vong, Wang, Orhan, Lake, "Grounded language acquisition through the eyes and ears of a single child", Science 383, 504–511 (2024), doi:10.1126/science.adi1374.
  https://Gwern.net/doc/ai/nn/cnn/2024-vong.pdf
- Barsalou, "Perceptual symbol systems", Behavioral and Brain Sciences 22, 577–660 (1999).
  https://static.cambridge.org/content/id/urn:cambridge.org:id:article:S0140525X99002149/resource/name/S0140525X9900214Xa.pdf
- From memory, links to find: Frank, Goodman, Tenenbaum 2009 (a Bayesian model of early word learning across situations); Smith, Yu 2008 (word learning across situations in
  infants); Gentner 1982 (why nouns are learned before verbs); Roy, Pentland 2002 (learning words from sights and sounds); Shepard, Metzler 1971 (mental rotation).

## 9. Read on 2026-12-08, afternoon (the user's four files)

- **Harnad, "The symbol grounding problem", Physica D 42, 335–346 (1990).** READ IN FULL. Notes in `equation_check.md` §37. Cited in Section 3.6.
- **Vong, Wang, Orhan, Lake, Science 383, 504–511 (2024).** Read: abstract, data, model, the two evaluations. Cited in Section 3.6.
- **Wu, Tu, "Probabilistic Transformer", Findings of ACL 2023.** Read: abstract, introduction, statements of Section 2, tasks.
- **Lu, Yang, "Free Energy Mixer", ICLR 2026.** Read: abstract, introduction, Fig. 1.

## 10. The line of Vong et al. 2024: who continued, and what is reported (search of 2026-12-08; abstracts and excerpts only; **short** = the shortlist of three)

**10.1 The same group and data (SAYCam, three children)**
- Vong, Lake, "On the robustness of modeling grounded word learning through a child's egocentric input", Open Mind 10, 1253–1278 (2026). https://arxiv.org/abs/2507.14749 The
  whole of SAYCam (over 500 hours, three children) with automatic transcripts; the mappings are learned for each child and with several architectures; on data that do not overlap
  with the test, 57.1%.
- **short** Orhan, Lake, "Learning high-level visual representations from a child's perspective without strong inductive biases", Nature Machine Intelligence 6, 271–283 (2024).
  https://arxiv.org/abs/2305.15372v2 (PDF: https://cims.nyu.edu/~brenden/papers/OrhanLake2024NMI.pdf) Vision alone, no word and no label: 200 hours of one child, 72 models; the best
  reach 70% of a model trained on ImageNet, and learn broad categories and where objects are; the same with two other children. *For us:* the data behind our first principle.
- Wang, Vong, Kim, Lake, "Finding structure in one child's linguistic experience", Cognitive Science (2023). https://cims.nyu.edu/~brenden/papers/WangEtAl2023CognitiveScience.pdf
  The words alone of one child give clusters of nouns and verbs; adding the frames gives a small gain in predicting a word, mostly for nouns and verbs.
- Jiang, Yang, Norman, Lake, Ren, "Continual Visual and Verbal Learning Through a Child's Egocentric Input" (2026). https://arxiv.org/abs/2606.05115 The earlier models cycle
  through shuffled data for hundreds of epochs; here one pass over the stream, with a memory.
- Qin et al., "A systematic investigation of learnability from single child linguistic input" (2024). https://arxiv.org/pdf/2402.07899

**10.2 Larger data and a fixed benchmark**
- Long et al., "The BabyView dataset" (2024, v2 2025). https://arxiv.org/abs/2406.10447v2 31 families, 868 hours, 6 months to 3 years, high resolution, **with the gyroscope and
  accelerometer of the camera**. *For us:* the turning of the camera is measured, a check of the path of the frame that the game finds.
- **short** Lin, Rust, …, Frank, Dupoux, "EgoBabyVLM: Benchmarking Cross-Modal Learning from Naturalistic Egocentric Video Data", NeurIPS 2026. https://arxiv.org/abs/2605.19130
  (challenge: https://facebookresearch.github.io/egobabyvlm/) Models trained on BabyView (about 863 hours) and nothing else, contrastive and generative; on the probes of words and
  grammar they fall to near chance, while the same models on captions written for the images come near CLIP; training the two sides together gives little to the vision or the
  language side, and often lowers it. *For us:* where the leaf stops, stated by its own authors, and a fixed set of tests.
- Tan et al., "Assessing the alignment between infants' visual and linguistic experience using multimodal language models" (2025). https://arxiv.org/abs/2511.18824v1 The moments in
  which a word and its referent are together are rare in what children see and hear.
- "Scaling cross-situational word learning on children's naturalistic experiences" (October 2026; authors and abstract to confirm). https://arxiv.org/pdf/2610.31842

**10.3 Structure before words**
- **short** Silva et al., "Objects Before Words: Object-First Inductive Biases for Grounding Language in Child-View Video", CogSci 2026. https://arxiv.org/abs/2606.12985 Objects are
  found and followed first (masks, short tracks, prototypes), and the words are then tied to them; better on the 22 concepts of Vong et al., modest gains outside. *For us:* the
  nearest idea to ours, with objects given by a segmenter in the place of concepts that are learned.

**10.4 Does seeing help a learner of text?**
- Zhuang, Fedorenko, Andreas, "Visual Grounding Helps Learn Word Meanings in Low-Data Regimes", NAACL 2024. https://arxiv.org/abs/2310.13257v2 It helps with little data only, and
  the present methods "fail to effectively leverage visual information".
- Zhuang, Fedorenko, Andreas, "Lexicon-Level Contrastive Visual-Grounding Improves Language Modeling", Findings of ACL 2024. https://arxiv.org/html/2403.14551v1
- Hu et al., "Findings of the Second BabyLM Challenge" (2024). https://arxiv.org/abs/2412.05149v1 In the track with images no entry did better than the baselines.
- Amariucai, Warstadt, "Acquiring Linguistic Knowledge from Multimodal Input" (2024). https://arxiv.org/html/2402.17936v1 Largely negative.
- Räsänen et al., "A model of early word acquisition based on realistic-scale audiovisual naming events" (2024), from raw speech. https://arxiv.org/html/2406.05259v1

**10.5 Not found.** A model that learns verbs or steps from a child's video; a model that uses the motion sensors of BabyView; a model in which the words read a description made of
concepts. One study on why verbs are harder than nouns: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12101840/

## 11. Plan of 2026-12-08, 14:34: where to resume

**Order of the work (the user's).**
1. *Pure states, numerics* (Section 3.5). A code of the game written to be read, each step of the text a step of the code; a dataset; runs until the pipeline is right.
2. *Mixed states.* The theory shrunk into a subsection after 3.5; the code upgraded; tested.
3. *Text.* Section 3.6 sharpened; then the simulations below.

**Stage 1, the data.**
- *What we have:* our own video (`theory_figures/data/realshort.mp4`, hand-held, 36 records; in colour in the file, used in grey so far; no measured path). It stays the example of
  Fig. 2.
- *First, a controlled stream in colour:* a held scene in colour carried along a known path by the known concepts (two shifts, the turn and the dilation in the plane; the turn of
  the hue and the gain in colour), at any resolution. Every quantity of Section 3.5 has its true value: the path, the held record, the background, the step.
- *Then a public video with a measured path:* TUM RGB-D, sequences fr1/rpy (27.67 s, 0.42 GB; the camera turned about its three axes) and fr1/xyz (30.09 s, 0.47 GB; moved along
  its three axes); colour, 640 × 480, 30 Hz, the path from a motion-capture system at 100 Hz. https://cvg.cit.tum.de/data/datasets/rgbd-dataset/download
- *For stage 2:* 3D Shapes, 480,000 images in colour of 64 × 64 with six known factors (three hues, scale, shape, orientation); the shape is a selection.
  https://www.github.com/deepmind/3d-shapes
- *For stage 3:* SAYCam and BabyView (the terms of access to be checked early).

**Stage 1, the code (proposed).** Python with NumPy and SciPy only. One command, `run_game.py --video … --config … --out …`. Modules named after the text:
`concepts.py` (the known generators and how a record is carried, Eq. 8); `step1.py` with one function for each item of Section 3.5, *given*, *assumed*, *integrated* (Eq. 12,
applied and never formed), *what comes out*, *the closure* (Eq. 23), and the loop; `step2.py` (the new concept, Eq. 14); `data.py` and `make_stream.py` (a video in; a controlled
stream with its truth out); `report.py` (the path with its posterior, the held record, the two densities, the evidence at each turn, the figures, a file of results); `config.py`
(every parameter in one place, with the names of the paper, and a factor of coarseness). The docstring of each function quotes the sentence and the equation it carries out.
*The point to settle first:* the exact grid over the frame serves up to three parameters (it is what ran on our video); with the dilation and the colour the frame has five or six,
and the packet of Eqs. 19 to 21 has to carry them, compared with the exact grid on three.

**Stage 3, the simulations for text** (`numerical benchmark tests.md`, part F), in this order: F3 (a stream with a known posterior: exact, so first); F1 with F7 (word and
referent, and words told out of step); F2 (the number of tellings; the decisive one); F4 (order); F5 (a word made of words); F6 (implementation and concept).

**Papers shortlisted, to read before stage 3.**
1. Lin, Rust, …, Frank, Dupoux, "EgoBabyVLM", NeurIPS 2026. https://arxiv.org/abs/2605.19130
2. Orhan, Lake, "Learning high-level visual representations from a child's perspective without strong inductive biases", Nat. Mach. Intell. 6, 271 (2024). https://arxiv.org/abs/2305.15372v2
3. Silva et al., "Objects Before Words", CogSci 2026. https://arxiv.org/abs/2606.12985
And, if the protocol of Vong et al. is followed for F1: Vong, Lake, Open Mind 10, 1253 (2026). https://arxiv.org/abs/2507.14749

## 12. Prior work for the first step on a grid (found 2026-12-09; abstracts only; to read)

- Frey, Jojic, "Transformation-invariant clustering using the EM algorithm", IEEE PAMI 25, 1–17 (2003). https://courses.cs.washington.edu/courses/cse577/04sp/readings/jojicfrey.pdf
  A discrete variable for the transformation in a mixture of Gaussians; EM learns the clusters and infers the transformation of each image.
- Frey, Jojic, "Fast, large-scale transformation-invariant clustering", NIPS 2001. https://proceedings.neurips.cc/paper_files/paper/2001/file/95f6870ff3dcd442254e334a9033d349-Paper.pdf
  The same with fast transforms: rotations, scales and translations of frames of 320 × 240.
- Jojic, Frey, "Learning flexible sprites in video layers", CVPR 2001. Objects in layers, each with an appearance and a mask.
- Jojic, Petrovic, Frey, Huang, "Transformed hidden Markov models: estimating mixture models and inferring spatial transformations in video sequences", CVPR 2000.
*For us:* the leaf nearest to the first step of the game on an exact grid, and to the user's "parts".

## 13. Maps between languages (found 2026-12-10 by a search; none read) — for `polynomial_concepts.md` §8c

- R. Montague, "Universal grammar", Theoria 36, 373 (1970). Syntax and meaning as two algebras; the reading as a map that keeps the operations.
  Known here through the account at https://plato.stanford.edu/entries/montague-semantics/
- T. Mikolov, Q. Le, I. Sutskever, "Exploiting similarities among languages for machine translation" (2013), arXiv:1309.4168 (number from memory).
  A linear map between the vectors of the words of two languages, learned from five thousand pairs of words (as quoted in the next paper).
- A. Conneau, G. Lample, M. Ranzato, L. Denoyer, H. Jégou, "Word translation without parallel data", ICLR 2018. https://arxiv.org/abs/1710.04087
  The same map with no pair told, by aligning the two spaces.
- A. Søgaard, S. Ruder, I. Vulić, "On the limitations of unsupervised bilingual dictionary induction", ACL 2018. https://arxiv.org/abs/1805.03620
  The assumption that the two spaces have nearly the same shape "is not true in general"; a weak signal from identical words makes the map more robust.
*For us:* these measure implementations (level three of §8c), with noise. A comparison of grammars (the invariants of the algebras of the words) was not looked for yet.

