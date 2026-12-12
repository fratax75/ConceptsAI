# Where the text sits in a transformer, and what it says for `Algebra`

Note of 2026-12-11, from the user's question of the morning: before the class `Algebra` is written, make the best
educated guess of where text is encoded in a transformer and how, so that the algebra of the words is interpreted in
the right place and nothing has to be restarted. It continues `equation_check.md` §36 of the paper's package (the Apple
paper read in full; attention as the posterior of a selection; "where the text sits"; §36.5, attention as what is left
when the frame is integrated out) and `literature_text.md` §6–7.

**How much of each source was read** (standing rule): the arXiv abstract of every paper cited; of Elhage et al. 2021
the sections on the residual stream, the two circuits, the path expansion and the MLP layers; of Geva et al. 2021 the
findings with their numbers; of Meng et al. 2022 the abstract and the hypothesis of §2.3; of Basareh et al. 2026 the
abstract and the tables of capacity; of Yang et al. 2018 the abstract and the conclusions; Movellan and Gabbur 2020 in
full (§36.2 of the notes). Nothing here is from memory alone; what is inferred is marked as ours.

---

## 1. The question, and the fact of ours that bears on it

Should a word be one concept (an operator of its own, a table) or a vector, with the concept shared? The test of
`polynomial_concepts.md` §8 already answers for our own model of text (Section 3.6, $X_w=Dp^2+\ell_w(\mathbf s)$ near a
maximum of the potential): the operators of the words generate an algebra of dimension four **whatever the number of
words**, one operator with $s$, $p$ and $1$: the words are one concept and a vector each. The question is whether the
transformer, which works, is built that way, and where each of its parts sits in our equations.

## 2. Where the text is, part by part (what the literature found)

A decoder-only transformer is an embedding, a stack of blocks (attention, then a feed-forward layer, each reading from
and adding to a shared vector, the residual stream), and an unembedding (Elhage et al. 2021).

| part of the transformer | what it holds, as found | source |
|---|---|---|
| **the token embedding** | one vector of $d$ numbers per token of the vocabulary; the same vector wherever the token occurs | the architecture |
| **the residual stream** | a vector of $d_{\text{model}}$ numbers per position (hundreds in small models, tens of thousands in large ones), a communication channel with no privileged basis; every layer reads from it by a linear projection and adds a linear projection back | Elhage et al. 2021 |
| **attention, the QK circuit** | $W_Q^\top W_K$, a bilinear form of rank at most $d_{\text{head}}$ (64 to 128): *where* a position attends | Elhage et al. 2021 |
| **attention, the OV circuit** | $W_OW_V$, rank at most $d_{\text{head}}$: *what* is read from the source position and written to the destination; the two circuits are independent; "the fundamental action of attention heads is moving information" | Elhage et al. 2021 |
| **the feed-forward layer** | $f(\mathbf x K^\top)V$: a key–value memory of $d_m$ pairs (4096 per layer in the model studied; two thirds of all parameters); each key fires on a pattern of the input (shallow, an $n$-gram, in the lower layers; a topic or a time range in the upper ones), each value is a distribution over the vocabulary; hundreds of memories are active for one input; the layer's output is a composition of them, refined through the layers by the residual | Geva et al. 2021 |
| **the middle feed-forward layers** | the factual associations (subject, relation, object): the mid-layer MLPs at the last token of the subject recall the properties of the subject, and attention at higher layers copies the result to the last position; a fact can be edited by a rank-one change of one such layer | Meng et al. 2022 |
| **the unembedding** | a vector per word; the logit of a word is the product of the residual stream with it, and the softmax gives the probability of the next word | the architecture |
| **the heads** | most can be removed at test time with little loss, some layers reduced to one head | Michel, Levy and Neubig 2019 |
| **features against dimensions** | the stream holds more features than it has dimensions, in superposition, when the features are sparse; concepts are directions (the linear representation hypothesis), made precise with a causal inner product; categorical concepts are simplices, hierarchies orthogonal | Elhage et al. 2022; Park, Choe and Veitch 2024; Park et al. 2025 |

## 3. How many numbers a word takes

- *Per word, what is specific to it:* its embedding and its unembedding, $2d$ numbers, with $d$ from 768 (GPT-2 small)
  to about $10^4$. Everything else, the matrices of attention and of the feed-forward layers, is shared by all words.
- *There is an optimal dimension* for a word vector, from a bias–variance trade-off of a loss that is invariant under
  rotations of the embedding (Yin and Shen 2018): too few dimensions lose the relations, too many fit the noise.
- *The dimension bounds the rank of what can be said.* With a softmax over word vectors, the matrix of log-probabilities
  (contexts by words) has rank at most $d+1$; natural language is "high-rank", so a plain softmax is a bottleneck, broken
  by a mixture of softmaxes (Yang et al. 2018).
- *Capacity:* about 2 bits of factual knowledge per parameter when the model is trained enough (Allen-Zhu and Li 2024;
  0.7 to 2.2 bits per parameter in Basareh et al. 2026, with signs of saturation).
- *The width needed grows with the logarithm of the number of facts:* the smallest model that memorises $N$ triples has
  $d\simeq2.76\ln(N+80.6)-10.1$, from $d\approx3$ at 45 facts to $d=19$ at 49 920 (Basareh et al. 2026). **The frame does
  not need one coordinate per thing to tell apart; it needs a logarithm of their number**, which is superposition seen
  from the other side.
- *Heads:* each works in 64 to 128 dimensions, and most are redundant (Michel et al. 2019).

## 4. One operator per word, or one vector: what the field tried

| model | the word is | outcome |
|---|---|---|
| Baroni and Zamparelli 2010 | a noun a vector; an adjective a matrix of its own ($300\times300$), fitted by regression on the pairs observed | better than the sums and products of vectors on adjective–noun pairs |
| Socher et al. 2012 (MV-RNN) | every word a vector **and** a matrix; the matrix of one is applied to the vector of its neighbour | superseded the next year by a shared tensor (the recursive neural tensor network), to cut the parameters per word |
| Coecke, Sadrzadeh and Clark 2010 | a tensor whose order is the grammatical type (a noun a vector, an adjective a matrix, a verb a tensor of order three); the grammar given | the frame of §8c of the note; read in the package |
| the transformer (Vaswani et al. 2017) | a vector; the operators (attention, feed-forward) shared by all words and fixed per layer | the architecture that works |

The field moved from "a matrix per word" to "a vector per word and shared operators", for the count of parameters
and for generalisation. **Our own algebra says the same**: an operator of its own for every word would make the
algebra of the words grow with the vocabulary; the test of §8 gives dimension four for any number of words. The
answer to the user's question is therefore the same from three sides: **a word is a vector in the frame; the concepts
are shared, and few.** What the transformer leaves open is what the frame and the shared operators *are*; that is where
our reading enters.

## 5. The dictionary, transformer to our equations (ours; to be tested, §7)

| transformer | ours | where in the paper |
|---|---|---|
| the residual stream at a position | the frame $\mathbf s$ of the description at that sample, with the selection $a$ | Section 3.6, Eq. 24 |
| the embedding of a word $\mathbf e_w$ | the vector $\mathbf u_w$ of the word: how the word moves the frame when it is told (the OV side) and which potential it reads | Section 3.6; `polynomial_concepts.md` §8 |
| the unembedding and the softmax | the word as a told label of the description: $p(w\,\vert\,a,\mathbf s)=e^{\ell_w(a,\mathbf s)}$, $\sum_we^{\ell_w}=1$ | Eq. 24 |
| the attention pattern (QK) over the positions before | the posterior over which earlier frame or held record counts: Eq. 11 for a selection among records; along a stream the pairs $G_{tt'}$ of §36.5, the memory of the frame | Eq. 11; §36.5 |
| the OV circuit of a head | one step of the frame, read from an earlier position: a transport | Eq. 12, the step $e^{D^{kl}p_kp_l}$ with the drift that a word gives |
| the feed-forward layer, $\sum_k f(\mathbf k_k\cdot\mathbf s)\mathbf v_k$ | the potential $\ell(\mathbf s)$ on the frame as a sum of bumps, each with a direction it writes: the Hopfield energy, a mixture (Ramsauer et al. 2020; Movellan and Gabbur 2020) | Eq. 12, $\ell$; §36.2 |
| the middle layers' facts | the held records and their descriptions, recalled by the potential at the subject | Eq. 8, $\bar{\mathbf z}^0$ |
| depth | turns of the loop of Section 3.5; the cumulants of order three and four of the interaction between tokens, which the harmonic frame does not hold (§36.5) | Section 3.5 |
| the heads | several readings of the frame in parallel, each in a subspace: several selections (which coordinates are read); most redundant, as Michel et al. found | §36.4, the kinds of words |
| the weights shared by all tokens | the concept shared by all words; a vector each | §8 of the note |
| $W_Q^\top W_K$ learned as a free matrix | the symmetric pair term of §36.5, which the frame gives from $D$ and $c$ with no free matrix; the antisymmetric term is the commutator of the generators, their constants of structure, not learned per pair | §36.5 |

Two things the transformer does not have and we do, which is where the understanding the user speaks of would enter:
the frame is **grounded** (it is the frame of the concepts of the senses, known before any word, §36.4, Harnad 1990,
Vong et al. 2024), and the operators are **concepts** (tables with their algebra), where the transformer learns an
implementation per layer. And one thing it has that our Section 3.6 does not yet: a potential that is a sum of many
bumps with their own write directions (the feed-forward memory), where our $\ell_w$ is harmonic or a logarithm of a
sum of exponentials; the Hopfield form is the natural general form for $\ell$ (one key per held description).

## 6. The educated guess

1. **Text sits in the frame.** A word is a vector $\mathbf u_w$ in the frame of the description, told as a label; the frame
   has few coordinates relative to the vocabulary (a logarithm of the number of things to tell apart, §3), and the words
   live in it in superposition. This is Section 3.6 as it stands, and it is the transformer's embedding.
2. **The concepts of text are the shared operators, and they are few**: the step of the frame along the text (the
   transport, OV), the reading of the past (the posterior over positions, QK), and the potential on the frame (the
   memory, the feed-forward layer). The algebra of the words is the algebra of these few operators with the vectors of
   the words as their amounts; the test of §8 (small algebra against the whole space) is the measurement of it.
3. **What is not in the frame is on the "pixels" of text**: the selections (types, which products vanish: G6 of §8a),
   the order (the antisymmetric term), the identity of a token as a label. As in vision (algebra.md §7), the split is
   motions in the frame, selections outside it.
4. **The architecture is the right one and the understanding is what it lacks**: the dictionary of §5 maps every
   part of a transformer onto an object of Section 3; what we add is what fixes those parts, the grounding of the
   frame and the algebra of the operators, so that the matrices are not free. The Bayesian readings that stop at one
   head (§36.3) change nothing because they keep the matrices free.

**What this fixes, and what it leaves free, for the code.** The class `Algebra` is the same for vision and for text: a
set of letters with their constants, their closure, their invariants, their words and their dictionaries; whether a
letter has a table in $x$ and $p$ (vision, our text model) or only its constants (a grammar told) is a property of the
letters, not of the class. The guess above enters later, at the classes of text (a `Frame` of few coordinates, words as
vectors with a potential of the Hopfield form, the evidence operator along a text): nothing written now has to be
restarted if the guess is wrong, because the guess is data for `Algebra`, not its structure.

## 7. The tests that decide, with a number for an answer

1. **The size of the algebra of the words on a trained model** (the test of §8, made concrete). In a small
   transformer (GPT-2 small, 12 layers, $d=768$), take one block and the map it makes of the residual stream at a
   position for a fixed context; its Jacobian is the implementation of "what this token does to the frame". Compute the
   Lie algebra that the Jacobians of many tokens generate under the commutator, with the rounds of `Algebra::close`,
   and its dimension against the number of tokens: small and saturating means one concept and a vector each; growing
   with the tokens means implementations only. Our model (§8) gives 4; two random matrices give the whole space.
2. **The invariants of two languages** (§8c): the same on the word operators fitted to two corpora or two languages.
3. **The number of coordinates of the frame against the number of words told** (the logarithm of §3, on our own
   model: how many words a frame of $K$ coordinates holds apart in superposition, against $K$).
4. **The feed-forward form of the potential** against the harmonic one in our Section 3.6 model: evidence of a text
   with $\ell=\mathrm{lse}_k(\mathbf k_k\cdot\mathbf s)$ against $\ell=\mathbf u\cdot\mathbf s$ and $-\tfrac12c\mathbf s^2$, at equal counts of parameters.

Tests 1 and 2 need `Algebra` and nothing else of the code; they are the first tests of `Algebra` on data that are
not ours.

### 7a. Test 1, run on 2026-12-11 (`check_word_algebra_gpt2.py`, results in `check_word_algebra_gpt2_results.txt`)

*In the names of `generators_and_laws.md` (12-12): the Jacobians of a block are implementations, $Q_{\rm mat}$; the test asks whether
generators $Q_{\rm op}$ are behind them, and finds none.*

GPT-2 small (12 layers, $d=768$, 124 M parameters), the context "The committee met on Tuesday to discuss the budget of
the" and the token at the last position varied over 200 tokens; the operator of a token is the Jacobian $J_w$ of one
block at that position; ranks on 32 768 sampled entries of the $768\times768$ matrices, relative tolerance $10^{-8}$; the
closure as `Algebra::close`, two rounds, 6 tokens; the reference 200 and 6 random matrices of the same size and norm.

| | layer 0 | layer 5 | layer 11 | 200 random matrices |
|---|---|---|---|---|
| dimension of the span of $\{J_w-1\}$, $n=5,10,20,50,100,200$ | $=n$ | $=n$ | $=n$ | $=n$ |
| singular values, 2nd / 50th / last, relative to the first | 0.51 / 0.078 / 0.010 | 0.29 / 0.065 / 0.014 | 0.36 / 0.085 / 0.010 | 0.996 / 0.958 / 0.857 |
| directions above 10% of the first | 22 | 16 | 33 | 200 |
| closure of 6 tokens, dimension after rounds 1 and 2 | 21, 91 | 21, 91 | | 21, 91 |

**What it says.**

1. *Implementations only, as §8 of the note predicted for a learner of matrices.* The span of the operators grows with the
   number of tokens at every layer, with no saturation at 200; and six tokens generate under the commutator exactly what six
   letters with no relation at all generate (the counts of the free Lie algebra, Witt's formula: $6, 21, 91$), the same as
   six random matrices. At the level of the Jacobians of a block, no two tokens share an operator and there is no small
   algebra of word operators.
2. *But the span is not that of random matrices.* Its singular values fall by two orders of magnitude where those of random
   matrices stay flat: 16 to 33 directions carry more than a tenth of the first, against 200 for random. There is a
   strongly shared part, a few tens of directions, and a long tail of a few per cent per token.
3. *Why, from the structure of the block.* $J_w=1+J^{\text{attn}}_w+\sum_k\mathrm{gelu}'(\mathbf k_k\cdot\mathbf h_w)\,\mathbf v_k\mathbf k_k^\top$:
   the feed-forward part is the sum of the 3072 memories of the layer, each a rank-one operator $\mathbf v_k\mathbf k_k^\top$,
   **gated by the token** (which memories are on, and how much). Two tokens differ in their gates, so they never share an
   operator; the span of the $J_w$ over many tokens is bounded by the number of memories plus the heads, a few thousand,
   between 200 and 589 824, and would saturate there with thousands of tokens (a check for later; 1.7 s per Jacobian here).
   The commutator of two rank-one memories, $[\mathbf v_a\mathbf k_a^\top,\mathbf v_b\mathbf k_b^\top]=(\mathbf k_a\!\cdot\!\mathbf v_b)\,\mathbf v_a\mathbf k_b^\top-(\mathbf k_b\!\cdot\!\mathbf v_a)\,\mathbf v_b\mathbf k_a^\top$,
   is a new direction at every round: the free counts.
4. *What the word is, then, in a transformer:* its vector, and through the keys, **a selection of the shared memories**, a
   gating pattern. In the space of the keys (3072 coordinates) the gates are diagonal and commute with each other: a bag;
   conjugated into the residual stream by $W_{\text{in}}$ and $W_{\text{out}}$ they do not. This is the user's intuition that
   text has selections, products that vanish (G6 of §8a), seen in the trained net: the per-word part of the operator is a
   selection, not a generator.
5. *For the plan.* The hypothesis "one concept and a vector each" is not refuted and not confirmed by the Jacobians of a
   trained net: there the word enters as a gating, and every gating is its own matrix. The hypothesis is tested on operators
   fitted to text in our own form (tests 2 and 4), where the potential is the sum of bumps and the word's part is which
   bumps it reads; and what this run adds to our model is the gate: a word is a vector *and a selection of the memories of
   the potential*. Nothing changes for the class `Algebra`; what it would need to read a trained net directly is letters
   given as matrices (G7), which is deferred to `Implementation`.

## 9. From the user, 2026-12-11, 20:25: text as a 1-D flow, orbits as waveforms, and the harmonic potential

**The user's point.** The "musicality" of a language is rhythm, a waveform: the nearest thing to an orbit that we feel. A
text is a 1-D flow; the isometries of a line are the shifts; a shift moves an orbit, and a language has its own orbits,
the waveforms with which it combines words. Vision is learned by orbits, so text could be; and since most of what we
perceive comes from the eyes, the waveforms of a language may reflect the waves we see. The harmonic potential of our
model is an assumption: can this view improve it?

**Claude's reaction.**
1. *The harmonic potential is ours and provisional.* It is the second-order expansion of $\ell_w$ about a maximum
   (`equation_check.md` §34), the solvable case; Section 3.6 itself gives, from $\sum_we^{\ell_w}=1$, the log-sum-exp form
   $\ell_w=\mathbf u_w\cdot\mathbf s-\ln\sum_{w'}e^{\mathbf u_{w'}\cdot\mathbf s}$; the trained net gives a sum of gated bumps (§7a).
   Test 4 of §7 compares the forms.
2. *What of the wave is already in the equations.* Eq. 6 is a waveform, $p^2+\omega^2$, the orbit of a shift; by Prony
   (`polynomial_concepts.md` §3) any concept of a 1-D flow on $L$ channels is a polynomial in $p$ whose roots are
   frequencies and decay rates: the orbit of a word along a text is a sum of damped waves, and rhythm is the invariant
   $p^2$ of the shifts. The shift has no exact finite representation but through its compact part, rotations $e^{i\omega t}$
   (`algebra.md` §5): this is why transformers write a position as sinusoids (Vaswani et al. 2017) or as rotations by
   $\omega t$ (RoPE, Su et al. 2021): a position is a point on the orbit of a turn. The frame of a compact concept is in
   Fourier modes (`algebra.md` §7 F).
3. *What goes beyond, as a hypothesis with two tests.* That the trajectory $\mathbf s(t)$ of the frame along a text has
   waveforms inherited from the concepts of the senses is the weak form of §8c plus a statement on the step of the frame
   (the drift and $D$ of Eq. 12 along a text). (i) For `Potential`: the potential of a word as *one bump moved by the
   concepts*, $\ell(\mathbf s)=\ln\sum_ke^{\lambda(\mathbf s-g_k\mathbf s_0)}$ with $g_k$ group elements, beside the harmonic and the
   log-sum-exp forms, compared on one text at equal counts of parameters (test 4, extended); it is the form under which
   the words share one algebra (§8 of the note) and the memories are orbits (this evening's exchange). (ii) On a trained
   model: whether the residual stream along a sentence is oscillatory in some subspace (a few frequencies at the scale of
   clauses and sentences), against a shuffled text.
4. *Literature to read before any of this enters the paper* (from memory; none read): G. Buzsáki, *Rhythms of the
   Brain* (Oxford University Press, 2006), suggested by the user (20:57): the experiments showing that neurons work with
   rhythms, the natural extension of this view, since a brain that works with waveforms would base its learning on them;
   cortical rhythms in speech at the syllable and phrase scales (Giraud and Poeppel 2012); music and language (Patel 2008;
   the shared syntactic integration hypothesis, Patel 2003); sinusoidal positions (Vaswani et al. 2017, §3.5) and rotary
   positions (Su et al. 2021, RoPE).

## 10. Sources

- Elhage, N. et al., "A Mathematical Framework for Transformer Circuits", Transformer Circuits Thread, 2021. https://transformer-circuits.pub/2021/framework/index.html
- Geva, M., Schuster, R., Berant, J., Levy, O., "Transformer Feed-Forward Layers Are Key-Value Memories", EMNLP 2021. https://arxiv.org/abs/2012.14913
- Meng, K., Bau, D., Andonian, A., Belinkov, Y., "Locating and Editing Factual Associations in GPT", NeurIPS 2022. https://arxiv.org/abs/2202.05262
- Michel, P., Levy, O., Neubig, G., "Are Sixteen Heads Really Better than One?", NeurIPS 2019. https://arxiv.org/abs/1905.10650
- Elhage, N. et al., "Toy Models of Superposition", 2022. https://transformer-circuits.pub/2022/toy_model/index.html
- Park, K., Choe, Y. J., Veitch, V., "The Linear Representation Hypothesis and the Geometry of Large Language Models", ICML 2024. https://arxiv.org/abs/2311.03658 ; Park, Choe, Jiang, Veitch, "The Geometry of Categorical and Hierarchical Concepts in Large Language Models", ICLR 2025. https://arxiv.org/abs/2406.01506
- Yin, Z., Shen, Y., "On the Dimensionality of Word Embedding", NeurIPS 2018. https://arxiv.org/abs/1812.04224
- Yang, Z., Dai, Z., Salakhutdinov, R., Cohen, W. W., "Breaking the Softmax Bottleneck: A High-Rank RNN Language Model", ICLR 2018. https://arxiv.org/abs/1711.03953
- Allen-Zhu, Z., Li, Y., "Physics of Language Models: Part 3.3, Knowledge Capacity Scaling Laws", ICLR 2025. https://arxiv.org/abs/2404.05405
- Basareh, A., Sanjay, R., de Mello, D., Saparov, A., "How Much Information Can We Fit Inside a Transformer?", 2026. https://arxiv.org/abs/2610.34553
- Baroni, M., Zamparelli, R., "Nouns are Vectors, Adjectives are Matrices", EMNLP 2010. https://aclanthology.org/D10-1115/
- Socher, R., Huval, B., Manning, C. D., Ng, A. Y., "Semantic Compositionality through Recursive Matrix-Vector Spaces", EMNLP 2012. https://aclanthology.org/D12-1110/
- Ramsauer, H. et al., "Hopfield Networks is All You Need", ICLR 2021. https://arxiv.org/abs/2008.02217
- Müller, S., Hollmann, N., Pineda Arango, S., Grabocka, J., Hutter, F., "Transformers Can Do Bayesian Inference", ICLR 2022. https://arxiv.org/abs/2112.10510
- Xie, S. M., Raghunathan, A., Liang, P., Ma, T., "An Explanation of In-context Learning as Implicit Bayesian Inference", ICLR 2022. https://arxiv.org/abs/2111.02080
- Movellan, J. R., Gabbur, P., "Probabilistic Transformers", 2020. https://arxiv.org/abs/2010.15583 (the user's PDF, read in full)
