# Numerical benchmark tests — ideas collected while reading

A running list. Each entry: where it comes from, the test, what is measured, what our theory says about it, and whether the entry is from the reading notes or from memory.
Nothing here has been run unless it says so. Opened 2026-12-06.

**How entries are used** (writing rules, section 3): a test or dataset taken from a paper is cited in the table where we make the comparison; a method is cited where we compute with it.

## A. What we have already run (our own baselines, scripts in `theory_figures/`)

| Test | Result | Script |
|---|---|---|
| A video from a hand-held camera: how much of the change between records the known concepts leave | shifts leave 15.0 %; with the turn 5.0 %; dilation 4.7 %; shears 3.7 %; gain and offset 2.9 % | `check_context_as_frames.py` |
| The same video: the turn found from what the shifts leave | cosine 0.66 with the generator of the turn; angle summed 18.7° against 19.5° from the game | `check_context_as_frames.py`, `check_loop_video_rot.py` |
| One packet against the exact posterior, tilted structure (34°) | product in the frame axes misses 3.6 % of the evidence; Gaussian packet 0.42 %; product in the axes of the packet 0.06 % | `check_general_packet.py` |
| Curved structure | product 4.3 %; Gaussian 5.9 %; with a bend 1.4 %; sums of two and three products 0.75 % and 0.11 % | `check_general_packet.py` |
| Many frame parameters, $\ell=N e^{-r^2/2N}$ | the miss stays near 0.0025 while the evidence grows as $N$ | `check_packets.py` |
| Two structures | weights within 0.002 of the exact ones | `check_packets.py` |
| A record that moves, one frame parameter: the Gaussian packet along the stream | 1.35 % of the evidence missed; mean within 0.04 while the record moves over 2.95 | `check_packet_stream.py` |
| The family ψ₀ = 1/θ in two frame parameters | leading eigenvalue 0.5001 against 0.5; overlap 1.000000 | `check_dressing_many_parameters.py` |

## B. Tests found in the papers read

| Source | Test and data | What is measured | What ours should show | From |
|---|---|---|---|---|
| Scheres 2012 (cryo-EM refinement) | images at a signal far below the noise; a structure unknown, the orientation of each image hidden | resolution by the correlation of two reconstructions from independent halves of the data ("gold standard") | our first step with the concept known; the same split in two halves as a guard against a record that fits the background | notes 5j |
| Frey & Jojic 2000; Jojic et al. 2000 (transformed hidden Markov model) | an outdoor video, 625 translations and 5 clusters; a truck behind a gate | the clusters and the path recovered; needs a prior on the motion set by hand | the same with the step learned and no list of transformations; cost against the number of frame parameters | notes 5i |
| Sohl-Dickstein, Wang & Olshausen 2010 | patches of natural movies; 15 operators | the error of predicting a frame from the one before | the same error against the number of concepts, counted by the evidence | notes 5j |
| Rao & Ruderman 1999; Miao & Rao 2007 | pairs of images, shifted or turned by small amounts; six affine generators from pairs | the generators against the analytic ones | the generators as a by-product; the amounts with their posterior | notes 5j |
| Cohen & Welling 2014 | pairs of images related by a turn | the invariants as features for a classifier with few labels | the invariants of the first way in the same role | notes 5j (the classifier part from memory) |
| Chau et al. 2022 | MNIST, single images | the transformations learned (stretch, shear) and the shapes | the same from single images; cost in the number of amounts, where theirs grows exponentially | notes 5j |
| van der Wilk et al. 2018 | MNIST and a rotated version | whether the marginal likelihood chooses the right amount of invariance | the evidence choosing the concepts, without labels | notes 5j (datasets from memory) |
| Kosiorek et al. 2019 (capsule autoencoder) | MNIST, SVHN, CIFAR-10 without labels | accuracy of classes found without labels | Section 3.7: kinds found by the evidence; a background modelled, which they name as their limit | notes 5h (datasets from memory) |
| Greff et al. 2019; Locatello et al. 2020 | synthetic scenes of several objects (CLEVR and similar) | how well the masks match the objects | parts of a record (Eq. 44) with frames; the order of hiding | notes 5h (datasets from memory) |
| Kosiorek et al. 2018; Kossen et al. 2020 | moving digits; bouncing balls | objects followed in time; error of predicting the next frames | a stream with a step; the wave function with a phase (equation check, 25.2) | notes 5i (datasets from memory) |
| Williams & Titsias 2004 | short videos with two moving people over a background | the appearance, mask and background of each | two things with probabilities, with the step | notes 5i (data from memory) |
| Zhu, Chen & Yuille 2006 | images known to contain an object at an unknown place | the structure grown from the background by gain of likelihood | the count of concepts by the evidence, from the background up | notes 5i |
| Kim & Lamacraft 2025; Offer 2018; Yuille & Coughlan 2000 | a point moving as a random walk in a white background | the threshold below which the path cannot be followed | the threshold from the evidence; a record that moves at speed $v$ is followed while $v<2D\kappa$, where its evidence $D\kappa^2-v^2/4D$ falls to that of the background | the threshold by hand from Eq. 37 (equation check, 26.4), not run; Offer and Yuille–Coughlan not read |
| Halperin & Lax 1966 | screened charges in three dimensions, a Gaussian potential | computed curves a(ν), b(ν) for the tail of the density of states, b going from ν^{1/2} to ν² | the probability that a background alone gives an evidence λ, in several frame parameters, against their curves | notes 9 |
| Alspach & Sorenson 1972 | a tracking problem with a posterior of several maxima (their Fig. 6) | the error of a sum of Gaussians against the extended filter | the packet and the sum of packets along a stream, with the number of terms set by the evidence | notes 9 |
| Hestness et al. 2017 (already in Fig. 1) | published exponents of error against the number of samples | the law of the samples | how many samples a learner by concepts needs for the same accuracy | manuscript Section 2 |

## C. Tests for the last section: where the theory says a learner by concepts should do better

To be designed when the theory is complete. Candidates, each with the quantity that would decide it:

1. **Samples needed for a given accuracy**, against a learner that keeps fixed points (the law of Section 2): the same task, the number of samples varied over decades.
2. **Many frame parameters.** Accuracy and cost as the number of frame parameters grows, where a grid and a list of transformations grow exponentially.
3. **A background that is not white, and not known.** The closure finds it; the test is a background with structure of its own (texture, a second moving thing).
4. **Counting.** The number of concepts, of structures and of kinds found by the evidence, against the true number, with no number given by hand.
5. **Frames outside the range of the training.** A concept learned from small amounts, used at large ones.
6. **Composition.** Two concepts learned apart, used together on records never seen together.
7. **A stream made from its description.** A held record, the generators and a path of frames give the stream back: the error against the number of numbers kept for each sample.
8. **Text** (after the theory for it): the same tests on a stream of symbols.

## D. Rules for a test (proposed, for the user's decision)

- The quantity that decides the test is written before the test is run.
- Every number from a script with its results file; the data and the seed recorded.
- The comparison is with the published number on the same data, cited in the table.

## E. Text: tests met in the reading of 2026-12-07 (candidates only; numerics are paused)

Notes and links: `literature_text.md`; discussion: `equation_check.md` §30. None of these has been run.

| Test | Where it comes from | What it would show for us |
|---|---|---|
| Entropy per symbol of a text, by prediction | Shannon 1951 (about one bit per letter with 100 letters of context) | the evidence per sample, $\lambda_0$, on a real stream of symbols, in the units everyone uses |
| Mutual information between two symbols against their distance | Lin, Tegmark 2017; Pestun, Vlassopoulos 2017 quote $l^{-0.37}$ for $25<l<1000$ on two books | one frame gives an exponential; the ladder of descriptions should give a power law, with an exponent to be predicted |
| Streams drawn from a hidden Markov source: the operators, up to a change of basis | Jaeger 2000 (the "probability clock"); Hsu, Kakade, Zhang 2012 (spectral algorithm, with guarantees) | the baseline to match on streams of symbols before any claim; a case where the true operators are known |
| The belief state inside a model trained on such streams | Shai et al. 2024 (the Mess3 process, three hidden states) | our $\pi_t$ against what a transformer holds, on the same source and the same number of samples: the law of the samples for each |
| Learning a task from a few examples in the prompt, on a mixture of hidden Markov sources | Xie et al. 2022 (the GINC data set) | the inference of a latent concept done explicitly, against the same done implicitly |
| Analogy questions (a is to b as c is to ?) | Mikolov, Yih, Zweig 2013 (about 40% of the syntactic questions) | a concept as a shift, the simplest implementation; whether a generator found on pairs answers them |
| Seven verbs recognised in video: pick up, put down, stack, unstack, move, assemble, disassemble | Siskind 2001 | from the path of the description to its verb; the test closest to "text as a description" |
| The shifter: a row of random bits and its copy shifted one pixel left or right (with two redundant rows) | Dayan, Hinton, Neal, Zemel 1995, Fig. 1 and 4 | one unitary concept and one selection hidden in binary patterns: the smallest test of "learn one more concept", with a published learner to compare |
| Morphs between walking, running, limping, marching, shown as a dozen moving dots | Giese, Lappe 2002, as reported by Gärdenfors, Warglien 2012 | a record that is already a description (the joints): kinds of action as kinds of path |
| Birdsong from a Lorenz attractor with two control parameters, recognised in 600 ms | Friston 2010, Fig. 1 | a stream whose records change and whose kind is two numbers: the invariants against the frame |


## F. Tests of the text model of Section 3.6 (proposed 2026-12-08; numerics paused)

Each test is taken from a paper of the transformer literature, with its protocol, and asks one thing of Eqs. 24 to 26. Data for F1 to F5: the video of Fig. 2 and streams made from it
by Eq. 8 read from right to left, with words told for the selections (the tree, the vase, the plant) and for the steps (left, right, up, down, turns, nearer).

- **F1. A word and its referent** (Vong et al. 2024). Four-way choice of the record that a word names, on records not seen; their numbers on a child's data: 61.6% after 61 hours,
  25% by chance. Ours: the posterior of the word, Eq. 11 with a word for the response. To report: accuracy against the number of times each word was told.
- **F2. The number of tellings** (Kaplan et al. 2020). The loss on the words against the number of words told, with the description known from the records and with the words alone
  (Eq. 26). The law of the samples of Section 2 says what to expect: the exponent $2\nu/N$ with $N$ the coordinates of the description in the first case.
- **F3. A stream with a known posterior** (Agarwal, Dalal, Misra 2025). Words drawn from Eq. 24 on a known path; the entropy of the next word from the operator of Eq. 12 is exact. A
  small transformer trained on the words alone is compared with it place by place, as in their "wind tunnels", and the number of streams it needs is counted.
- **F4. Order** (Elhage et al. 2021; Nichani et al. 2024). Sentences that differ in the order of two steps of concepts that do not commute (a shift and a turn). With generators the
  difference is the commutator, with nothing more to learn; to report: the records returned for the two orders.
- **F5. A word made of words** (Harnad 1990). A new word defined by two that are known ("zebra" = "horse" and "stripes"): identified at first sight, with no telling.
- **F6. Implementation and concept** (Chughtai, Chan, Nanda 2023). From different starts the matrices found differ; what is the same is to be shown: the constants of structure of the
  generators.

- **F7. Words that are told out of step** (Tan et al. 2025; EgoBabyVLM 2026). The same stream as F1, with the words told at a delay, or while the referent is out of view, in a
  fraction of the cases that is varied. The methods by co-occurrence fall to chance as the fraction grows; ours reads the word against the path of the description. To report: F1
  against that fraction.


## G. The game for pure states: what "the pipeline is right" means, and the first runs (2026-12-08)

On a controlled stream (a held scene in colour seen along a known path, `game/make_stream.py`) four measures, agreed with the user:
1. **The path**: the frame found for each record against the true one. *On the grid:* every frame the true one. *Between the points of the grid:* rms error the rounding of the grid.
2. **The held record**: rms error against the true scene, where the records reach, in units of the contrast of the scene.
3. **The evidence**: no turn of the plain loop lowers it; an added concept that is in the data gains; one that is not there costs the logarithm of the frames offered.
4. **The closure**: the background and the step returned against the true ones.

| run (`game/runs/`) | 1. path | 2. held record | 3. evidence | 4. closure |
|---|---|---|---|---|
| stream, coarse 4, shifts and turn | exact (four seeds) | 0.046–0.057 | the turn gains $1.53\times10^5$ | $D$, drift exact; variance 5% high |
| stream with no turn, turn offered | exact | 0.014 | $-2.83=-\ln 17$ | exact; variance 4% low |
| our video, coarse 2, in colour | $(-8,2)$ px, 19.5° first to last | — | the turn gains $3.2\times10^5$ | — |

Still to run: the packet against the grid; the dilation; the colour; full resolution (the user).
