# Handover — NEW DOCUMENT "Learning from first principles via self-consistent games of concepts" (started 2026-11-27)

The old text (OT), `theory_physicist.tex` with `supplementary_information.tex` and its two figures, is ARCHIVED in `archive/old_text_2026-11-27/` (user, 2026-11-27); the working set is the new pair only. The previous handovers are in `archive/` (the last: `handover_summary_until_2026-11-27_restructure.md`, which holds the correction of 2026-11-26 and all results).
NEW FILES: `games_of_concepts.tex` (main, 11 pages) and `games_of_concepts_si.tex` (its own SI, 12 pages, four sections, one per section of the main text), linked both ways through xr. The word "evolutionary" is removed everywhere (user, 2026-11-27).

## Build and checks
`pdflatex games_of_concepts; pdflatex games_of_concepts_si; bibtex` of each; then two more `pdflatex` of each. Extra checks: every SI citation also cited in the main text; SI sections cited in order S1…S4. Checks after every edit: no undefined references, no overfull
boxes, no forward references (figures excepted). Every number from a script in `theory_figures/`; every reference verified before citing (bib `comment` field with the date).

## Writing rules (unchanged, plus the user's rules of 2026-11-27)
One new concept per sentence; no symbol beyond those defined; introduce a quantity by what it is made of; show steps in equations rather than instructions in prose; general first, special cases
after; theory first, numerics after; no forward references and NO ANTICIPATION (a section is not named by its outcome). POSITIVE language: what exists is the enabler of what comes next; a limit is
written as a requirement for the next step, never as a failure of what was done. Extract the "context" of the old text and leave its "background" behind.
ON PRIOR WORK (user, 2026-11-27): the strength of the work is to bring together things done elsewhere in a way nobody did; the novelty is the whole. An equation that others have studied in
part is welcome and is cited plainly, in as few lines as its place in the paper deserves, with no defensive account of differences. Accuracy of each attribution stays a hard rule: read before citing.

## The plan of the new document, point by point (user, 2026-11-27) and its state
1. TITLE: "Evolutionary learning from first principles via self-consistent games of concepts" (user's; in the file). My note to the user: in machine learning "evolutionary learning" names genetic
   algorithms; alternatives offered: "cumulative" or "continual"; and the accumulation of concepts is not yet tested. DECISION PENDING.
2. Abstract: later. 3. Notation: as the OT (in the file; y and P of Section 3 not yet in the table).
4. Section 1 "The goal and the setting" — DRAFTED: the goal (a learning that can evolve, at a sustainable cost); two stages, TRAINING (labelled samples, short) and PRACTICE (a stream of records
   without response, continuous in time, long); Eq. response (with its error η), Eq. observation with w_i^a(t) and e_i(t) as two independent PROCESSES, multiplicative and additive (examples; the
   logarithm does not remove the multiplicative one when the additive is present).
5. Section 2 "Information in the embedding space" — DRAFTED: the three metrics (OT Eq. 3) and the signal-to-noise ratios (OT Eq. 5) with its derivation in the text (stationary values of the ratio
   of the two lengths); the Gaussian case deferred. SI: ONE section to be made from OT S1–S6 with a single narrative — NOT DONE (pointer still to si:fisher).
6. OT Section 3 (the frame) is NOT carried over; the frames and generators are introduced in the new Section 4 as needed.
7. Section 3 "First-principles learning from a predictor" — DRAFTED: the predictor P_o(y) of an input y (labels or pretext targets); studied from first principles to know its requirements and how
   to extend it; the mathematics (Bayesian field theory, one sentence); the field equation and the evidence (OT Eqs. 16–17) with their symbols defined, derivation in the SI; "linear, elliptic,
   single solution"; the IMITATION GAME reading (turing1950 verified; Turing's game is a test by an interrogator — the text says the predictor is judged by how well its values pass for the targets);
   the law B = 2^{Σ(ε)N}; ONE figure (fig_memory.pdf, `make_fig_memory.py`): memory of the samples kept, B(N+1)×8 bytes, against the complexity Σ(ε)N, simulations only, both families on one line of
   slope 0.91 (memory ×1000 per 11 bits; continued: 1 GB at 27 bits, 1 TB at 38, 1 PB at 49); memory justified twice: the samples are the sources, and the ε-entropy of the class is of the same
   order for any representation (kolmogorov1959); the evolutionary requirement paragraph (complexity adds, memory multiplies; two ways open).
   NOT DONE / PENDING: (a) the ceiling of the largest data set in bytes; (b) the second axis of time with the growth of memory — needs verified data, and NOTE: memory grows EXPONENTIALLY in time
   (Moore), so the complexity within reach grows LINEARLY in time (1/0.91 bit per doubling), it does not take "an exponential number of years"; (c) the literature gives exponents (N ≈ 2ν/α, 6 to 57),
   not points on the line — no published points can be placed without assuming L/ℓ and ν; (d) C_ν analytically — an estimate is possible from the spectrum of the prior (modes resolved by B samples),
   to derive and compare with the measured 2.4 / 3.2 and with the slope 0.78–0.80 measured against 1; (e) the SI as ONE section from OT S11–S17.
8. Section 4 "The self-consistent game of concepts" — OPENING DRAFTED: the field equation = predictor + sources; the other way = a GENERATOR: Eq. G-setting (records and response both on the orbit of
   the frame: z = e^{s·Q} w̄ x̃ + e, F = e^{s·R} c x̃ + η), Eq. G-law-ode (∂/∂s_k of the footprints = generator × footprints: a differential equation with no source, fixed by its generator and one
   value); the way of Lie (olver1993 verified); a generator = a CONCEPT (a law; concepts compose and add); learning with concepts is also an imitation game, where to imitate = to align, and what is
   adjusted are the concepts; WHO TEACHES WHAT: practice (stream) → w̄ and Q and the alignment; training (few labels) → c and R, and the gauge (reference frame, scale of each frame parameter);
   a new record answered by alignment. TO BRING from OT Section 5 once the opening is agreed: the evidence and the self-consistent evidence F, the stationarity (Eq. 24), the fixed point (Eq. 25),
   the Gaussian solution, how the frames are removed, the information law, the equations that are integrated, prediction by alignment, the numerics; their SI (OT S18) as one section.

## Corrections I gave the user on the plan (to keep in mind when writing)
- The exponential is in the number of COMPONENTS N, not in the number of output channels: with 1000 channels the predictor's memory is B×(N+1000), linear in the channels (the same B inputs serve all
  channels), and 1000 sines of different periods need 1000 frequencies in the generator R: both are linear in the channels; the gain of the concepts is the factor B = 2^{ΣN} against a constant.
- Section 4's learner is not parameter-free: prior of the frames, noise variances, and the smoothness prior the footprints need on a finite stream.
- "Memory" is right for any representation by the ε-entropy of the class (Kolmogorov), not only because the field keeps its sources.
- Eq. 32 (the law of the response) needs the labelled samples for c and R; the unlabelled stream cannot teach them (it never sees the response).
- Results that stand, scripts, and the open items of the game (information on the generators; frames that change the background; smoothness prior; several frame parameters; the gauge fixing shown
  explicitly; accumulation of two concepts) are in the archived handover of 2026-11-27.

## State after the second pass (2026-11-27, later)
- Title: "Learning from first principles via self-consistent games of concepts". Section 1 says "a learning that builds on itself".
- Section 3: the requirement paragraph now uses MOORE'S LAW (moore1965, moore1975 verified: doubling every year, then every two years): the figure has a right-hand axis, the time at which a memory
  is reached from a gigabyte at one doubling every two years; the line buys 1.1 bits of complexity per doubling, about half a bit a year: with a predictor an exponential growth of the memory is a
  LINEAR growth of the complexity within reach. C_ν is not computed (user: not needed). Ceiling of the largest data set: not in the figure.
- Section 4 DRAFTED IN FULL from OT Section 5: opening (generator vs sources; Lie; concept; imitation = alignment); 4.1 the game (joint probability with record AND response; ONE evidence over the
  samples of practice and of training, Eq. G-evidence; the self-consistent evidence now written 𝓕 to free F for the response; the four stationarity equations, Eq. G-score, the second line summed
  over training only; the fixed point by the KL, Eq. G-fixed, and the gauge); 4.2 training and practice (practice → w̄, Q, the alignment; training → c, R and the gauge; "what is new decides the
  stage": a new response of known frames asks for training alone, a new transformation of the records asks for practice and then training; aligning gives the frame, the response is read from the
  law); 4.3 the solution (Gaussian case, match, J = K + G, footprints' equation; how the frames are removed; the samples of practice = the information law; the samples of training ~ number of
  unknowns of the law; THE MEMORY: θ only, grows as the number of concepts → with Moore, an exponential growth in time of the number of concepts, for tasks whose responses are laws); 4.4 the scheme
  (the equations that are integrated; the answer to a new record; the cost of the grid of frames with many frame parameters flagged as untested); 4.5 numerics (fixed point; samples of practice; the
  law against the predictor; training after practice).
- TEST OF BUILDING ON WHAT IS LEARNED (`make_accumulation_test.py` → accumulation_results.txt; in 4.5 "Building on what has been learned" and in the old SI S18): two components, two frames
  (shifts), ONE practice of 6000 records (footprints 0.9998, 0.9998), then three trainings with NO further practice: A rotation on frame 1 (n=32: law 0.067, predictor 0.088, floor 0.057);
  B a NEW response on the same frame, linear (generator of vanishing square): law 0.082/0.043/0.036/0.034/0.026/0.027 at n = 3/4/6/8/16/32, predictor 0.319/0.753/0.087/0.048/0.044/0.032, floor
  0.021; the class of the law (rotation vs linear) chosen right in 5 of 5 draws at every n, for A and B (criterion n ln(J/n) + k ln n, a stand-in for the evidence); C a response of BOTH frames,
  F = sin(ω1 s1 + ω2 s2 + φ): law 0.48/0.32/0.66/0.23/0.20/0.19/0.17 at n = 4/6/8/12/16/32/64, predictor 1.04/1.13/2.06/0.77/0.69/0.57/0.29, floor 0.14. The fit uses the least expected squared
  error over the posteriors (characteristic functions), not the full labelled evidence; occasional failed frequency searches at the smallest n.
- STILL UNTESTED in Section 4: learning the generators of the frames Q themselves (the shift is known in every test) and a general R (only frequencies and a class of two were learned); the gauge
  fixing by the responses shown explicitly; frames whose footprints overlap (the posterior then does not factorise) and the search of the posterior with several frame parameters; a response that
  needs a NEW transformation of the records (practice then training); frames that are not symmetries.

## State after the polishing of 2026-11-27 (third pass)
- FIGURE 1 REDESIGNED (`make_fig_memory.py`, fig_memory_results.txt), two panels. (a) the law WITH ITS CONSTANT on the simulations: B = c 2^{Σ(ε)N} with
  Σ(ε) = log2(L/2πℓ) + (1/2ν) log2(A σ_F²/ε) + (1/N) log2 V_N, V_N the volume of the unit N-ball, A = Γ(ν+N/2)(2ν)^ν / (ν Γ(ν) Γ(N/2)) (the tail of the Matérn spectrum); derivation: the predictor
  resolves the modes up to k_c, B/c = V_N (L k_c/2π)^N, error = variance beyond k_c = σ² A (k_c ℓ)^{-2ν}; c = the samples kept per mode resolved, MEASURED: c = 2.9 (log2 B = ΣN + 1.56, scatter
  0.51 bits = ×1.4; free slope 0.955: 0.99 for ν=3/2, 0.93 for ν=5/2; offset 2.3 bits at N=1, 1.2–1.6 at N=2–4). The old Σ = log2(L/ℓ) + (1/2ν)log2(σ²/ε) gave slopes 0.78: the constant is NOT a
  constant, it carries N (V_N, A) — now inside Σ. (b) THE COST OF ACCURACY on the tasks of practice, from the exponents of hestness2017 Table 1 (verified from the paper 2026-11-27: translation
  0.128, word LM 0.066, char LM 0.094, ImageNet top-1 0.309, speech 0.299): samples ×2^{1/α} to halve the error = 9 (images), 10 (speech), 225 (translation), 1600 (char LM), 36000 (word LM);
  right axis = 2/α years at one doubling every two years: 6.5, 6.7, 16, 21, 30. Assumption-free (no constant, no L/ℓ, no ν): this replaces absolute memories (GB…PB) and task markers at an N,
  which would need assumed Σ and would clash with practice. sharma2022 (α ≈ 4/d, in model size; verified claim) and bahri2024 (data exponent, controlled models) cited with "in controlled models".
- Section 3 text rewritten from the law onward accordingly (law with constant; collapse; "the law has been observed" paragraph; the price of the next step; Moore: one bit of complexity per
  doubling, half a bit a year; times to halve the error). SI: paragraph "The law with its constant" added to the old si:rate section.
- Section 4: (i) Eq. 8: sizes stated — k counts the transformations; s_k(t) one NUMBER per sample; (Q^k)_i^j M×M on the records, (R^k)_o^{o'} on the response channels; the same s_k in both ties
  record and response (the user thought Q, R dimension-free and s carrying the dimension: corrected in the reply). (ii) "A generator is the implementation of a concept". (iii) RESTRUCTURED:
  4.1 the game (joint probability, evidence, self-consistent evidence 𝓕, the fixed point by the KL); 4.2 "Practice, training, and the answer to a new record": PRACTICE (Eq. G-practice for w̄, Q;
  "the equations that are integrated"; any densities need a numerical integral over the context per frame, the Gaussian case is explicit: match, J_s, footprints in closed form; start; cost of the
  grid), TRAINING (Eq. G-training for c, R; posterior sharpened by the response; few unknowns; the gauge; what is new decides the stage), THE ANSWER (Eq. G-prediction; θ alone is kept; floor);
  4.3 numerics (practice returns the footprint; start; the law against the predictor; training after practice; building on what has been learned). (iv) ARCHIVED for the later analytic pass
  (archive/games_section4_2_to_4_4_2026-11-27.tex): the old 4.3 (how the frames are removed, the information law of the samples of practice, samples of training, the memory paragraph with the
  exponential-in-time statement) and the numerics paragraph on the information law.
- NOTE: with 4.3 archived the main text no longer states "memory grows as the number of concepts → exponential growth of concepts in time"; Section 3 ends on "the same growth of the memory would
  buy more" and 4.2 says θ alone is kept. To restore when the analysis returns.

## State after the fourth pass (2026-11-27): the SI closed, the law as a bound, Lie first
- NEW SI `games_of_concepts_si.tex`, a single narrative: S1 Information in the embedding space (the line element of a family, the shifted family, the three metrics, the invariance of the
  signal-to-noise ratios); S2 The predictor as a field (error and force → samples and clouds → the expansion to second order written out → the energy U → prior and most probable predictor Q → the
  field equation → the evidence → measuring the clouds → behaviour between the samples), in the notation y, P of the main text; S3 The law of the samples (the derivation by the modes resolved and
  the tail of the spectrum; the exponent on simulations with its table; the law on simulations: slope 0.955, offset 1.56 bits = a factor 2.9, scatter ×1.4, and slopes 0.78 without V_N and A; the
  published exponents and the cost of accuracy); S4 The self-consistent game of concepts (the bound 𝓕 ≤ L by concavity; the stationarity as a posterior average; the derivative of the exponential;
  the Gaussian case by Woodbury; one component on a ring; the true footprint as the fixed point with the cancellation step by step; the start = leading eigenvectors, edge (1+√(M/B))²; the tests:
  fixed point, iteration from the linear and random starts, the law against the predictor, training after practice, building on what has been learned).
  NOT carried from the old SI (they stay with the old text): linear embeddings and the number of coordinates, the Gaussian/non-Gaussian cases, vanishing background, harmonic sum, mutual
  information, the frame sections (S7–S10), the numerical implementation of the field solver and its tests (old S17), the linear limit in full (old S19), the information law and its test.
- Eq. 7: the constant c REMOVED from the equation and the text (user: a constant we do not give; B ≃ 2^{ΣN}); the figure's line is labelled B ∝ 2^{ΣN}; the factor 2.9 is stated only in the SI.
- NEW paragraph after Eq. 7: the law BINDS EVERY LEARNER THAT WORKS THROUGH A PREDICTOR: for a target known by its smoothness no function of B samples has an error below B^{-2ν/N}
  (yangbarron1999) and the field with the prior of the target reaches it → the samples of Eq. 7 are the fewest that the best predictor needs; a network needs as many or more; the memory likewise is
  at least the entropy of the class (kolmogorov1959): the law of the samples is a law of the memory, and a lower bound. CAVEAT kept in mind: the bound is for a target known ONLY by its smoothness
  (the class); a target with more structure can be learned faster — which is the point of Section 4.
- Section 4 opening REORDERED (user): first "the way of Lie" (a function as the orbit of one value under a transformation; the generator is the whole of the equation), then the frame, Eq. 8, Eq. 9.
- User's point 4 (tasks along an exponential; "AI doubles every 3 months"): NOT added as a panel. My answer: the order of the bars is by exponent, so an exponential across them is by
  construction; what can be shown soundly is the conversion of a pace of resources into a pace of complexity — any constant doubling time gives a LINEAR growth of complexity (Moore: half a bit a
  year), and an exponential growth of complexity would need resources growing as an exponential of an exponential. Option offered: a second pace (the doubling of training compute reported by OpenAI,
  to verify before citing; compute is not samples) as a second time axis.

## THE CODE FOR SECTION 4 (2026-11-27): `theory_figures/concepts_game.py` + `theory_figures/demo_concepts_game.py`
Readable Python (numpy/scipy), not optimised; every function names the equation of the main text it implements. Ring of M pixels, white background, Gaussian case; N components sharing K frame
parameters; frames exp(s_k Q^k) by matrix exponential on a grid of frames (any generators, commuting or not, symmetric or not); the prior of each s_k has UNIT VARIANCE (this fixes the scale of Q).
  1. generators: derivative (spectral, exact on the grid), transport (-vD), smoothing (νD²), gain (diag a), frame, frame_bank, grid_1d.
  2. simulate: the stream of Eq. 8 (persistence of frames and context; context "gaussian" or "present"; optional response F = [exp(s·R) c]_0 + η).
  3. practice: e_step (Eq. 15: match, J, posterior over the grid, context read, evidence), m_step_footprints (first of Eq. 14; general linear system, = Eq. 16 for symmetries), pca_start, practice.
  4. learning a generator, two BASELINES: (a) learn_generator_by_evidence: Q(θ) = Σ θ_p basis_p, θ climbed on the evidence (Nelder–Mead), footprints by practice; (b) learn_generator_from_increments:
     z(t+1) − z(t−1) ≈ δ(t) Q z(t), Q a stencil the same at every pixel, alternating least squares (the increment is taken ACROSS the middle record: with z(t+1) − z(t) the shared background
     returns minus the identity).
  5. training and the answer: orbit_features (first row of exp(s·R)), train_law (Eq. 17: c by posterior-weighted least squares, θ of R by the evidence of the responses), answer (Eq. 18).
DEMO RESULTS (demo_concepts_game_results.txt; M = 96, footprint width 4, Q = −3D): (1) practice, generator known: agreement 0.9918 (start) → 0.9990, evidence never decreasing; (2) generator by the
evidence in the family θ1(−D) + θ2 D²: θ = (3.078, 0.043) against (3, 0); (3) generator from the increments, energy 500, frame persistence 0.995: with a CONSTANT context the stencil is 0.84
antisymmetric and moves the true footprint by 1/2/4/6 px in agreement 0.999/0.998/0.992/0.985 with the true frame; with a context that changes as slowly as the frame it returns a symmetric,
identity-like stencil (the change of the context is a GAIN: one generator is not enough), and at energy 50 it fails (background in the regressor); (4) training and the answer (rotation law, ω = 1.2):
error 0.135 / 0.164 / 0.088 with n = 4 / 8 / 32, floor 0.076.
NOT in the code yet: several components with separate frames; the response depending on the context; the gradient form of the second of Eq. 14; any acceleration; 2-D images.

## PRIOR WORK ON LEARNING GENERATORS (verified 2026-11-27; one sentence added after Eq. 9, to be developed)
rao1999 (matrix-exponential generative model of images, Bayesian unsupervised learning of the Lie operators from infinitesimal transformations — the same idea as baseline (b)); miao2007 (several
generators); sohldickstein2010 (natural movies, several transformations, large inter-frame differences, diagonalised one-parameter groups); cohen2014 (commutative groups, irreducible representations,
full posterior over the transformation parameters). The exponential-of-generators model of the RECORDS is therefore prior art; to be stated plainly in the paper. What we add must be argued on: the
response's law on the same frame (training/practice), the evidence over context and frame, the law of the samples against the predictor. To check further: Culpepper & Olshausen (transport operators),
Dehmamy et al. (Lie algebra convolutional networks), LieGAN, SINDy.

## PLAN FOR THE NEXT SESSION (user, 2026-11-27)
1. The user goes through ALL the derivations of the new document formula by formula (main and SI) before any new numerics — "not the same mistake twice".
2. Then numerics, side by side with the paper, as a GROWING learning: a basic concept every learner needs (shift), then a more advanced one learned on top (my suggestion: on the ring, shift then
   dilation or gain — rotation does not exist in one dimension; then small 2-D images, shifts then rotation, where the generators do not commute and the grid of frames has three dimensions).
3. HOW TO LEARN Q FROM DATA: the open question. Facts to build on: (i) the data fix Q only on the orbit of the footprints, so Q needs a family or a prior (locality; smooth coefficient fields
   v(p), a(p), ν(p) of a first/second-order operator); (ii) baselines (a) and (b) above; (iii) the prior work above.
4. The user's idea of the generators of universal equations (NLS and its hierarchy) as concepts — my opinion as given in the reply: the point symmetries of NLS are our first-order generators; the
   higher flows of the hierarchy act nonlinearly on the field, but in the scattering variables each is a linear phase with dispersion λ^n; for our linear records the analogue is the commuting
   family of the powers of D (transport, smoothing, third-order dispersion, …), i.e. Q as a polynomial in D with coefficient fields — a natural basis to FIT by the evidence, to be tested, not assumed.

## PENDING IDEA (user, end of 2026-11-27): confront Fig. 1 with published data on a standard task (MNIST, Fashion-MNIST)
User's proposal: plot published error against model parameters over the years; they should follow or lie below the law. MY ANSWER (not yet acted on): the confrontation is right, that plot is
not the test. (i) The law is in the SAMPLES at a fixed class of learner; the history of a benchmark is a fixed number of samples with a changing class (convolutions, augmentation), and its
error fell many-fold at fixed samples — which does not test the law and is in fact the thesis of Section 4 (structure beyond smoothness beats the bound). (ii) Error against parameters across
architectures is not monotone. SOUND VERSIONS: (A) learning curves of ONE learner against the number of training samples on the standard task (published: hestness2017; kernels on MNIST and
CIFAR in spigler2020; or run by us with the field), with the test alpha = 2 nu / N, N measured independently from nearest-neighbour distances (pope2021): no free constant. (B) the same task
with and without a concept: the field, which knows only smoothness, as the reference curve; learners with a built-in symmetry (convolution = the shift known) below it; the gap read in samples
as 2^{log2(error ratio)/alpha}. (B) would be a figure for Section 4. Caveats: classification error is not the squared error of the law; irreducible error floors.

## INVARIANCE AND EQUIVARIANCE (user, end of 2026-11-27): a discussion for the end of Section 4 — NOT yet written
- The user dropped the idea of confronting Fig. 1 with benchmark histories (fixed samples; would need our own numerics): Fig. 1 stands as it is.
- The statement that can be made exactly: Eq. 8 says the response is an EQUIVARIANT function of the record, F(e^{d·Q} z) = e^{d·R} F(z), with R the representation of the same transformation on
  the response; R = 0 is INVARIANCE. The reading splits a record into an invariant part (the context read, averaged over the posterior of the frame) and an equivariant part (the frame read).
  In equivariant networks the group and its representations are chosen by design; here Q is learned in practice and R in training (to be checked against the literature on learned symmetries
  before any claim: Augerino, L-conv, LieGAN, meta-learned symmetries).
- CHECK `check_equivariance.py` → check_equivariance_results.txt (ring, energy 100, Q and footprint known, each record carried by a further frame d = 0.5): frame read moves by 0.478 ± 0.016
  (the unit-variance prior on the frame pulls it short of 0.5); context read unchanged to 0.06%; answer on both channels, |Y' − e^{dR}Y|/|Y| = 0.03 against 0.57 without the rotation. With R = 0
  the response of this version of the code is a constant (it follows the frame alone), so the invariant output is the context read.
- PRIOR WORK caveat: in what was read (abstracts and introductions only) rao1999, miao2007, sohldickstein2010 model the RECORDS only, without a response and without the two stages; cohen2014
  already has the full posterior over the transformation and states that the model gives "invariant-equivariant" representations. So the bridge between invariance and equivariance is NOT new
  as such; what may be ours is the response's own generator R learned from a few labels on a frame learned from the stream. The four papers must be read in full before the paragraph is written.
- The old linear-limit numerics (a game that discards the frame vs one that carries it) pointed the same way but were in the old frame; rerun before citing.

## COHEN & WELLING 2014 READ IN FULL (2026-11-27, arXiv:1402.4437) — the closest prior work on the record side
WHAT THEY DO: pairs of images (x, y) related by an unobserved transformation, y = W R(φ) Wᵀ x + ε (isotropic Gaussian noise); the group is a compact commutative subgroup of SO(D) (a torus):
R(φ) block-diagonal 2×2 rotations = exp(Σ φ_j A_j), A_j antisymmetric generators; a one-parameter subgroup has integer weights ω_j, R(ω_j s). They LEARN the representation: the orthogonal basis W
(by stochastic gradient on the MARGINAL LIKELIHOOD, the transformation integrated out in closed form) and the weights ω_j (from sub-pixel rotations). A conjugate prior (von Mises; generalised von
Mises for the subgroup) gives the FULL POSTERIOR over the transformation in closed form, feed-forward, multimodal. Invariant–equivariant representation stated explicitly: posterior precisions
κ_j = |W_jᵀx|²/σ² invariant (= square pooling), posterior means equivariant; "R(μ̂) aligns u and v" (the exact manifold distance). The DFT is the special case of cyclic translation. "Weyl's
principle": the elementary components are the irreducible representations of the symmetry group. Experiment: 250000 pairs of 16×16 random patches, rotations; test: rotated MNIST, 1-nearest
neighbour with the invariant representation / manifold distance. Labels enter only in that classifier.
WHAT THEY DO NOT DO: no model of a single record as context × footprint + background (x is the observed first image of the pair); no response with its own generator, no law of the response,
no training/practice; no generators beyond orthogonal commuting ones (no gain, no smoothing, no non-commuting); no sample law against a predictor; no building on concepts.
CORRECTION to the user's reading: the generator is NOT given — W and ω are learned, within the orthogonal commutative class; only rotations are in the experiment.
CONSEQUENCES FOR US: (1) cite as the closest prior work; the invariant/equivariant bridge and the evidence with a full posterior over the transformation are theirs. (2) BORROW: for commuting
symmetric generators the posterior over the frame is closed-form in the irreducible (Fourier-like) basis — no grid of frames; and learning the basis W by the marginal likelihood IS a method to
learn Q from data in that class. (3) Our one-shift-on-a-ring tests are, on the record side, inside their case (their DFT remark), apart from the latent footprint/context and the background.
(4) Their irreducible representations of a one-parameter compact group are 2×2 rotations of integer weight: exactly our rotation law for the response; the linear (nilpotent) law is outside
(non-compact). (5) Where our claim must rest: the response's representation R learned from a few labels on a frame learned from the stream; generators that are not symmetries; the latent
footprint/context with a background and its metric; the comparison with the predictor's law; building on concepts — each still to be shown beyond the simplest case.

## LAST EDITS OF 2026-11-27 (after reading Cohen & Welling with the user)
- Eq. 9 (the differential equation of the orbit) REMOVED (user: not needed for Eq. 8); the contrast now reads "Eq. 5 makes a function from a predictor and its sources, Eq. 8 from a generator and
  one value". Equation numbers after it shift by one: joint 9, evidence 10, 𝓕 11, fixed point 12, practice 13, match 14, footprints 15, training 16, answer 17 (the code's comments are renumbered).
- The prior work on learning generators is now cited at the opening of PRACTICE, not after Eq. 8: "Practice takes up the estimation of the generators of transformations from data, studied on
  sequences of images with the exponential form of the left of Eq. 8 [rao1999, miao2007, sohldickstein2010, cohen2014], for records that hold a latent context and a background, and for generators
  of any kind". The sentence attributes the FORM of the left of Eq. 8 to that work (it is theirs) and says what practice changes. NOTE: "generators of any kind" is what the equations cover;
  the tests so far are a shift, and a transport-plus-smoothing family in the demo.
- The user's position: the novelty is the SCHEME AS A WHOLE (practice on a stream for the generators of the records, training on a few labels for a new concept on the response, the answer by
  alignment); the invariance/equivariance bridge is lateral and is NOT to be developed unless it helps to defend novelty.
- CORRECTIONS I gave: (i) in our notation Cohen & Welling learn the Q side (generators on the records, from pairs), not the new concept on the response; (ii) the line did NOT stop ten years ago:
  "symmetry discovery" is active — Augerino (Benton et al. 2020), L-conv (Dehmamy et al., NeurIPS 2021, cites Rao–Ruderman, Sohl-Dickstein, Cohen–Welling as its precursors), LieGAN (ICML 2023;
  learns a Lie algebra basis from data, then uses it in an equivariant network for prediction — a two-stage pipeline close in spirit to practice-then-training), LieGG, LieAugmenter (2025).
  Seen in search results only; TO READ AND VERIFY before the related-work sentences are final, and before "the scheme as a whole is new" is written. What still looks ours against them: the
  response's own generator learned from a few labels, and the answer read by alignment with no predictor network.

## THE PRIOR WORK, READ (2026-11-27, last round) — statement now in the text after the practice equations (Eq. 13)
READ IN FULL: rao1999, sohldickstein2010, cohen2014, yang2023 (LieGAN). Through others' descriptions only: miao2007, benton2020 (Augerino), dehmamy2021 (L-conv; abstract and introduction read).
WHAT EACH COMPUTED:
- rao1999: pairs "before/after", I(x) = e^{xG} I(0) + n with WHITE GAUSSIAN NOISE n; first order ΔI = x G I(0) + n; MAP for the full matrix G and for x, alternating (x fast, G slow) — this is
  my increments baseline; 1-D translation (20 pixels) and 2-D rotation, random images. ALSO PROPOSES (Fig. 1a, not computed) a second network giving the reference image as features times a
  feature vector, I(0) = U r: i.e. footprints × context for the reference; and, in a footnote, several generators e^{Σ x_i G_i}.
- miao2007: several generators (as reported by sohldickstein2010 and cohen2014; full model in inference, linear approximation in learning).
- sohldickstein2010: pairs of consecutive frames of natural movies, x(t+1) = T(μ) x(t), squared reconstruction error; GENERAL generators (complex eigen-decomposition A = UΛU⁻¹), several,
  NON-COMMUTING (ordered product), NOT norm-preserving (intensity and contrast scaling are learned); point estimates of μ (EM with a MAP E-step); adaptive smoothing T(μ,σ) = U e^{μΛ} e^{½Λ²σ²} U⁻¹
  (a Gaussian average over the transformation: the blur along the orbit); μ rescaled to unit variance (the gauge we also use). Names as FUTURE work: transformations learned on a latent
  representation of the image instead of on pixels.
- cohen2014: pairs, commuting orthogonal (toroidal) groups, full posterior and marginal likelihood in closed form, W and integer weights learned; invariant/equivariant representation.
- yang2023 (LieGAN): LABELLED samples (x, y); generators L_i with g = exp(Σ w_i L_i) learned adversarially so that (ρ_X(g)x, ρ_Y(g)y) keep the data distribution; equivariance defined as
  ρ_Y(g) y = f(ρ_X(g) x); the representations ρ_X, ρ_Y are CHOSEN and fixed by the task; the generators then go into an equivariant network or augmentation of a predictor. No frame inferred
  per sample; no unlabelled stage. benton2020: extent of a symmetry within a given group, from the task loss. dehmamy2021: equivariant layer with a learnable Lie algebra basis.
CORRECTIONS to the user's reading: the earlier models are NOT noiseless (white noise on the second image of the pair); the classes are NOT all special (rao1999 a full matrix, sohldickstein2010
general non-commuting, non-orthogonal generators) — so "generators of any kind" is not our extension and was removed; a footprints × context reference is SKETCHED in rao1999 and named as
future work in sohldickstein2010, but computed in neither.
WHAT REMAINS OURS AGAINST ALL OF THEM (as far as read): (i) the pattern the generators act on is latent — footprints × context behind a background — and the evidence integrates context and frame
together, on single records of a stream; (ii) the response has its OWN generator R, learned from a few labels on the frame learned in practice (in LieGAN the action on the label is chosen);
(iii) the answer is read by alignment, with the posterior over the frame of the sample, and no predictor; (iv) the comparison with the predictor's law. Not yet shown beyond one shift with a
known generator.
TEXT: the sentence at the opening of Practice was replaced by a paragraph after Eq. 13 stating the above with the seven references; "generators of any kind" removed.

## THE LITERATURE PARAGRAPH AFTER Eq. 13, FINAL FORM OF 2026-11-27 (user: bring the field in as allies, positive, one method only)
"The estimation of generators from data has drawn a growing interest, from the study of visual invariance to the discovery of symmetries [all seven]. The closest to the practice of this section
are [sohldickstein2010] (several general generators from consecutive frames of natural movies) and [cohen2014] (commuting rotations, posterior and evidence in closed form). In both, the pattern
that the generators act on is an observed image. Eq. 13 builds on them: the pattern is the footprints times the context of the sample, a form proposed for the image in [rao1999], behind a
background, and the averages are over the context and the frame together."
Choices made: "closest to the practice of this section", NOT "state of the art" (we cannot certify a state of the art from four papers read; a 2025 line exists); "growing interest" (the works run
1999–2023); the one sentence of difference is kept; rao1999 is credited for the footprints × context form.

## ALL SEVEN CITED PAPERS ON GENERATORS NOW READ (2026-11-27, end of day)
Read in full: rao1999, miao2007, sohldickstein2010, cohen2014, dehmamy2021, yang2023. Abstract and introduction: benton2020 (and described by two of the others).
NEW FROM miao2007 (changes the picture): it is EM with the transformation as a hidden variable and a Gaussian posterior (mean AND covariance), in the model linearised in the transformation;
closed-form M-step; six generators at once. It also writes the content model I(0) = U r + n0 explicitly next to I(z) = exp(Σ z_i G_i) I(0) + n — the whole left of our Eq. 8 — and then sets it
aside (I(0) observed). So the closest earlier work to our practice is miao2007 (EM, posterior) and cohen2014 (closed-form posterior and evidence); sohldickstein2010 uses point estimates.
THE PARAGRAPH after Eq. 13 now names miao2007 and cohen2014 as the closest, and credits rao1999 and miao2007 for the footprints × context form.
dehmamy2021: an equivariant layer at first order in the Lie algebra with learnable generators; supervised or pair regression; no posterior. It derives a Noether current from equivariance and
suggests finding generators by a conserved current — relevant to the user's interest in conservation laws.
!! TO READ FIRST TOMORROW (seen in reference lists, NOT read, NOT cited): Frey & Jojic 1999, "Estimating mixture models of images and inferring spatial transformations using the EM algorithm"
(CVPR), and their "transformed component analysis" — as I recall, a latent image model (mixture / factor analysis) seen through a latent transformation taken from a fixed discrete set, plus noise,
learned by EM over the set of transformations. If so, it is our PRACTICE WITH THE GENERATOR KNOWN (latent footprints × context, posterior over a grid of frames), and the last sentence of the
paragraph ("the pattern is latent … averages over the context and the frame together") must credit it. Also seen and unread: van der Wilk et al. 2018 (invariances in Gaussian processes learned
by the marginal likelihood), Culpepper & Olshausen (transport operators), Memisevic & Hinton 2010, Cadieu & Olshausen 2012, Anselmi et al. 2019, Zhou et al. 2020, Desai et al. 2021, LieGG 2022,
LieAugmenter 2025.

## THE LITERATURE POINT CLOSED (2026-11-27, last): Frey & Jojic checked; fourteen references on generators cited
CHECKED: frey1999 (transformed component analysis, ICCV 1999) and jojic1999 (NIPS 12): images as components × amplitudes (factor analysis) seen through a transformation that is a DISCRETE HIDDEN
VARIABLE taken from a KNOWN set (translations, rotations), plus noise, learned by EM; they note that without the hidden transformation the components come out severely blurred. This IS our
practice with the generator known (latent footprints × context, posterior over a grid of frames) — abstracts and model equations read, not the full papers. Also checked by abstract:
culpepper2009 (a basis of generators from pairs of observations), vanderwilk2018 (invariances of a supervised task learned in a Gaussian process by the marginal likelihood). Listed from
papers read, not read themselves: zhou2020, desai2021, moskalev2022.
THE PARAGRAPH after Eq. 13 (final): interest from visual invariance [rao1999, miao2007, culpepper2009, sohldickstein2010, cohen2014] to the symmetries of a labelled task [vanderwilk2018,
benton2020, zhou2020, dehmamy2021, desai2021, moskalev2022, yang2023]; TWO LINES closest to our practice: (1) generators learned, pattern observed [miao2007 EM first order; cohen2014 closed
form]; (2) pattern latent, transformation hidden from a known set [frey1999, jojic1999], the form credited to [rao1999, miao2007]; "Eq. 13 takes the two together".
CONSEQUENCE FOR NOVELTY (to keep honest): neither half of practice is new on its own; what the text claims is their combination (latent pattern AND learned generators in one evidence), which I
have not seen in what I read but cannot certify absent. The claim that is clearly ours remains the scheme: the response's own generator from a few labels, the answer by alignment, and the
comparison with the predictor's law.
STILL UNREAD (not cited): Memisevic & Hinton 2010, Cadieu & Olshausen 2012, Anselmi et al. 2019, LieAugmenter 2025, Kannan–Jojic–Frey 2002 (fast transformation-invariant factor analysis, FFT
for shifts — useful for the code).

## THE LITERATURE SENTENCE, FINAL (user, 2026-11-27): ONE positive sentence after Eq. 13, no defence
"Eq. 13 brings together two long-standing lines of work on images, the latent image seen through a hidden transformation [frey1999, jojic1999] and the estimation of the generators of
transformations [miao2007, cohen2014], which have each contributed to a large interest in visual invariance and in the discovery of symmetries [the other ten]."
User's rule recorded: the number of lines given to a point is the importance given to it; one equation among many gets one sentence; prior work is brought in as what we combine, not as
something to defend against. The longer account of who did what stays in this handover and in the bib comments, not in the paper.

## THE SCHEME AS THE USER NOW STATES IT (2026-11-28) — the text does NOT yet say this; to be made consistent when going equation by equation
- Q = PAST KNOWLEDGE, known. K (written R in the text) = the NEW concept to learn. Two steps. STEP 1: apply the known Q to the records and learn to align them (the footprints; the posterior
  of each record over its frame; its context read). STEP 2: on the labelled samples, with the known transformations removed, learn the new concept K from the OUTPUTS.
- Consequences for the text: Eq. 13 keeps only the footprint equation (no generator learned from records); the generator equation stays in training, for K; the Q come from the start or from an
  earlier training; the literature on learning generators from records is then NOT what step 1 does (user: out of scope; at most "formally similar" for Frey & Jojic, whose transformed component
  analysis IS step 1 with known transformations); the frame for the whole scheme is TRANSFER learning (references to find and verify). The one-sentence citation after Eq. 13 must be redone.
  The user also wants the two names reconsidered (people expect "training" first).
- USER'S QUESTION: can K and its frame values be inferred directly from the right of Eq. 8? MY ANSWER: (a) if the parameter of K is free for each sample, from the outputs alone only when the
  response has two or more channels (the orbit is a curve: its shape gives K up to scale, the position of a sample on it gives its value) or the labelled samples are ordered in time; with one
  channel, no; and in either case a NEW record could not be answered, since nothing in it would say where on the orbit it is. (b) So the parameter of K must be something step 1 READS from the
  record: the context (the user's first example, "s = s(x)": F = [exp(x K) c]) or the frames of the known Q (Eq. 8 as written), or a combination σ = A x̃ + B s learned with K. Step 2 is then a
  regression of an orbit on quantities already read: K, c, and which read quantity drives it.
- CHECK `check_new_concept_on_context.py` → check_new_concept_on_context_results.txt: shift known, practice gives the footprint (0.9990) and the context read (correlation 0.9895 with the true
  one; its SIGN is a gauge of the stream, fixed by the labels); response F = [exp(x K) c]_0 with K a rotation (ω = 2), nothing depending on the shift; error of the answer 0.149 / 0.121 / 0.142 /
  0.095 / 0.101 with n = 4 / 6 / 8 / 16 / 32 labels; floor 0.101 (the uncertainty of the context read).
- PROPOSED FORM of the right of Eq. 8 (not yet in the text): F_o = (exp(σ_k K^k))_o^{o'} c_{o'} + η, σ_k = A_k^a x̃_a + B_k^l s_l; the present Eq. 8 (σ = s, amplitude x̃) is a special case.
- For a learned K to serve as a known Q in a later task, the response of one task must become part of the record of the next — stated only as a remark, untested.

## THE USER'S CLARIFICATION (2026-11-28) AND ITS CHECK: K with its OWN frame, learned from the labelled pairs (input z, output F)
- The user: K is the new generator; the labelled set gives, for each sample, the input z_i and the output F_o; the unknowns are K and the frame s of K for each sample (not given).
- MY ANSWER: yes. With the input aligned by step 1 (its context read), the pair problem is F = exp(s K) c x + η with s hidden: the evidence of the outputs with s integrated under its prior
  (unit variance: fixes the scale of K; the sign of s is a gauge) is maximised over K and c. This is the PAIR PROBLEM of rao1999 / miao2007 / sohldickstein2010 / cohen2014 (a generator from
  pairs with a hidden transformation value) — so those papers are the METHOD of step 2 and are cited there, not at step 1.
- CHECK `check_new_generator_from_pairs.py` → check_new_generator_from_pairs_results.txt (K = [[0.2, −1.2], [1.2, 0.2]], a spiral; context read with error 0.14; η = 0.05; 12 random starts):
  TWO output channels: eigenvalues found 0.23 ± 1.16i (n = 16 pairs), 0.19 ± 1.22i (n = 64), true 0.2 ± 1.2i; frame read vs true, correlation 0.996 / 0.999 (median of 5 draws; one draw at
  n = 64 stopped at 0.667: a wrong maximum of the search). ONE channel: 0.16 ± 1.10i then 0.16 ± 0.88i, frame correlation 0.89 / 0.67 (lowest 0.23): only the prior on the frame holds the
  problem, and not reliably — a response of one channel needs the frame tied to something read from the record.
- STILL TRUE: to answer a NEW record its frame of K must come from somewhere: read from the record (then K must also act on the records, or its parameter be the context or a known frame), or
  given with the question ("apply K by this much").

## EDITS OF 2026-11-28: the generators on the records are KNOWN; the two citations placed
- 4.1: "The generators on the records, the Q^k, are known: they are the concepts already acquired, given at the start or learned before. The unknowns are θ = (w̄, c, R^k)."
- 4.2 PRACTICE: Eq. 13 is now the footprint equation ALONE; all sentences in which practice learns generators are gone (the gradient step, "directions of their orbit", "w̄ and the Q^k");
  the citation there is one line: "With the generators known, Eq. 13 is formally the transformed component analysis of [frey1999, jojic1999]; here it is used to practise the alignment that
  training then needs."
- 4.2 TRAINING: after Eq. 16: "To learn the new generators we extend the approach developed in [rao1999, miao2007] to estimate the generators of transformations from pairs of images, to a pair
  made of an aligned input and a response whose reference is unknown and learned with the generators."
- "What is new decides the stage": "A new generator enters through training, and once learned it is kept with the known ones."
- SI S4: the derivative of the exponential now serves the second of the training equations.
- Only FOUR of the fourteen generator references are cited now (frey1999, jojic1999, rao1999, miao2007); the other ten stay in references.bib, uncited, with their notes.
- NAMING: the user calls the new generator K; the text writes it R^k, because K^{ab} is the metric of the context in Section 2. Kept as R; told the user.
- NOT YET DONE (for the user's pass equation by equation): the right side of Eq. 8 still shares the frame s_k of the record and has the context as amplitude; in the user's scheme the new
  generator has its own frame, unknown for each labelled sample and learned with it (checked: check_new_generator_from_pairs.py, two output channels needed). Where the frame of the new
  generator comes from for a NEW record is still to be written (read from the record, or given with the question).
- The code keeps its two tools for learning a generator from records, now marked as outside the scheme of 4.2.

## Next steps (proposed)
1. The user's decisions on the title and on the figure (ceiling, time axis). 2. Bring OT Section 5 into the new Section 4. 3. The new SI: one section per main section, single narrative, with y and
P in the predictor section. 4. Then the open items of the game, the code, the tests; abstract last. 5. When the new document has taken everything, the OT leaves the working set.
