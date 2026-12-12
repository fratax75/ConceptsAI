# Handover — "Foundation-model learning from first principles" (new direction; last updated 2026-11-26)

DATE NOTE: the entries and the package stamped "2026-11-27" were written on 2026-11-26; the stamp was a day ahead by my error.

Previous handovers (the full record of everything before the turn to concepts) are in `archive/handover_summary_until_2026-11-27.md` and `archive/handover_summary_log_until_2026-11-24.md`.
This file holds only the new direction and its plan.

## THE CORRECTION OF 2026-11-26 (resolved in the text the same day) — READ FIRST
WHAT WAS WRONG: the averaged "solution" of the old 5.3 (footprint blurred by the error of the frame; nonlocal NLS / Snyder–Mitchell as the equation of the fixed point; self-consistency E Δ κ² = 1;
threshold E_c = [max Δκ²]⁻¹ with bounds e and 3e; thresholds for gain and smoothing; the quantity 𝒟) rested on dropping the term in the score of the sample's own background as "higher order".
It is the same order: the background displaces the centre of each sample's posterior over the frame, and ⟨ε Q ẽ⟩ = −xΔ Q²w̄ cancels the +ΔQ²w̄ of the signal part. The TRUE footprint is the fixed
point (maximum likelihood, well-specified model). Check: `make_fixed_point_check.py` (one exact step at the truth, T = 40000): signal part alone width 4.11/4.24/4.40, energy 0.93/0.84/0.72 of E;
full step width 4.01/4.00/4.01, agreement 0.99997/0.99997/0.99994 at E = 50/20/10; background part overlaps (w* − signal part) at 0.98–0.998.
ALL OF THAT IS REMOVED from the main text and the SI (old text in archive/section5_step3_to_end_2026-11-26.tex, archive/si_profile_section_2026-11-26.tex, and the earlier dated archives).
Scripts no longer cited: make_general_operator_check.py, make_threshold_general.py (they compute the signal part's algebra; kept in the package, not in the paper).

WHAT REPLACES IT (in the paper now):
- Section 5.2 Step 3 "the fixed point": (1/B) L → ⟨ln p_{w̄,Q}(z)⟩_{p*} = −H(p*) − KL(p* ‖ p_{w̄,Q}) (Eq. G-fixed): the game minimises the divergence of the stream from the model; exact at every
  order, three frame types, any background; solution = the true footprints and generators up to the gauge; misspecified class → the closest member, the evidence compares classes.
- Section 5.3 "The solution": the Gaussian background (Woodbury, the match u(s), J_s, the posterior, the profile equation = M-step, Eq. G-loglik, G-profile); "How the frames are removed" (signal part
  blurred, background part restores it; +Δ∂²w̄* and −Δ∂²w̄* at second order; align-and-average blurs, the game does not); "The samples" = THE INFORMATION LAW: 𝓘 = complete − missing
  (orchard1972, louis1982; Eq. G-information); on a Fourier mode k without signal 𝓘_k = ⟨|⟨x̂(s)e^{−iks}⟩_t|²⟩/σ², ρ_k = σ²𝓘_k/⟨x̃²⟩ (Eq. G-transfer); leading order ρ_k ≃ 1 − 1/E − k²/I, I = ⟨x̃²⟩|∂w̄|²/σ²
  (Eq. G-rho): the error of the frame = the RESOLUTION of the footprints; THE LAW B ≃ M_w/(ε_w E ρ(E)) (Eq. G-law): linear in the size of the footprint, inverse in its energy, no N; a crossover,
  not a threshold; rate of the iteration 1 − ρ_k per step; fine modes without information fit the background on a finite stream → the footprints need a smoothness prior fixed by the evidence (TO DO).
- Section 5.4 scheme (EM, dempster1977; start from the linear problem), a new sample (the height of the evidence at the best frame = how well the record aligns), what is learned.
- Section 5.5 numerics: the fixed point; the samples; the concept against the examples.
- TEST `make_information_law_test.py` → information_law_results.txt (ring, a = 4, iid context, 60 iterations from the truth, 4 streams): own modes (39) relative error measured / identity /
  complete: E=50: 8.5e-5 / 7.0e-5 / 6.5e-5 (ratio to complete 1.30); 20: 1.8e-4 / 2.0e-4 / 1.6e-4 (1.09); 10: 3.8e-4 / 4.5e-4 / 3.3e-4 (1.16); 5: 1.1e-3 / 1.2e-3 / 6.5e-4 (1.67);
  2: 5.2e-3 / 5.3e-3 / 1.6e-3 (3.17). 1/B: E=20: 2.6e-3 (750), 7.8e-4 (3000), 1.8e-4 (12000), 4.4e-5 (48000). ρ_k at k = 0.25/0.5/1/2: E=50: 0.95/0.87/0.68/0.36; 10: 0.79/0.60/0.27/0.04;
  2: 0.44/0.20/0.03/0.00. Modes without signal: measured variance / asymptotic = 1.02 (50), 1.13 (20), 1.00 (10). With 𝓘_k at the FITTED footprint the ratio is 2.2 (B=750) → 0.93 (48000):
  on short streams the fitted footprint carries the stream's background on its fine modes (overfit) → the prior.
- The earlier "no fixed point at E = 5" was the slow convergence of the fine modes (rate 1 − ρ_k) to values set by the background, lowering the agreement over all 200 records; on its own modes
  the footprint is learned at E = 5 and at E = 2.
- SI S18 rewritten as "The self-consistent game: derivations and tests" (equation of the footprint; the cancellation at second order step by step; the information; the four tests with tables;
  the concept test; the transport in its own coordinate). Abstract, Section 1 plan and Section 5 opening no longer mention a threshold or the NLS.
OPEN after this correction: (1) the information on the GENERATORS and the closed form for frames that change the background; (2) the smoothness prior on the footprints (evidence); (3) the low-energy
regime (invariants; multi-reference alignment scaling, to verify); (4) user's revision 3 is absorbed (Step 3 is one narrative ending on Eq. G-fixed); (5) Sections 2–3 "solitons as learning
particles" — the solitary-wave reading is GONE with the blur equation; do not reintroduce without a derivation.

## Build and checks (unchanged)
`pdflatex theory_physicist; bibtex theory_physicist; pdflatex supplementary_information; bibtex supplementary_information;` then two more `pdflatex` of each. After every edit: no undefined references,
no overfull boxes, no forward references in the main text (figures excepted), every SI citation also cited in the main text, the SI sections cited in the order S1, S2, …. Every number from a script
in `theory_figures/`; every reference verified before citing (bib `comment` field with the date).

## Writing rules (unchanged)
One new concept per sentence; no symbol beyond those defined; introduce a quantity by what it is made of; show expansions and steps in equations rather than instructions in prose; general first,
special cases after; theory first, numerics after; define every quantity at first use; no forward references; derivations in the SI, results in the main text.
Notation: records z_i(t); context x̃_a(t); reference footprints w̄ (M×N); frames e^{s_k Q^k}; true frames e^{s_{t,k} Q^{*k}}; background e with Fisher metric h and score ς; ᵀ = Euclidean adjoint
(formal adjoint for operators), † = adjoint in the metric h, Q† = h⁻¹Qᵀh; error of the frame parameter ε with covariance Δ; the operator E = e^{−s·Q} e^{s_t·Q*}; response F_o(t), field F̂_o.

## The new direction (agreed 2026-11-27)
1. LEARNING BY EXAMPLES vs LEARNING BY CONCEPTS. Section 4's law (B ≈ 2^{ΣN}) is the ε-entropy of the class of smooth functions of N components [kolmogorov1959, yangbarron1999]: interpolating examples
   ("learning on fixed points") is bound by it whatever is engineered. A response produced by a law, a CONCEPT = a generator Q, is described by the law's few parameters: its entropy grows with
   them, not with the volume of the context. The axis is examples vs laws (not labels vs games): fitting a generator with labels is efficient too.
2. CONCEPTS = GENERATORS. A generator is a differential law producing a whole orbit from one footprint; concepts compose, e^{sQ} e^{s'Q'}, and pile up; higher-order operators = more elaborate
   functionalities. "It sounds right / it resonates" = the peak of the matched filter, the height of the evidence of the best alignment above the background.
3. PREDICTION BY ALIGNMENT. Store the concept Q; read a sample by the frame parameter s that aligns it (the posterior p(s|z) of the self-consistent game); the answer is s(x̃), or a matrix element of
   e^{s·Q}. Labels only to define or refine Q; afterwards not stored. The precision of reading the frame of a record is Δ = 1/I; the error of the frame is the resolution of the footprints (no threshold: a crossover in the energy). Caveats to keep: exponentially many
   orbits need resolution in s (capped per record; chaotic generators need precision exponential in the horizon); misspecification returns the law (the evidence says whether the world is lawful).
4. THE SELF-CONSISTENT GAME (Section 5) learns the concepts from an unlabelled stream by temporal continuity: the self-consistent evidence F = the variational free energy (Helmholtz machine,
   free-energy principle, predictive coding, temporal-continuity invariance learning — cited in Section 5's opening). The background cannot learn; what persists is learned.

## The setup of the whole problem — FIRST TRIAL (2026-11-26, drafted in Section 5, tested once)
- WHAT IS INTEGRATED: Eq. G-score (the two stationarity equations with the posterior inside), by EM on F: E-step = posterior over a grid of frames from the match (Eq. G-loglik); M-step = the
  footprints in closed form (Eq. G-profile) and the generators by ascent along the right-hand equation of G-score. Eq. G-fixed is NOT integrated: it says where the iteration ends. Stated in 5.4
  ("The equations that are integrated"). The explicit generator update for a general Q is still only a gradient statement (no closed form) — to write and test.
- THE SETUP (opening of Section 5): many records without response + a few with; the stream teaches the concepts and alignment; the few responses teach the law of the response; a new record is
  answered by aligning it and reading the response where it is aligned; ONE quantity, the evidence of all the data.
- NEW 5.5 "Prediction by alignment": the response as a law, F_o = (e^{s·R})_o^{o'} c_{o'}^a x̃_a + η (Eq. G-response): c = footprints of the context on the response, R^k = generators of the frames on
  the response (small matrices, possibly with unobserved channels; a constant context component for responses of the frame alone). Class = solutions of linear equations in the frame parameters:
  nilpotent R → F = c1 + s c2 (the response IS the frame); rotation → sine; dilation → exponential. Record + response = one record with footprints (w̄, c) and generators (Q, R). ONE EVIDENCE
  (Eq. G-joint-evidence): L = Σ_without ln p(z) + Σ_with ln p(z, F); the error of the response is the log of p_η INSIDE the evidence (the user's "single minimisation"). Samples without response →
  information on (w̄, Q); samples with → all the information on (c, R) (few numbers → few samples), reduce the missing information of their records, and FIX THE GAUGE (reference frame and scale of
  each frame parameter): "the responses name the points of the orbit". Prediction (Eq. G-prediction): F̂ = ∫ ds p(s|z) e^{s·R} c x̂(s); floor = the posterior's spread carried by the law. Outside
  the class → the field of Section 4 on the latent read; the evidence chooses.
- TEST `make_alignment_pipeline_test.py` [gaussian] → alignment_pipeline_results(.txt / _gaussian.txt): ring, E = 100, |x| ≈ 1, shift known; F = rotation read on one axis, period 16 px, η = 0.05;
  footprint from 6000 unlabelled records (agreement 0.9996); n labelled samples: error of the law 0.135 (n=4), 0.100 (8), 0.066 (32); the examples (GP on the frame read) 0.41, 0.14, 0.085, and 0.070
  at 128; floor 0.061. With one frame parameter the two are close beyond a dozen samples. Gaussian context, E = 50: floor 0.39 (a third of the records have a posterior wider than 2 px): a record
  that carries little of the component says little of its frame.
- OPEN in this setup: (a) the generators R and Q learned together and with several frame parameters (where the gain over examples should grow); (b) the gauge fixing demonstrated explicitly (in the
  test the reference happened to be centred); (c) responses that depend on the context nonlinearly (outside the class); (d) whether the context itself should be a frame parameter (a gain
  generator), which would make every latent a group parameter.

## Results in hand (scripts in theory_figures/, each with its results file)
- Fig. 2 (the law of the examples, the universal line, the ceiling): make_complexity_curves.py, make_complexity_collapse.py, make_fig_scaling.py.
- The fixed point of the game: make_fixed_point_check.py. The iteration from the linear start and from a random profile: make_profile_equation_test.py. The information law: make_information_law_test.py.
- The concept against the examples: make_concept_test.py (generators 10/15/15/30 samples vs field 20/80/640/1280 for N = 1..4 at error 1e-2; misspecified: generators stop at 0.68).
- The transport in its own coordinate (symbolic): make_general_generator_check.py.
- The linear problem with the frames fixed (thresholds in M/B, floor, Kalman, the three rungs of frames learned by the evidence, the lag filter): SI S19 and its scripts.
- Not cited any more (signal-part algebra of the withdrawn blur solution): make_general_operator_check.py, make_threshold_general.py.

## State of the paper (2026-11-26, after the correction)
- Abstract: last sentences corrected (the game returns the true footprints and generators; samples linear in the size of what is learned, inverse in its energy); still flagged for a full rewrite.
- Section 1: plan paragraph: generators = concepts; learning by examples (the exponential law); learning by concepts (the self-consistent game; samples linear in the size of what is learned).
- Section 2: what persists is what can be learned, the background what cannot. Section 3: the generator Q = −½(vD+Dv) + a + DνD, the two adjoints, the split A + S = the classification,
  transport = shift in its own coordinate, a generator is a law = a CONCEPT.
- Section 4 "Learning by examples, and its exponential limit": the field, the law, Fig. 2, the positive conclusion (entropy of the class; kolmogorov1959, yangbarron1999).
- Section 5 "Learning by concepts: the self-consistent game": opening (temporal continuity; the neuroscience position; the name; the setup as a first trial); 5.1 the stream; 5.2 the
  self-consistent game (Steps 1-3, ending on the fixed point Eq. G-fixed); 5.3 the solution (Gaussian background; how the frames are removed; the samples: the information law); 5.4 the scheme
  (the equations that are integrated) and a new sample; 5.5 prediction by alignment; 5.6 numerics (fixed point; samples; concept vs examples; the pipeline). Main text 21 pages.
- SI: S1–S17 as before; S18 the self-consistent game: derivations and tests; S19 iteration zero: the linear limit.

## PLAN (in order)
1. User reads the corrected Section 5 and polishes.
2. LEARNING Q: the information on the generators (the same identity), the closed form for frames that change the background, and how the generators are fitted (from the stream; from labelled
   examples; the class issue; misspecification and the evidence as judge) — this gives the full scaling law of learning by concepts.
3. The smoothness prior on the footprints (the footprints as a field, constants by the evidence) for the fine modes on a finite stream.
4. PREDICTION BY ALIGNMENT as completion of a partial record on its orbit (posterior p(s|z_in), then the output rows of e^{s·Q} w̄); how concepts compose; a test.
5. Then revise Sections 1–4 on the new line (Section 4 only the law of the examples and the positive conclusion).
6. A basic code of the self-consistent game of concepts, and tests.
7. Final: abstract, introduction, discussion (the variational free energy; a testable prediction for perception: the information on a structure seen through a transformation falls on scales finer
   than the error of the frame).

## References to verify before citing (pending)
Lake–Salakhutdinov–Tenenbaum (concepts as programs, one-shot learning); SINDy (Brunton, Proctor, Kutz); Peter–Weyl / group representations; multi-reference alignment sample complexity (Bandeira, Perry et al.);
"Einstein from noise" (bias of align-and-average; Henderson; Shatsky et al.); posteriors on groups (wrapped / von Mises; INLA).
