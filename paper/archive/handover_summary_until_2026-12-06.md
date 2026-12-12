# Handover — "Learning from first principles via self-consistent games of concepts" (updated 2026-11-30)

FILES: `games_of_concepts.tex` (main, 13 pages), `games_of_concepts_si.tex` (SI, 12 pages, five sections cited in order), `references.bib`, `fig_memory.pdf`, `theory_figures/` (scripts,
each with a docstring and a results file), `archive/` (dated; the old text is in `archive/old_text_2026-11-27/`; the handover up to 2026-11-28, with the full record of every reading and check,
is `archive/handover_summary_until_2026-11-30.md`).
BUILD: `pdflatex` main, `pdflatex` SI, `bibtex` each, two more `pdflatex` of each. CHECKS after every edit: no undefined references, no overfull boxes, no forward references in the main text
(figures excepted), every SI citation also in the main text, SI sections cited in the order S1, S2, ….

## STATUS AND WORK TO DO (saved 2026-12-02) — read this first

STATE: manuscript main 20 pages, SI 15 pages (as of 2026-12-01, last entry: Chetrite & Touchette). The working package is `paper_handover_2026-12-01.zip`; restore it into a
folder `build/` and rebuild with pdflatex/bibtex as below.

NOW: THE EQUATION CHECK (user, 2026-12-02). A new document, `equation_check.md`, goes through the equations section by section. RULE: no change to the manuscript from it; each
section = the equations as they stand, the question, the check (derivation or script), the verdict, a proposed change awaiting the user's decision.
  §1 Eqs. 19–21 — OPENED 2026-12-02. User's question: the two factors of Eq. 19 are probabilities and commute, Eq. 21 does not, so Eq. 21 must be wrong (source suspected in
     Eq. 20). My answer, with `check_order_of_operators.py`: as FUNCTIONS of the new frame the factors commute and Eq. 21 respects it; as OPERATORS on π_t they do not, and Eq. 19
     fixes the order (step, then the record at the new frame); the other order is another model (record read at the frame before the step), confirmed by brute force over all
     7^5 paths (Eq. 21: 1.7e-15; other order: off by 13.5; other order vs the other model: 3.2e-15). They commute only if D = 0 or ℓ does not depend on the frame. All papers read
     use the same order. VERDICT: consistent, no change of the model. DECIDED 2026-12-02: option 2 adopted — the sentence after Eq. 21 now says
     which order Eq. 19 fixes, what the other order would mean, and when they commute; option 1 (kernel after Eq. 19) not adopted. §1 CLOSED.
  §2 Derivation of β_t (SI S5, line 308) — OPENED 2026-12-02. Eleven steps written out (definition, β_T = 1; sum over the next frame; product rule; the two statements of
     the model; the boxed recursion β_t(s_t) = ∫ds_{t+1} p_ξ(s_{t+1} − s_t) e^{ℓ(z_{t+1}, s_{t+1})} β_{t+1}(s_{t+1}); record first; step back = ⟨e^{+ξ·p}⟩; adjoint T†_{t+1};
     symmetric form S; limit; posterior π_t β_t). `check_backward_factor.py`: recursion vs all paths 9e-16 (symmetric step), 5e-16 (drift, with the adjoint), 0.72 with K not
     transposed; posterior 6e-15; held record β_t vs e^{−ℓ/2}ψ_0 1.8e-8. VERDICT: correct; implicit points — the step back is the adjoint (equal to e^{Dpp} only for a symmetric
     step; the remark after Eq. 20 holds forwards only), "the adjoint of T" is of T_{t+1}, the limit needs a gap. DECIDED 2026-12-02: SI sentence replaced by the derivation, with WHY THE ADJOINT
     (kernel with arguments exchanged; ⟨β_t|π_t⟩ the same at every sample = the evidence; checked to 15 digits). §2 CLOSED.
  §3 Eqs. 25–26 and the kernel of S — OPENED 2026-12-02. Kernel S(s', s) = e^{ℓ(s')/2} p_ξ(s'−s) e^{ℓ(s)/2} (with the Fourier form of p_ξ), symmetric, positive →
     ψ_0 > 0, λ_0 simple. Eq. 25 derived (ratio; numerator/denominator by the model; π_t cancels — general form exact for any records; held record → Eq. 25; normalisation;
     stationarity). Eq. 26 derived (C1–C4 Hellmann–Feynman; C5 the same from the Fisher identity, so the posterior is the TWO-SIDED one; C6 not valid for unknowns of the step).
     `check_driven_and_derivative.py`: all to 1e-12 or better; Eq. 26 2.40078302 = 2.40078302; one-sided posterior gives 2.130 (wrong); ∂λ_0/∂D = −0.0365 ≠ 0.
     ERROR FOUND IN THE SI: the drift of the walk given the records is 2D∇ln β_t EXACTLY (Stein's identity, Gaussian step of any size) = 2D∇ln(e^{−ℓ/2}ψ_0) for a held record,
     NOT 2D∇ln ψ_0 (off by D∇ℓ at every step size; equal only when one sample changes the probability by little). PROPOSED: (1) SI: the kernel + the corrected drift;
     (2) SI: Eq. 26 derivation in steps + the Fisher route; (3) main text after Eq. 26: "the posterior given all the records". DECIDED 2026-12-02: 1, 2 (Hellmann–Feynman route
     only) and 3 done; SI now 16 pages. §3 CLOSED.
     TERMINOLOGY (2026-12-02): "kernel" → "integral kernel" everywhere (defined in the main text at Eq. 25); SI: the step's integral kernel is the Green function of the
     diffusion equation over one sample.
  §4 A record that is held — 2026-12-02. Notes: "held" is about the data (the same record, background included), not the frame; ψ_0² = the alignment of that record by a
     learner whose frame may move; it does NOT narrow with T (harmonic limit: var = √(D/2κ); D = 0 would give 1/(Tκ)); extracting z̄ with Q known: error = background through
     e^{−sQ} + frame spread; a held record does not lower the floor (same background); the frame needs a reference (p̄ or a convention). `check_held_record_width.py` confirms.
     MAIN TEXT: one sentence added after "as for a record that does not change from t = 1 to t = T". §4 CLOSED.
  §5 Eq. 27 and the invariants — 2026-12-02. DONE in the main text: S named "the symmetric operator of the evidence" after Eq. 23 (NOT "step operator", which collides with
     "the step"); the opening of Eq. 27 rewritten (the same held record seen in another frame; M with [M, Dpp] = 0 = the isometries of the step: shifts, and rotations when the
     step is isotropic between two coordinates; a is the amount of the transformation, not a sample; dilations/shears move the eigenvalues unless D is changed with them).
     NOTES (equation check): why only isometries (point maps commuting with Dpp = Killing fields of D^{-1}); invariance = unitary similarity; along the stream ln p = λ_0 t + c,
     settling with the gap; a MOVING record costs exactly v²/4D per sample (Gaussian step); records that change → Lyapunov exponent; λ_0 convex in γ, decreasing in D;
     strong record λ_0 ≈ γz_max − √(Dγ|z''|/2); weak record: 1 parameter (γZ)²/4D, 2 parameters exp(−4πD/γZ_2), 3 parameters a threshold — the shallow-well bound states,
     the same sequence as the tracking literature. `check_invariants.py` confirms all. PROPOSALS awaiting decision: (1) a sentence on the moving record after Eq. 27;
     (2) a sentence on the shallow-well sequence at the record as the potential (reference: Simon 1976, to verify).
     DONE 2026-12-03: new Eq. 27 (eq:G-point) M = v_k(s) p_k, the point map s → s_a; "only shifts M = p_k and rotations M = s_k p_l − s_l p_k: N and N(N−1)/2, and no
     others"; the first paragraph of 5(c) (unitary e^{aM}, spectrum independent of a, eigenfunctions carried, one invariant per structure) in the main text. EQUATION NUMBERS
     SHIFT BY ONE FROM 28: Lax 28, record as potential 29, law 30, χ 31, χ-variance 32, sample with response 33, soliton 34. Proposals (1) and (2) still open. §5 CLOSED.
  §6 The wavefunction — 2026-12-03, NOTE ONLY, no change in the text. Answer: yes, the amplitudes obey the Schrödinger equation in imaginary time, ∂_τπ = D∇²π + ℓπ
     (samples = time, ħ=1, D=1/2m, V=−ℓ; β backwards); ψ0 is its stationary ground state, E0 = −λ0; Born rule ψ0² exact for the eigenfunction of S, the differential
     equation only in the limit of small samples. Changing records: wavefunction = pair (π,β), continuity ∂p = −∇·J, J = D(π∇β−β∇π)/Z = pv − D∇p, Euclidean Madelung
     (σ = ½ ln β/π; Nelson current + osmotic velocity = drift 2D∇lnβ). New: λ0 = ⟨ℓ⟩ − (D/4) I_F (max over posteriors); uncertainty = Cramér–Rao. Excited states are
     relaxation modes. History: Schrödinger 1931 came AFTER 1926 wave mechanics (analogy, not origin) — the text's sentence is right. Recommendation: keep S as the
     definition (option 1). Proposals (1) sentence after "has the form of Eq. 6", (2) continuity in SI, (3) fit-minus-Fisher, (4) refs to verify (Nelson 1966, Zambrini 1986,
     ABL 1964, Reginatto 1998). DECIDED 2026-12-03: (1) APPLIED in main text after "has the form of Eq. 6" (imaginary-time
     Schrödinger, ħ=1, inverse mass 2D, potential −ℓ, ψ0 ground state, Born with Bayes) citing nelson1966, zambrini1986 (verified, added to bib; aharonov1964 in bib,
     not cited). (2),(3) NOT taken: evidence maximised via Hellmann–Feynman, Eq. 26. Check: theory_figures/check_wavefunction.py (1201 points). §6 CLOSED.
  §7 The equation of motion of the invariants — 2026-12-03, NOTE ONLY. Lax with arbitrary M = similarity, empty; content only if S(a) stays "step + record":
     first order → isometries (Eq. 27); third order → M = B = 4p³+3(qp+pq), q=ℓ/D, record obeys KdV ∂_aℓ = ℓ''' + 6ℓℓ'/D; higher → KdV hierarchy; shift = first member.
     Flows = flat directions of the evidence (Hellmann–Feynman). Reflectionless records (Eq. 34 soliton = KdV 1-soliton; N structures: ℓ = 4DΣκ_nψ_n², trace identity):
     record = N invariants (actions) + N positions (angles), one frame per structure, evidence blind to them even when overlapping. Exact for L, one frame parameter;
     exact S off by commutators ~ε². Proposal (1) one sentence after Eq. 28 (refs GGKM 1967, Kay–Moses 1956 to verify) AWAITING; open theory item (2): does training
     give each structure its own weight g_n = 4Dκ_n (N-soliton)? Check: theory_figures/check_isospectral_flows.py.
     §7 continuation (2026-12-03): the limit is ℓ AND step small together at fixed ratio (b of Eq. 29), commutators O(ε³) (BCH: −(D/12)ℓ'² + step
     correction); hierarchy is for L_b = b²p² + z. N flows ↔ N frames (Vandermonde, κ_n distinct). N-soliton fully analytic (record, λ_n = Dκ_n², ψ_n closed form
     via (1+A)⁻¹). Reflectionless fit = SCSA (laleg2013): exact as D→0 but many levels per structure; one level per structure when D ≥ A w² (b ≥ w√z_max).
     Pöschl–Teller per structure: overlap ≥ 0.9998. Several frame parameters: D always diagonal; additive record separates exactly (even exact S) but is a cross
     of ridges, not footprints; use MEAN FIELD (Hartree) in the structure's own axes (lower bound on λ0; tilted bump 1.14688 vs 1.14754) + Pöschl–Teller per
     axis; curved structures resist (0.769 vs 0.803). Footprints apart: one frame per structure in any N up to exponentially small coupling. Recommendation: do NOT
     replace Eqs. 30–32 yet; run the chain on numerics, then maybe a paragraph "the record as solitons" after Eq. 30, keep 31–32. Proposals: (1) sharpen the
     sentence after Eq. 26 on the limit; (3) refs Kay–Moses 1956, Pöschl–Teller 1933 — AWAITING. Check: theory_figures/check_separable_frames.py.
     DECIDED 2026-12-03 (10:56): TEXT RESTRUCTURED. 3.5 ends Lax → chaotic orbit → practice & training (Eq. 29) → two ways (Eq. 30). NEW 3.6 "The first way: the
     record as the potential" (sec:G-first-way): point & scale (Eq. 31, limit precise) → hierarchy (Eq. 32 KdV) → solitons (Eq. 33 reflectionless, Eq. 34 trace;
     Pöschl–Teller) → several frame parameters (Eq. 35 Hartree) → following the frame (literature) → record with background (Eqs. 36–37) → first step → new concept
     (two ways may meet) → potential found from the evidence (Eq. 38 NLS soliton = PT ν=1). Limit sentence after Eq. 26 sharpened. SI S5 new paragraph with derivations
     and numbers. Refs kay1956, poschl1933, hartree1928 verified/added. Main 22 pp, SI 17. Equation map old→new in equation_check §7.
  §8 Numerics: first way in closed form as initial guess (check_first_way_chain.py). Isolated structure: chain ≈ exact (evidence 0.5%, overlap 0.9999).
     Overlapping structures: exact eigenfunction centres biased ±4 px (mixing), chain fits < 1 px bias → frames must be read from structures, not eigenfunction
     centres, unless reflectionless. 2D mean field + PT: lower bound, 5% (ellipse), 21% (curved). LOBPCG iterations halved. Next numerics (awaiting): joint
     reflectionless fit for overlapping structures; walking frame with forward–backward; choice of b by the evidence.
  §9 Clarifying 3.6 (2026-12-03 11:39) — DONE in text: (1) point learner needs only an independent background: Eq. 31 ℓ = f(z(s)), f = ln q(z−u)/q(z); ℓ = γζ;
     Gaussian (ζ = z) as example; χ paragraph stated for Gaussian. (2) Eq. 33: dL/da = [M,L], ∂ℓ/∂a = [M,L]. (3) closure paragraph moved after Solitons; NLS display
     removed, closure read through Eqs. 35–36 (closure SELECTS the reflectionless record). (4) separability motivated by the law Eq. 30; two ways meet in the mean field.
     Numbers now: 31 f(z), 32 S_ζ, 33 Lax limit, 34 KdV, 35 reflectionless, 36 trace, 37 Hartree, 38 χ, 39 χ-var. Main 23 pp.
     Answers: (5) Hartree = one frame (N coordinates) per structure, not N frames. (6) exact factorisation (chain rule for amplitudes) = exact KS for distinguishable
     coordinates: ℓ_eff = E[ℓ|s1] − D∫(∂2Φ)² − D∫(∂1Φ)²; Hartree = Φ independent of s1; BO worse than Hartree here; product basis slow for curved. KS loop with
     common potential across STRUCTURES: ℓ = Σ g_n ψ_n² converges to the N-soliton with κ_n = g_n/4D (checked). Proposals (1) exact factorisation sentence (verify
     Hunter 1975, Abedi–Maitra–Gross 2010), (2) KS-loop sentence, (3) better conditional for curved structures — AWAITING. Check: check_mean_fields.py.
  §10 (2026-12-03 12:01) DONE in text: frames & invariants moved from 3.5 into 3.6 — 1D paragraph before the hierarchy (Eq. 31 exact Lax, 1D), Eq. 32 Lax in limit,
     Eq. 33 KdV; N-D isometries (Eq. 36 point map) open "Several frame parameters". First step of the game = 8-step enumerated procedure (given, chosen, potential,
     operator, integrated = eigenproblem with closed-form start + Ritz + LOBPCG, out, reference frame, choice by evidence) + stream case. SI new paragraph "The first
     step in closed form, as the start" (§8 numbers). Numbers: 26 hf, 27 response, 28 law, 29 f(z), 30 S_ζ, 31 Lax, 32 Lax limit, 33 KdV, 34 reflectionless, 35 trace,
     36 point map, 37 Hartree, 38 χ, 39 χ-var. Main 24 pp, SI 17. Next numerics PROPOSED (awaiting): benchmark of the first step (full eig vs closed form + Ritz vs
     closed form) on ~1000 records, frames/invariants/templates/time; then b scan by the evidence.
  §11 (2026-12-03 12:21) DONE in text: first step rewritten as 6 steps — given (z_t, Q^k only); assumed & fixed by the loop (q from the histogram of all values; D^kl
     unknown property of the stream; reference record starts as a point → b² = D/γ follows; N); integrated (potential, operator, forward–backward or eigenpairs);
     out; CLOSURE = EM/Baum–Welch maximising Eq. 16 (reference record = average carried back, q = residual density, D = matched to posterior mean square step),
     accelerated as DFT SCF (Pulay/Anderson, SQUAREM, Car–Parrinello-like, deterministic annealing); choices the loop does not make (held record cannot fix D:
     λ0 falls with D; independent records have no step; N by the evidence). Refs added: baum1970, neal1998, pulay1980, walker2011, varadhan2008, ueda1998, car1985.
     check_closure_loop.py: from data alone (σ from MAD, D×5, point) → D 1.021, σ 0.497, template err 0.049, frames 0.77 px; maps: EM 113, SQUAREM 42, Anderson 69,
     annealing 204. Next numerics PROPOSED: several structures / 2D / non-Gaussian q / annealing vs bad start; CP-like variant; independent records.
  §12 (2026-12-03 12:27) NUMERICS DONE (loop_lib.py, check_loop_hard.py, check_loop_q.py, check_loop_misc.py): loop works from data alone in all cases (3 overlapping
     structures, D×5 or ×1/20, random start, 2D shifts, impulsive background, independent records); same maximum from every start; SQUAREM best (×1.2–2.7); annealing
     never needed; histogram q halves template error and evidence prefers it by 1.4e4; stream memory: 0% lost frames vs 0.8% for independent records; invariants along
     the stream: warm start from previous eigenvector cuts applications ×3–4 (blocks needed where structures compete). Proposals: SI paragraph + 3 sentences in the
     first step; next: rotation (3 frame params), hard case for annealing, real images — AWAITING.
  §13 (2026-12-03 12:35) DONE: text — posterior in step 4 written as p(s_t|z_1:T) with its three cases (ψ²_{t,0} held, π_tβ_t/p along a stream, e^ℓ p(s)/p(z_t)
     independent); three sentences on the numerics in steps 5–6; SI "The loop on harder cases". Main 24 pp, SI 18. NUMERICS: rotation (check_loop_rotation.py) D found
     (1.10,1.10,0.56), object up to gauge, but interpolated turns break exact monotonicity & SQUAREM; annealing hard case (check_loop_anneal.py): several maxima for weak
     independent records, annealing helps modestly and NEEDS a push out of the flat fixed point; real image (check_loop_image.py, skimage camera patch, simulated walk):
     noise floor reached in 4–5 maps at σ=0.15; at σ=0.6 converges in ~25 maps, first-record start worse than point; σ start by MAD of differences when content fills
     the record. Proposals: exact rotation (Fourier shears); 3 text sentences; real video + second step — AWAITING.
  §14 (2026-12-03 13:12) DONE: text — step 2 start of q from differences when content fills the record; step 5 when annealing is needed + push. SI "Turns, annealing,
     and real images". NUMERICS: soliton-parametrised reference record (check_soliton_template.py): any shape to the noise floor, half the free record's error, 8–12
     numbers, N by penalised evidence; exact Fourier-shear turns (check_loop_rotation.py fourier, 33×33): monotone, 30 maps; real video (imageio test videos from GitHub
     in theory_figures/data): realshort.mp4 shifts-only σ 0.086 smeared (check_loop_video.py); + turn (check_loop_video_rot.py): σ 0.037, ln p +9.4e5, sharp scene, camera
     turns −4.5→+12° (grid edge!). Proposals: soliton sentence in step 5; Hartree+solitons 2D; wider turns/exact/sub-pixel; second step on video — AWAITING.
  §15 (2026-12-03 13:45) DONE: text — step 5 soliton sentence (record as Eq. 34, κ_n and places fitted, Eq. 37 across parameters, N by evidence); SI: soliton record + Hartree
     solitons numbers. QUESTION one maximisation vs two steps: one function already (Eq. 16); first step frozen biases the second (posterior given z alone); joint from scratch
     lets the stronger of record/response define the frame (local max: D≈4D*); RECOMMENDED order: step 1 → step 2 on its posteriors → joint loop. Numerics: check_joint_vs_steps.py
     (ring, a*=−2): joint from (S) halves/quarters errors, frames 5×, D unbiased, ln p +962; from scratch stuck a=+1. check_second_step_image.py (camera patches, M = 2·turn 90°):
     (S) finds M exactly; joint from (S) in 5 turns: patch B ×5 better, D/σ exact, ln p +2.7e4; from scratch stuck. Periodic frame grid needs integer M. check_hartree_solitons.py:
     4 solitons reach numerical Hartree (1.44376 vs 1.44475 vs exact 1.44495). Video ±21°: turn 0→19.5°, 0.56°/frame, σ 0.0351, ln p +1.7e4. NEXT (user): figures for main text;
     proposals: text on uniting the steps; figures (video, joint vs steps, solitons); sub-pixel/exposure; second step on video.
  §16 (2026-12-03 14:38, model changed to claude-fable-5-2) DONE: Sec. 3 re-read; "One maximisation" paragraph; eight improvements applied (3.6 split into 3.6 theory / 3.7
     "The game, step by step" sec:G-practice; closures Eq. 42; reflection defined; context & frames clarified); HIERARCHY IN SEVERAL FRAME PARAMETERS: all eigenvalues kept only
     for sums (Manakov via Taimanov 2207.04707); Novikov–Veselov triple Eq. 37 keeps ONE level → at E = λ0 flat directions of the evidence in 2 frame parameters; 3: unknown;
     RECORDS THAT CHANGE = KP-II (Eq. 39): ℓ = 2D∂²ln f, β = 1/f exact (check_kp_stream.py), structures move and MERGE. Figures fig_solitons, fig_video, fig_one_maximisation
     (make_fig_first_step.py) in 3.7 "On data". Main 28 pp, SI 20. NUMERICS PAUSED. NEXT: RESUME READING (zygouras2024, zdeborova2016, parisi1990, mezardparisi1991, zakai1969,
     kac1949; + Manakov 1976, Veselov–Novikov 1984, KP-II line solitons review). Open: rewrite old 3.8–3.9; numeric check of NV flow at E = λ0.
     15:00: old 3.8–3.9 REMOVED from the main text (archive/removed_sections_3.8-3.9_2026-12-03.tex), to be rewritten later; new paragraph "Several records in the reference
     frame" + Eq. 43 in 3.7 (context of a few kinds: ℓ = ln Σ ρ_c e^{ℓ_c}, closure per kind; continuous: footprints). Case of several objects each with its own frame: not
     yet in the text. Main 26 pp. NUMERICS STOPPED; NEXT = LITERATURE READING.
     15:06 READING RESUMED. zygouras2024 READ (two halves through the fetch tool): notes in literature_evidence_operator.md section 3b; three proposals for 3.6 (time before the
     background is read as a structure: β^-4 / exp(π/β²) / threshold; heavy tails 1+2/d; small samples = intermediate disorder, exponent 1/4) AWAITING. Several objects each with
     its own frame (two people in a street) = a joint frame space, to be developed later (user). STILL TO READ: zdeborova2016, parisi1990, mezardparisi1991, zakai1969, kac1949,
     Manakov 1976, Veselov–Novikov 1984, KP-II line solitons; then the chaos list.
     15:09 READ: zdeborova2016 (four parts, notes 5f), zakai1969 (notes 1c), Mézard's Les Houches lectures cond-mat/9503056 for mezardparisi1991 (notes 3c); parisi1990 abstract
     only (paywall); kac1949 NOT obtained. Findings: loop-from-nothing trap = hard phase (first-order, metastable fixed point); closures Eq. 42 = Nishimori conditions; stream = chain
     (nucleation) may explain single maximum; Zakai's reference measure = our ratio to the background (Eq. 29); RSB packets = posterior on background's chance structures;
     Hartree exact at many frame parameters. Proposals (a)–(d) in notes 5f + three from 3b AWAITING. LEFT TO READ: Manakov 1976, Veselov–Novikov 1984, KP-II line solitons
     (e.g. Kodama's review), Alberts–Khanin–Quastel 2014, Iba 1999; then the chaos list (notes 7b(v)).
  §17 (2026-12-03 19:07) DONE. User: "key in the changes in the manuscript"; explore a mean field better than Hartree in the light of Mézard–Parisi; Kac PDF attached; Parisi
     1990 skipped (paywall); continue to read.
     KEYED IN (main now 27 pages, SI 21; before: archive/games_of_concepts_before_literature_changes_2026-12-03.tex and the _si one; NO equation number changed): the seven
     changes from the readings — Zakai twice (3.5; 3.6 after Eq. 29), intermediate disorder [alberts2014], heavy tails and the times D/(γσ)^4, exp(D/(γσ)^2) [zygouras2024],
     the hard phase [zdeborova2016] (3.6, 3.7), the identities of the line of Nishimori [iba1999] at the closure — and TWO NEW PARAGRAPHS in 3.6 after the Hartree text:
     "One packet" (Gaussian packet: <ell> - (1/4) D^{kl} (C^-1)_{kl}; <grad ell> = 0, C^-1 D C^-1 = -2 <grad grad ell>; = the Kalman filter; exact for a parabola in any axes;
     finds the axes; no grid; Mézard–Parisi's mean field exact for many transverse components) and "A sum of packets" (pi_T = sum of packets weighted by e^{lambda T}; Mézard–
     Parisi's states; sum-of-Gaussians filter; mixtures; structures of chance = the tail of Lifshitz, whose instanton is our soliton, exp(-(8/3) sqrt D lambda^1.5 / W), power
     2 - d/2). SI: new paragraph "One packet, and a sum of packets". PDF line numbers of every change: equation_check §17.7.
     CHECKED (theory_figures/check_packets.py, 30 s): (A) tilted ellipse: product misses 3.6%, packet 0.42%, product in the axes of the packet 0.06%; curved structure: product
     4.3%, packet 5.9% (the packet is NOT better everywhere); (B) two structures: weights from packets within 0.002 of exact at all T; equal structures: one product all on one,
     the sum half on each; (C) N frame parameters, ell = N exp(-r^2/2N): what either mean field misses does not grow with N (0.0025) while the evidence grows as N; (D) white
     background: counted density of chance eigenvalues = exact formula; a structure holds the frame of a held record when its invariant is above the largest of chance.
     READ: Kac 1949 IN FULL (user's PDF; notes 1d — his Eq. 3.3 is our Eq. 21 for a held record and a +-1 step); Iba 1999 (5g); Alberts–Khanin–Quastel 2014 (3d); Mézard 1990,
     the companion of Parisi 1990 (3d); Yaida 2016 in part, for Halperin–Lax and Zittartz–Langer (3d); Bishop et al. 1998 (5g); Yuille & Coughlan CVPR 1999 (5g: "ghosts", an
     order parameter K, generic against high-level model); Veselov–Novikov 1984, Carpentier 2020, Chakravarty–Kodama 2009 in part (6d). NOT OBTAINED: Mézard–Parisi 1991 and
     Parisi 1990 (publisher PDFs and HAL refuse the fetch tool), Manakov 1976 (record only), Derrida–Spohn 1988 (blocked), Alspach–Sorenson 1972 and Kalman 1960 (cited from
     memory). ASK THE USER for the PDF of Mézard–Parisi 1991: the two new paragraphs lean on it through Mézard's lectures only.
     AWAITING (equation_check §17.9): (1) the Kac clause in 3.5; (2) the packet as a numbered equation; (3) step 3 of 3.7 with packets for many frame parameters, after a run;
     (4) keep or move the numbers of the new paragraphs; (5) the curved structure as a question for the second way; plus a citation of Yuille & Coughlan at "Following the
     frame". CAVEATS (§17.8): the heavy-tail sentence rests on the digest of the review.
     LEFT TO READ: the chaos list (notes 7b(v)); Junk & Lacoin; Offer 2018; Nahum & Jacobsen 2025; Derrida & Spohn 1988; Yuille & Coughlan 2000 (the journal version).
     NUMERICS STILL PAUSED (the script above only checks the formulas keyed in). When they resume: the first step with a sum of packets in place of the grid, on the video with
     six frame parameters (§17.5).
  §18 (2026-12-03 20:18) DONE. User: keep the numbers in the main text; the packet as a numbered equation; later shrink the whole section. Five points.
     (1) Nishimori/closure must be at the level of the probabilities, not Gaussian: KEYED IN — Eq. 43 (was 42) is now q(e) = density of what is left averaged over the
         posteriors, p_xi = density of the differences of consecutive frames, and the score condition for zbar; the Gaussian means follow unnumbered; Nishimori restated ("a
         frame drawn from the posterior has, with the records, the law of the true frame ... for whatever densities").
     (2) the Gaussian packet is not general: KEYED IN as NEW Eq. 39 (so KP 40, chi 41, 42, closure 43, kinds 44) — a profile Phi seen through point maps,
         <Psi|[M, L]|Psi> = 0: no force, no torque, tensor virial (hypervirial theorem; hirschfelder1960, epstein1961); isometries = the frame of the packet, other maps =
         its shape; profile = product of Eq. 38 fitted by Eq. 34 (not Gaussian); the Gaussian is the case that closes in C. check_general_packet.py: turned ellipse 0.06%;
         curved structure 4.3% -> 1.4% with a bend c = 0.143 (structure 0.35).
     (3) density operator: MY VIEW in equation_check §18.3, NOT in the manuscript — rho_t = |pi_t><beta_t|/<beta_t|pi_t> pure, rho_{t+1} = T rho_t T^-1 (Lax); Gibbs state
         S^T/Tr S^T for a stretch = the sum of packets, purity sum W^2; a kind that persists = mixed state (Eq. 44 as written is a kind per sample = pure); reduced state of a
         coordinate -> Schmidt functions (curved structure: 2 products 0.75%, 3 products 0.11%). check_density_operator.py. Does NOT remove the two passes.
     (4) Parisi 1990 READ IN FULL (user's PDF; notes 3c'): Eq. 2.17, two packets with probability t^(-1/3), ref. 14 Calogero–Degasperis (Hartree over the replicas = our
         closure 'potential proportional to the posterior').
     (5) hierarchy beyond one frame parameter: agreed to focus on the mean fields (precisions in §18.5).
     AWAITING (§18.6): density operator paragraph; Eq. 44 with a kind that persists; a sentence on sums of products; Kac clause; Yuille & Coughlan; Calogero–Degasperis.
     STILL NOT OBTAINED: Mézard–Parisi 1991 (ask the user for the PDF).
  §19 (2026-12-04 11:00) DONE. User's seven points (in the message 'concept' in quotes = 'context').
     KEYED IN (before: archive/games_of_concepts_before_single_packet_2026-12-04.tex; main 28 pages, SI 21, clean). EQUATION NUMBERS NOW: point map 36, the frame of the
     packet 37, its profile (Hartree) 38, KP 39, chi 40, 41, closure 42, kinds 43.
       - Several frame parameters (lines 538-640 of the PDF) rewritten as ONE approach: 'The packet' (definition, bound), 'The frame of the packet' (Eq. 37: no force; tensor
         virial, with the stretch, the shear and the rotation derived in words; how the amounts are computed), 'The profile of the packet' (Eq. 38 = Hartree in the
         coordinates of the packet; NOT removed, moved inside), 'Many frame parameters', 'Several structures' (the old 'sum of packets', shortened: same approach, one weight
         for each packet). The triple of Manakov / Novikov-Veselov text and its equation REMOVED (one sentence left: 'we make no use of them').
       - Solitons: one sentence — no flow changes an eigenvalue; the flows beyond the first N are combinations; the 2N numbers of Eq. 34 are all the hierarchy holds.
       - The closure (lines 728-759): what is computed (q, p_xi, zbar) and what is held (records, posteriors of the turn before); the brackets defined explicitly with pi_t
         beta_t; which side is new; Nishimori as 'the fixed point is where what is assumed is what the posteriors return'.
     READ IN FULL: Mézard–Parisi 1991 (user's PDF; notes 3c''): nothing to correct; new: N_c = 2 and beta_c; average purity sum W^2 = 1 - u_c; states are bounded packets
     around paths; zeta = 3/5 vs 2/3 for D = N = 1.
     MY VIEW, NOT IN THE MANUSCRIPT (equation_check §19.6): 'no context, only concepts' — agreed and made exact: Eq. 11 -> z = e^{sQ} e^{rR} zbar + e with zbar HELD; the
     context IS the frame r of the concepts not yet known; the footprint is an identity, w^l = R^l zbar; G of Section 3.2 = Fisher information of the frames = curvature of
     ell; the SNR eigenvalues of Eq. 10 count the concepts left and give the rule to stop. Checked on the real video (theory_figures/check_context_as_frames.py): shifts
     leave 15.0% of the change between records, + turn 5.0%, + dilation 4.7%; the turn recovered 18.7 deg against 19.5 from the loop, correlation 0.996. Three cautions
     (vacuous without the evidence as the count; a kind is not a frame; the response stays). Mixed states: two spaces (records: portions; frames: packets/kinds), ONE formula,
     a label summed over at three grains (stream / sample = Eq. 43 / value of the record = populations m_{a,i}), ell = sum_i ln sum_a m_{a,i} e^{ell_{a,i}}; populations have
     their own closure; superposition (objects that add) vs mixture (objects that hide). Prior art: Jojic & Frey 2001 (sprites with masks), Frey & Jojic 1999-2003.
     AWAITING (§19.7): (1) restructure Eq. 2, Eq. 11, Section 3.2 now, 'Mixed states' subsection + learner loop after a first run? (2) names 'footprint' (= R zbar) and
     'population' (= mask); (3) Kac clause, Yuille & Coughlan, sums of products, Calogero-Degasperis.
     NUMERICS STILL PAUSED. First thing when they resume: two objects with populations on a toy stream (the mixed state in the space of the records).
  §20 (2026-12-04 16:16) DONE. User revised point 5 (no mirror in general; irreversible concepts; a TREE of concepts ending on one number; Eq. 7's left side as the mirror)
     and decided: write the theory first, INCLUDING the mixed-state subsection; QM language (populations; the footprint a probability, applied by convolution, not a binary
     mask); 'Several structures' after the density operator; fit with Eq. 34 only (no Pöschl–Teller); the four open citations/sentences approved.
     KEYED IN (before: archive/games_of_concepts_before_mixed_states_2026-12-04.tex; main 31 pages, SI 22, clean). EQUATION NUMBERS NOW: setting 11 (two lines), frame of
     the packet 37, profile 38, KP 39, closure 42, density operator 43, Gibbs 44, kinds 45, parts of a record 46.
       - Section 1: one clause after Eq. 2 (the context = position of the sample along the concepts not yet known). Sections 1-2 otherwise UNCHANGED (context kept there).
       - 3.3 What a record holds: Eq. 11 second line zbar(x~) = e^{x~_a Q~^a} zbar^0 (Q~ = generators not yet known; zbar^0 HELD; for a camera the scene); footprint
         w^a = Q~^a zbar^0; G, K, Eq. 10 re-read; square of a footprint = a probability; 'What is left' (count and stop rule; video numbers 15% / 0.66 / 5% / 18.7 vs
         19.5 deg); 'The chain of concepts' (trunk of reversible concepts, selections, tree, the test = the record is returned up to the background).
       - 3.5: Kac clause. 3.6: Solitons — Eq. 34 is to a record what Eq. 7 is to the sine, the law = combination of the first N+1 flows with roots at 4 kappa_n^2;
         closure as the Hartree mean field of the replicas [parisi1990, calogero1975]; profile fitted by Eq. 34 only; sums of two/three products (0.8%, 0.1%);
         Yuille & Coughlan at Following the frame; 'Several structures' moved out.
       - NEW Section 3.8 'Mixed states': The density operator (Eq. 43: rho_t = |pi_t><beta_t|/<beta_t|pi_t>, Lax form); Several structures (Eq. 44 Gibbs state, purity,
         Mézard–Parisi purity 1-(beta_c/beta)^(1/3), the record as a mixed state of its structures via Eq. 35: populations kappa_n, footprints psi_n^2; chance structures);
         Labels (Eq. 45; kind per sample = pure, kind held along a stream = mixed); Parts of a record (Eq. 46: ell = sum_i ln sum_a m_{a,i} e^{ell_{a,i}}, m by Bayes from
         populations rho_a and footprints f_a carried by the frames; convolution with the posterior of the frame; closure; things that add vs things that hide);
         Selections (symmetry = unitary, reversible = invertible, losing information = measurement, label = outcome). The section states it has not been run.
       - SI S5: 'What the known concepts leave' (check_context_as_frames.py) and 'The density operator' (check_density_operator.py).
     NOT DONE, FLAGGED: Sections 1-2 keep the context; Pöschl–Teller remains in 'Solitons' (family in closed form; nu = 1); symbols Q~ (not yet known) vs R (to the response).
     MY VIEW (equation_check §20.1-20.2): the mirror exists for a camera on a still world (the scene); what breaks it is a world whose things move on their own = mixed state;
     the record is not returned from one branch (a selection discards the rest); in Eq. 7 the shift moves and the law leaves unchanged — the e^{sQ} of Eq. 11 are shifts.
     OPEN IN THE THEORY: footprint (where) vs record in the reference frame (what) of a component — one function in the first way, two in Eq. 46; from a footprint to an
     operator for records without geometry; the order of hiding.
     LEFT TO READ (§20.5): Derrida–Spohn 1988; chaos list 7b(v); Junk & Lacoin; Offer 2018; Nahum & Jacobsen 2025; Yuille & Coughlan 2000; Calogero–Degasperis 1975 (cited,
     abstract only: ask for PDF); Kalman 1960, Alspach–Sorenson 1972, Hirschfelder 1960, Epstein–Hirschfelder 1961, Halperin–Lax, Zittartz–Langer (cited, not read); for 3.8:
     Jojic & Frey 2001, Frey & Jojic 2003, Kannan et al. 2002, capsules, object-centred models (from memory, unverified).
     NUMERICS STILL PAUSED, AWAITING GO (§20.6): pure state first — (1) the packet in place of the grid on the video, 3 then 6 frame parameters; (2) the learner loop of 3.3
     (shifts -> what is left -> footprint -> generator -> evidence; should find the rotation and refuse the dilation); (3) a step with its own density. Then mixed: two things
     with footprints on a toy stream (Eq. 46).
     AWAITING DECISIONS (§20.7): rewrite Sections 1-2 without the context? Pöschl–Teller out of Solitons? order/start of numerics.
  §21 (2026-12-04 17:59) DONE. User: the tree is the important point (three classes + trunk/branch/leaf in the section on what a record holds, with a FIGURE); classification
     = measurement of an observable?; no 'footprint' for a probability; DROP 'context' throughout and drop the section 'Concepts and information'; Pöschl–Teller out;
     finish reading before numerics. PDFs supplied: Derrida–Spohn 1988, Calogero–Degasperis 1975.
     KEYED IN (before: archive/games_of_concepts_before_no_context_2026-12-04.tex; removed text in archive/removed_section_3.2_concepts_and_information_2026-12-04.tex and
     archive/removed_SI_section_information_2026-12-04.tex; main 31 pages, SI 20, clean).
     NUMBERING CHANGED: Section 3 is now 3.1 A function as an orbit, 3.2 What a record holds, 3.3 The game, 3.4 The evidence as a concept, 3.5 The first way, 3.6 The game step by
     step, 3.7 Mixed states. Every equation after Eq. 8 is TWO LOWER: setting 9, answer to a new record 10, operator 19, Hellmann–Feynman 24, Lax 29, KdV 31, SOLITONS 32
     (was 34), trace 33, point map 34, frame of the packet 35, profile 36, KP 37, closure 40, density operator 41, Gibbs 42, kinds 43, parts 44. Eqs. 6-7 (sine) unchanged.
       - 'context': 0 occurrences in the main text; Eqs. 1-2 = true value + error/background; x~ kept as an unnamed symbol ('N ways', identified in 3.2 as the frames in the
         concepts not yet known). 'footprint': 0 occurrences in the main text; in 3.7 'probability' (psi_n^2; pbar_a for a component).
       - 3.2: Three kinds of concept (QM words: symmetry = unitary; with an inverse = invertible; losing information = a SELECTION = a measurement); The setting (Eq. 9);
         Fig. 2 (fig_tree.pdf, theory_figures/make_fig_tree.py); The tree of concepts (trunk, branching, leaf); What is left, and when to stop; One more concept.
       - 3.7: 'Selections' replaced by 'Classification' (NEW paragraph, flagged as removable): observable C = sum c P_c, labels = eigenvalues, p(c) = Tr(rho P_c), Eq. 10 =
         Tr(rho A); a classification that ignores the pose = function of the invariants; in the first way the kappa_n. Derrida–Spohn purity 1 - beta_c/beta added.
       - Pöschl–Teller removed from the main text. Calogero–Degasperis sentence: 'and they agree when the copies are many'.
     READ IN FULL (user's PDFs): Calogero–Degasperis 1975 (notes 2c); Derrida–Spohn 1988 (notes 3f). Via fetch: Junk–Lacoin (record/abstract), Nahum–Jacobsen (first third),
     Offer 2018 and Yuille–Coughlan 2000 (records only). OLD LIST DONE as far as reachable.
     MY VIEW (equation_check §21.2): two operators — the observable gives the labels, the density operator their probabilities; training learns the observable, practice the
     state. Caution (Nahum–Jacobsen): a classical measurement only updates what is known.
     NOT DONE: SI still has 'context' in 10 places (descriptions of the November tests). 'Chain of concepts' vs 'chain of thoughts' not written (for abstract/conclusions).
     NEXT READING (§21.6): NEED PDFs — Kalman 1960, Alspach–Sorenson 1972, Hirschfelder 1960, Epstein–Hirschfelder 1961, Halperin–Lax 1966, Zittartz–Langer 1966, Offer 2018,
     Yuille–Coughlan 2000. CAN FETCH — Jojic–Frey 2001, Frey–Jojic 2003, Kannan et al. 2002, capsules, object-centred models, the rest of Nahum–Jacobsen.
     OPEN QUESTIONS FOR THE BRAINSTORM (§21.6): invariants to classify with in several frame parameters; probability vs record of a component; order of selections;
     Derrida–Spohn Section 7 and the tree. NUMERICS PAUSED until the reading is done.
  §22 (2026-12-04 18:27) DONE. User: go on reading; remove x~ from the equations; a thought — Eq. 10 vs Tr(rho A): does each kind of concept need its own model of
     probability (two models: reversible / not), is that a coincidence with QM; LATER restructure the start of 3.2 around the two.
     KEYED IN: x~ removed from all equations of the main text (before: archive/games_of_concepts_before_no_tilde_x_2026-12-04.tex). Eq. 1: F~_o(t) + eta; Eq. 2: z~_i(t) + e
     (tilde = true value); Eq. 9: zbar_j(t), and zbar_j(t) = e^{s~_a(t) Q~^a} zbar^0 (s~_a = frames in the concepts not yet known). No number moved. SI not touched.
     MY VIEW (equation_check §22.2), NOT in the manuscript: (a) Eq. 10 IS Tr(rho A) for a response that depends on the frame and the kind at one sample (the kind is inside
     zbar); where Eq. 10 is not general is a response about how the frame moves (two consecutive frames: the off-diagonal part of rho_t). (b) Not two models but TWO RULES,
     both in every equation: what is TOLD multiplies (records, labels of training), what is NOT TOLD is summed (step, frame, kind, part). Eq. 19 already has both
     (e^ell told; the step summed). Pure/mixed = told/not told, not reversible/irreversible. The real difference between the two kinds of concept: a frame has a composition
     law, so its sum is an operator with generators; a label has none. (c) Not a coincidence: product and sum are the two rules of probability (Cox), Feynman's series /
     alternatives, von Neumann's two processes, Stinespring — ALL FROM MEMORY, unchecked. (d) For the later rewrite of 3.2: 'along the trunk and down a branch things
     multiply; at a branching things add; a label told removes a sum'; cite Zhu & Mumford's And-Or graph.
     READ (fetch tool, digests; notes 5h): Kosiorek et al. 2019 (stacked capsule autoencoders: pixel = mixture over warped templates, weights presence x alpha — OUR EQ. 44
     TERM BY TERM; second level = tree with a frame at each node); Greff et al. 2019 (IODINE: the same mixture with masks); Locatello et al. 2020 (slot attention, first
     part); Sabour et al. 2017 (capsules: pose + probability of existence, parse tree, supervised); Kannan et al. 2002 (large transformations discrete, small ones linear =
     our 'what is left'); Zhu & Mumford 2006 (abstract: And-Or graph); flexible sprites via the patent text; the rest of Nahum & Jacobsen (nothing for the stream).
     PROPOSALS AWAITING (§22.4): 'is the same, written as a trace' + the sentence on motion in Classification; attribute Eq. 44; later the two rules on the tree.
     STILL NEED PDFs (§22.5): Kalman 1960, Alspach–Sorenson 1972, Hirschfelder 1960, Epstein–Hirschfelder 1961, Halperin–Lax 1966, Zittartz–Langer 1966, Offer 2018,
     Yuille–Coughlan 2000, Jojic–Frey 2001, Frey–Jojic 2003, Zhu–Mumford 2006; and if 22.2(c) goes in the paper: Cox 1946, von Neumann 1932, Stinespring 1955.
  §23 (2026-12-04 20:09) DONE. User: Eqs. 41-44 are the density matrix of QM, not ours and not theirs; a work with a similar formula in a DIFFERENT setting deserves no
     citation; the test of the same setting = a frame with a step and an operator along the stream. Change 1 yes; change 2 (attribute Eq. 44) no unless the setting is the
     same; change 3 (two rules on the tree / And-Or graph) more evidence; read more.
     KEYED IN: Classification (3.7, lines 919-924): 'is the same, written as a trace' + the sentence on a response about motion (off-diagonal elements of rho_t). Before:
     archive/games_of_concepts_before_trace_sentence_2026-12-04.tex.
     EVIDENCE (equation_check §23; notes 5i): (a) NO work with the mixture over the record has a frame with a step and an operator along the stream (table in 23.2) — I
     WITHDREW the attribution of Eq. 44. (b) By the same test ONE work is in our setting, for Sections 3.3-3.4 not 3.7: the TRANSFORMED HIDDEN MARKOV MODEL (Jojic, Petrovic,
     Frey, Huang CVPR 2000; read in Frey & Jojic UAI 2000): state (class, transformation), step = learned distribution of the relative motion, forward-backward, EM; given
     list of transformations on a grid; cost exponential in the number of transformation dimensions. Discrete form of Eqs. 17-19; none of generators/Lax/invariants/closure/
     packet/learning the concept. NOT cited; proposed at line 730. (c) The manuscript cites NO source for the density operator (von Neumann, Landau — from memory).
     (d) Sums and products on a tree to compute an evidence = sum-product networks (Poon & Domingos, read), AND/OR search (Dechter & Mateescu), grammars; the TREE OF
     CONCEPTS is not the And-Or graph by the user's test (Zhu & Mumford: Chapter 1 only read). Zhu, Chen & Yuille 2006: structure grown from the background by likelihood
     gain. (e) Cox checked through Van Horn: holds given ONE real number per plausibility and a density requirement; von Neumann's two processes confirmed; Stinespring not.
     PROPOSALS AWAITING (§23.4): source for the density operator; one sentence on the transformed HMM at line 730; later, whether the remark on sums and products is written.
     PDFs NEEDED (§23.5): Jojic et al. CVPR 2000; Petrovic et al. 2003; Zhu & Mumford in full; + the earlier list.
  §24 (2026-12-04 20:29) DONE. USER'S RULE ON CITATIONS (standing): no equation of the paper is original (Bayes, QM, solitons, spin glasses, Nishimori, density operator);
     each is cited to its SOURCE; a later work with a similar equation in a different problem is NOT cited; a work IS cited if it solves the SAME problem with a similar
     (even coarser) model. No citation of the transformed HMM at line 730 (no generators/invariants/closure). The user will also TRIM existing citations.
     KEYED IN: Bayes 1763 at Eq. 17 (line 322); von Neumann 1927 + Landau 1927 at the head of 3.7 (line 831). Before:
     archive/games_of_concepts_before_sources_bayes_density_2026-12-04.tex. references.bib deduplicated (5 double keys; archive/references_before_dedupe_2026-12-04.bib).
     READ (notes 5j; equation_check §24.2 table): Rao & Ruderman 1999; Sohl-Dickstein et al. 2010; Cohen & Welling 2014; Chau et al. 2022; Cadieu & Olshausen 2012;
     Khan & Storkey 2022; Keurti et al. 2023; Allingham et al. 2024; van der Wilk et al. 2018; Scheres 2012 (cryo-EM).
     FINDING: by the user's rule ONE line of work is the same problem with a coarser model — Rao–Ruderman → Miao–Rao → Sohl-Dickstein → Cohen–Welling → Chau: their model
     I(x) = exp(xG) I(0) + n is the first line of our Eq. 9, generator learned, amount hidden. They WERE cited until 2026-12-03 (old Section 3.8, removed with 3.8-3.9 by
     the user's decision; no decision on the citation itself) and the manuscript NOW CITES NO WORK THAT LEARNS A GENERATOR. Works with the family of transformations given
     (Allingham, van der Wilk, Scheres, Frey–Jojic) or the amount given (Keurti): not the same problem.
     PROPOSALS AWAITING (§24.3): one sentence at Eq. 9 (line 227) citing that line of work; Nishimori 1981 itself at line 743 (bib entry nishimori1981 added, not cited);
     a list of the 90 cited keys by role (source of an equation / same problem / neither) to help the trimming.
     LEFT TO READ (§24.4): Culpepper & Olshausen 2009 in full; Wang et al. 2011; Gklezakos & Rao 2017; Memisevic & Hinton 2010; Connor & Rozell 2020; Quessard et al.
  §25 (2026-12-04 20:49/20:51) DONE. USER'S DECISIONS: (a) NO citation of the works that learn a generator at Eq. 9 — they learn a transformation as a MATRIX and then
     classify with fixed points, another problem; they return when we study the learning of R, where we cite those who compute THE OPERATOR FROM THE DATA (the operator, not
     its matrix implementation; search to be widened then). (b) 'cite your point 2': Nishimori 1981 now cited at the closure (line 743). Before:
     archive/games_of_concepts_before_nishimori_cite_2026-12-04.tex. (c) trimming of citations later, by the user.
     USER'S QUESTION: the wave function is in two pieces (pi, beta), a biorthogonal structure; build the description (wave function for the first part, density matrix for the
     second). MY ANSWER (equation_check §25.2; check theory_figures/check_two_pieces.py, results file beside it), NOT in the manuscript:
       Level 1, held record: T = e^ell K is symmetric in the metric e^{-ell} (T^dag e^{-ell} = e^{-ell} T); right/left eigenfunctions e^{±ell/2} psi_a, biorthogonal;
         = Brody's biorthogonal QM = ordinary QM with a metric; the manuscript's S removes the metric. One real wave function.
       Level 2, a stream: the metric changes each sample; pi and beta are independent (Schrödinger 1931; ABL 1964). pi = psi e^{sigma}, beta = psi e^{-sigma};
         d(psi^2)/dtau = d_k(2 D^{kl} psi^2 d_l sigma) (continuity; velocity -2D grad sigma; the record does NOT appear);
         d sigma/dtau = D (grad sigma)^2 + ell + D lap(psi)/psi (Hamilton–Jacobi; Madelung's form with a real phase). Checked to 5e-6. Still a pure state.
       Level 3, mixtures: the density operator. Gauge pi -> e^g pi, beta -> e^-g beta; held record <=> sigma can be gauged to zero.
       NEW, by hand only: both equations are the stationarity of A[psi,sigma] = int dtau int ds [psi^2 (d_tau sigma - D (grad sigma)^2 - ell) + D (grad psi)^2]; for a held
         record it is minus the bound of the packet. PROPOSED NEXT THEORY STEP: a packet with a phase in A => the packet filter along a stream (open item), Kalman as the
         Gaussian case. Not done.
     READ: Brody 2014 (arXiv:1308.2609); first quarter of Duncan's translation of von Neumann 1927 (arXiv:2406.02149): Eq. 41 = his second paper (cited), the Gibbs state
     (Eq. 42) = his third paper 'Thermodynamik quantenmechanischer Gesamtheiten' (to add when 3.7 is revised).
     SPIN-GLASS READING: all that can be reached is read; NOT read: Nishimori 1981, Halperin–Lax 1966, Zittartz–Langer 1966, Kardar 1987 (not in the bib yet).
     PDF LIST with complete references: equation_check §25.4 (A: 11 cited sources not read; B: Kardar 1987, Madelung 1927; C: 5 classics cited from the record).
     Dropped from the list under the user's rule: Offer, Yuille–Coughlan 2000, Jojic–Frey 2001, Frey–Jojic 2003, Jojic et al. 2000, Zhu–Mumford.
     2020; Cohen & Welling 2015; PDFs as in §23.5.
  Next sections: as the user proceeds through the equations.

THEN: RESUME THE READING (paused 2026-12-02). Read so far (ten papers + Ott ch. 10 in part): kim2025, gerbino2025, gerbino2026, krajenbrink2021, krajenbrink2022, mcculloch2026,
  jin2022, calabrese2010, kpz1986, chetrite2015. STILL TO READ: zygouras2024 and zdeborova2016 (long reviews, in parts), parisi1990, mezardparisi1991, zakai1969, kac1949;
  not yet located: Junk & Lacoin, Offer 2018, Yuille & Coughlan 2000, Nahum & Jacobsen 2025, Derrida & Spohn 1988. AFTER the random-walker papers: the chaos list in section 7b(v)
  of `literature_evidence_operator.md` (control, synchronisation, reservoirs at the edge of chaos — all to verify).

OPEN IN THE THEORY (not started):
  - the second step in the new formulation (the response term of Eq. 31 with the positions of the new concept; how R is learned via Eq. 26);
  - that the evidence chooses γ and the scale b (stated, not shown; McCulloch & Nahum show it for a point structure);
  - records that change (the product of different operators along a real stream) — so far only "a record that is held";
  - structures with a shape: the point-structure results do not carry over when the frame is known within the width of the structure (Calabrese et al.), which is our regime;
  - several frame parameters (thresholds expected from three);
  - the Lax closure for the game (Eq. 34 is shown for a free potential with a quadratic cost only);
  - subsections 3.6–3.7 and SI S5 (later parts) are still in the earlier notation; the numerics wait for the equation check.
PENDING DECISIONS: the title of 3.5 ("The evidence as a concept" vs the user's "Learning the concept of evidence"); the user's conjecture on the mind and solitons stays OUT of
  the paper (agreed).

## How the work is conducted (user's rules)
- Slowly, step by step, pruning: each step taken only when it is seen to be the only choice ("trust region": assume, go as far as possible, see what was learned, restart).
- The user reads and decides; I write, check and test. Every number from a script; every reference read before it is cited (bib `comment` with the date).
- One new concept per sentence; define every quantity at first use, by what it is made of; no anticipation (a section is not named by its outcome); no forward references; steps shown in
  equations; general first; theory first, numerics after; derivations in the SI, one SI section per main section.
- POSITIVE language: what exists is the enabler of what comes next. PRIOR WORK: the strength of the work is bringing together things done elsewhere; cite plainly, in as few lines as the point
  deserves, never defensively; accuracy of each attribution is a hard rule.
- Names flow from the discussion ("a generator is the implementation of a concept"), they are not announced.

## The paper as of 2026-11-30
1. THE GOAL AND THE SETTING. Learning that builds on itself. Training (labelled, short) and practice (a stream, long). Eq. 1 the response; Eq. 2 the record, NOW z_i(t) = z_i(x̃(t)) + e_i(t): a
   function of the context, not known, not necessarily linear, plus a background with nothing to learn. No footprints, no transformations named here.
2. FIRST-PRINCIPLES LEARNING FROM FIXED POINTS (was "from a predictor"). The predictor P_o(y); the samples enter as points where it is held to its targets, its FIXED POINTS. The field equation
   (Eq. 3) and the evidence (Eq. 4); what is kept: B fixed points of N+1 numbers and four constants; the imitation game; the law B ≃ 2^{Σ(ε)N} (Eq. 5) and its reading as a bound on every
   learner that works through fixed points (yangbarron1999) and on the memory (kolmogorov1959); in networks the same exponent in the number of parameters (sharma2022, bahri2024); Fig. 1 (a) the
   collapse on the simulations, (b) the cost of accuracy from the published exponents (hestness2017) with Moore's time axis; the requirement for a learning that builds on itself.
3. THE SELF-CONSISTENT GAME OF CONCEPTS — DRAFT OF THE SETTING (2026-11-30):
   opening: Eq. 3 is the interpolation of least oscillation (SI S3): ONE concept, the same for every task, plus the data → it learns the data behind the concept; the other way is the concept
   behind the data → a function produced from one value → an ORBIT; the way of Lie (olver1993).
   3.1 A function as an orbit: the sine as d/dy (F, F') = R (F, F') (Eq. 6); the general form F_o(t) = (e^{s_k(t) R^k}) c + η (Eq. 7); universality (polynomials are of this form; Weierstrass),
       with the size needed bound by the same entropy for a target known only by its smoothness, and equal to the size of the law otherwise; concepts compose and are undone.
   3.2 Concepts and information (the old Section 2 moved here): the three metrics (Eq. 8), footprints NOW w_i^a = ∂z_i/∂x̃_a, the signal-to-noise ratios (Eq. 9); the classification of concepts
       by what they do to the information, with Q† = h⁻¹Qᵀh: Q† = −Q a SYMMETRY (metric unchanged); a part Q† = Q changes the metric (information raised on some directions, lowered on others;
       invertible; a gain); the limit with directions carried to nothing loses information (a projection; a classification). Which data each asks for: records supply the pairs for the first two;
       a label is needed for the third (THE USER'S POSITION, NOT TESTED).
   3.3 What a record holds: a record holds all the concepts that made it; those known are undone; what the others make is the context. Eq. 10: z = e^{s_k Q^k} z̄(x̃) + e, F = e^{s'_l R^l} c + η.
       The positions s'_l on the orbits of the concepts not yet known ARE (part of) the context. Two steps to learn one more concept: align with the known ones; then from the pairs (aligned
       record, response) learn the new concept — its generator on the aligned records AND on the response — with each sample's position. The answer to a new record (Eq. 11).
   THEN, in the EARLIER notation (z̄ = w̄ x̃; the response sharing the record's frame), kept until the setting is agreed and flagged in the text: 3.4 the game (joint probability, evidence, 𝓕,
   fixed point by the KL), 3.5 practice (footprints with Q known; formally frey1999/jojic1999), training (c and R; rao1999, miao2007), the answer; 3.6 numerics.
SI: S1 the predictor as a field; S2 the law of the samples; S3 the predictor as the interpolation of least oscillation (NEW section); S4 information in the embedding space (now for z(x̃));
S5 the game: derivations and tests.

## What I told the user on 2026-11-30 (to keep in mind)
- TITLE "from fixed points": the user had earlier ruled out naming a section by its outcome; here the term is defined in the section's first paragraph (the samples as the points where the
  predictor is held), so the title is not an anticipation.
- NO third panel of network parameter counts against "our limit": the limit of Eq. 5 for a real task needs its Σ (correlation length, smoothness, number of components, and the map from
  accuracy to squared error), which no paper gives; and a network below the limit has a third reading besides the user's two — it uses structure beyond smoothness (a convolution is a known
  shift), which is the thesis of Section 3. What the literature does give without assumptions is in the text: the exponents (Fig. 1b) and the equality of the exponent in parameters and in
  samples. The memory of Eq. 3 is B(N+1) numbers plus FOUR constants (m, λ, β, s_o²), not 4B.
- The sine is NOT d²/dx² + a parabolic potential (that gives the Hermite functions): it is F'' = −ω²F, a generator with constant entries, and the position on the orbit is the argument itself.
  A generator whose entries depend on the argument is a larger class, not yet considered.
- UNIVERSALITY: yes (polynomials are orbits of nilpotent commuting generators; Weierstrass), but with no gain for a target known only by its smoothness: the entropy bound is for any description.
- The auxiliary-variable form P(x, s) = e^{sH} P(x, 0) and the form with a conserved norm (probabilities from an invariant, as in quantum mechanics) are set aside for now, as the user chose.
- OPEN, and the heaviest: in step two the new concept's generator on the RECORDS has M×M entries and has to come from the labelled pairs (few) unless the stream helps or the generator is taken
  in a small family; the check of 2026-11-28 learned only the response side, with two output channels. How the position on the new orbit is read from a NEW record depends on this.
- OPEN: "context" now has two meanings in the text — the N components of Section 1 and "what the unknown concepts make" in 3.3; they agree if the components of the context are the positions on
  the orbits of the unknown concepts, which 3.3 says, but Section 2 still calls its input y "the context, or what a model has made of the records".
- The sculptor: the idea that the block already holds the figure, and sculpture as "taking away", is Michelangelo's own (and his sonnet uses the very word "concetto"); from memory, to verify
  before it is used.
- Prior work for learning on orbits, to read before citing: Prony's method / harmonic retrieval, the Koopman operator (Koopman 1931; Koopman–von Neumann), dynamic mode decomposition (already
  in the bib from the old text: rowley2009, schmid2010, brunton2022), equation discovery (SINDy); Sakurai for the operator formalism of quantum mechanics.

## Second round of 2026-11-30
- 3.1 REWRITTEN (user): the CONCEPT is the operator, not a matrix. Eq. 6: (p² + ω²) F = 0 with p = d/dy the generator of shifts (a concept made of a concept already there); its solutions
  a cos ωy + b sin ωy (three numbers); Eq. 7, the form of Lie: F(y) = (e^{yp} F)(0), with p² = −ω² on the solutions (p commutes with p² + ω², so a shift carries a solution into a solution).
  IMPLEMENTATIONS are a choice, as for the operators of quantum mechanics: on (F, F') the matrix with rows (0, 1), (−ω², 0); on two values a step h apart the one-step shift with rows
  (2 cos ωh, −1), (1, 0) (the next value from the last two); on e^{±iωy} diagonal ±iω; each obeys the relation of Eq. 7. Eq. 8 the general response, R^k "the implementation of a concept, in a
  form of one's choice". (User's remark, not in the text: grouping enough past values gives a predictor of the future, which is what equation discovery computes and a network can learn; that
  is one implementation, not the concept.)
- 3.4 "THE GAME" REWRITTEN in the new setting; the version in the earlier notation is in archive/games_section_game_earlier_notation_2026-11-30.tex. ONE function, the evidence, maximised
  in the unknowns of each step. FIRST STEP (known concepts undone), Eq. 13: p(z, z̄, s) = p_e(z − e^{s·Q} z̄) p̄(z̄) p(s); the unknown is p̄, the density of the records in the reference frame; the
  posterior p(z̄, s | z_t) is THE ALIGNMENT (the frame of each record and the record in the reference frame freed of its background = "the context taken out"). SECOND STEP (one more concept),
  Eq. 14: z̄ = e^{s'·Q'} r, p(z, F, r, s, s') = p_e(z − e^{s·Q} e^{s'·Q'} r) p_η(F − e^{s'·R} c) p_r(r) p(s) p(s'); unknowns θ = (Q', R, c, p_r); Eq. 15 the evidence over the samples of practice
  (records) and of training (pairs); with Q' = R = 0 it is the evidence of the first step; the error of the response is the log of p_η inside it. Eq. 16 the self-consistent evidence 𝓕; Eq. 17
  the fixed point by the KL and the gauge. Closing sentence: HOW Eq. 15 is made largest (the density of the first step, the generators of the second) is the next part of the work.
- The two subsections after it (practice/training/answer; numerics) and SI S5 are flagged as being in the earlier notation.
- STILL OPEN (unchanged): what family the density p̄ (and p_r) is taken in — in the earlier notation it was a Gaussian on footprints × context; and how Q' (M × M, on the records) is learned
  from few pairs.

## Third round of 2026-11-30: Michelangelo; the problem of learning a concept; the literature found
- MICHELANGELO (verified by search): Rime no. 151 opens "Non ha l'ottimo artista alcun concetto / c'un marmo solo in sé non circonscriva"; Benedetto Varchi lectured on it in March 1547 and
  printed it, with Michelangelo's letter on painting and sculpture, in the Due lezzioni (Florence, Torrentino, 1549; 1550 by modern reckoning). In 3.3: "A record holds all the concepts that
  made it, as the block of marble holds the figure for Michelangelo: …" with my own plain translation and the citation varchi1549. (The dispute between painters and sculptors was Varchi's
  inquiry; the exact printed title of the book is not checked.)
- THE USER'S POSITION: with the known concept, practice and alignment work (the numerics show it); THE problem is to get the new concept from limited data. MY ADDITION: the new concept has two
  sides, its generator on the records and on the response, and the family of the reference density is also open. On "there must be a law": the user's answer — a law behind the data is the only
  hypothesis of physics; without one even the interpolation of Section 2 predicts nothing — accepted; the remaining difference between the two learners is whether the law has to be FOUND.
- NEW DRAFT SUBSECTION 3.5 "Learning a concept" (after the game): the count that matters is not the entries of a matrix; a concept made of concepts already there is C = Σ_α θ_α W_α (Eq. 18),
  W_α the products of the known generators up to a length; the unknowns are the few θ_α; the data that obey the concept are carried to zero by it, and θ is the direction least present in the
  data (least Σ_t |Σ_α θ_α W_α d_t|²). CHECK `check_concept_as_annihilator.py`: a sine at consecutive points, known concept = the shift by one step, θ = least singular vector of the triples:
  frequency 0.703 ± 0.063 from 5 values, ± 0.020 from 8, ± 0.008 from 16 (error 0.05 per value), and θ_0/θ_2 → 1 without being imposed (the operator S² − 2cos(ωh)S + 1 = p² + ω²).
  Prior work cited there: peter2013 (generalised Prony: the polynomial of a KNOWN operator that annihilates a sum of M of its eigenfunctions, from O(M) values) and ramsay2005 (principal
  differential analysis: the linear differential operator that annihilates a set of curves, by least squares; L-splines). Bridge to Section 2 stated: Eq. 3 with the energy of C P in place of
  the energy of the derivatives returns a function that obeys the concept from as many fixed points as the concept has solutions (the L-spline; to be shown, not yet in the SI).
- LITERATURE TO STUDY (the user: "study first"), with what is verified so far:
  (1) Prony 1795 and its descendants (linear prediction, matrix pencil, ESPRIT, MUSIC); the operator view: Peter & Plonka 2013 [abstract read]; Stampfer & Plonka 2020 and Keller 2021
      (generalised shift operators from one-parameter semigroups, the link to linear differential operators) [abstracts seen]; multivariate Prony (Mourrain).
  (2) Principal differential analysis: Ramsay 1996; Ramsay & Silverman 2005 ch. 19, 21; Heckman & Ramsay 2000 (L-splines); Gunning & Hooker 2024 [abstracts/excerpts seen].
  (3) NOT yet searched this round, known to me, to verify: the Koopman generator from data (generator EDMD; identification by the logarithm of the Koopman matrix); SINDy and PDE-FIND
      (sparse regression of the terms of an equation); computer algebra "guessing" of linear differential equations and recurrences for holonomic functions; Hamiltonian learning in quantum
      physics (the generator as a sum of local terms with unknown coefficients, from measurements); inverse spectral and inverse scattering theory (the potential from spectral data).
  OPEN QUESTIONS for the study: scattered (unordered) samples instead of consecutive ones; several variables (commuting generators); coefficients that depend on the position; the two sides of
  a concept (records and response) from one θ; noise in the regressors (the least-squares direction is biased; the evidence should replace it).

## Fourth round of 2026-11-30: Eq. 7 in the direct form; the normal form p² + V(q); the multiscale guide
- Eq. 7 REWRITTEN (user: more direct, with e^{s(p²+ω²)}, F(y, s), F(y_0)): TWO statements in one equation. (i) F(y, s) = e^{s(p²+ω²)} F(y, 0) = F(y, 0): a concept generates a transformation
  with its own parameter, and the functions that obey the concept are those it leaves as they are (this IS Eq. 6 in the form of Lie). (ii) F(y) = e^{(y−y_0)p} F(y_0) with p² = −ω²: how such a
  function is PRODUCED, from one value by the shift. IMPORTANT DISTINCTION told to the user: the exponential of the concept itself does nothing to the functions of the concept; the orbit that
  gives the values of the function is that of the shift restricted to them. So the generators R^k of Eq. 8 implement the SHIFT on the functions of the concept (the companion matrix of the
  concept), not the concept. Learning a concept = finding the operator C that the data obey; R then follows.
- 3.5 (draft) extended: with the coordinate q among the known concepts, the second-order combinations are p² + V(q); every linear second-order equation reduces to it; V constant → sines and
  exponentials, linear → Airy, quadratic → Hermite; ANY function obeys it with V = −F''/F, so the content is that V be simple, and the degree of V orders the concepts. CHECK
  `check_concept_with_potential.py`: Hermite function on a grid, words p², 1, q, q²: (4.91, 0.00, −0.98) against (5, 0, −1) on 31 points; biased to (6.19, 0.00, −1.37) when the error of the
  second difference is of the order of the function (noise in the regressors: the evidence must replace the least direction).
- THE MULTISCALE GUIDE (user's references, verified by search): calogeroeckhaus1987 (authors are Calogero and ECKHAUS, not Degasperis), calogero1991 (What Is Integrability?, pp. 1–62),
  calogero2000 (Calogero, Degasperis, Ji); also Degasperis 2009. In the text: the order in which the products of Eq. 18 are let in follows the expansions on several scales — about a carrier, an
  operator is its expansion in powers of p (transport, dispersion, …). My reading told to the user: the universality of NLS is for weakly NONLINEAR waves; its linear part is the Taylor
  expansion of the dispersion relation, which is what applies to our linear generators; p² + V(q) is also the envelope equation of a wave in a slowly varying medium (the paraxial equation).
- ANSWERS given: (2.1) yes, Eq. 18 with words in the known generators; (2.2) p² + V(q) is Eq. 18 at second order in p with q known; universal only trivially — higher orders are needed for
  functions with more than two independent solutions (two frequencies need the product of two such concepts); (2.3) PDA is least squares for the coefficients of the annihilating operator,
  weak where derivatives of noisy data are needed; (2.4) as above; (2.5) left to search: Koopman generator, SINDy/PDE-FIND, guessing for holonomic functions, Hamiltonian learning, inverse
  spectral theory.

## Fifth round of 2026-11-30: the structure "symmetries + a potential"; the literature summarised
- USER: Eq. 7 now says it — a concept is an abstract object. Proposed structure in N dimensions: the symmetries first (what does not change the information of the record: shifts, rotations,
  in 2-D the affine transformations), plus a part that changes the data, a potential V(q): new knowledge = previous knowledge (the symmetries) + a potential.
- MY ANSWER: (i) the symmetries are the operators of FIRST order in p — every flow of the coordinates acting as a transport of densities, −½(v·p + p·v), changes sign under the adjoint; the
  affine ones are those with v linear in q (in 2-D: two shifts, a rotation, a dilation, two shears); shifts and rotations keep a white background on a grid exactly, the others only with the
  half-divergence term. (ii) p² + V(q) is the pattern of a Hamiltonian: a quadratic form of the symmetry generators, fixed by the symmetry (the free part), plus a potential that holds what is
  specific; in N dimensions g^{ab} p_a p_b + V(q). (iii) CAUTION: the potential is a FUNCTION of N variables; a generic one costs as much as a generic function (the law of Section 2 again), so
  a concept needs V simple — low degree, or depending on few combinations of the coordinates (a central potential), or a sum of terms of few variables each. (iv) The concept p² + V is a
  constraint the data obey, not a transformation applied to the records, so the classification by information (3.2) applies to the generators of the frames, not to it.
- LITERATURE READ AND SUMMARISED in `literature_learning_a_concept.md` (also in the outputs): seven lines of work, what each knows, finds, from how much data, and what none does; the common
  structure (a combination of known operators with few numbers, found as the direction the data carry to zero; the count of data follows the count of numbers); the questions to settle.
  New bib entries, verified at abstract/introduction level, NOT yet cited: qi2019, bairey2019, rudy2017, brunton2016, klus2020, salvy1994. Notable: Qi & Ranard state that for H = p² + V(x) one
  eigenfunction determines V up to a constant, and that the space of local Hamiltonians is polynomial while the space of states is exponential — our argument, in quantum physics.
- NO change to the paper in this round.

## Sixth round of 2026-11-30: the structure agreed; invariants; the Lax pair (discussion only, no change to the paper)
- AGREED STRUCTURE: a bulk of concepts learned by everyone without a teacher (the symmetries and the quadratic form made of them, g^{ab} p_a p_b) and what is specific, a potential V(q), found by
  the maximisation of the evidence (which also deals with the noise). The user: nonlinearity is in V(q); no nonlinear term in the function is needed. My note: the evidence chooses among
  families of potentials and still needs the families to choose from.
- THE USER'S QUESTIONS and my answers are section 6 of `literature_learning_a_concept.md`: (A) what an invariant means for us — the invariant of an orbit is the context and the position on it
  the frame (actions and angles); the invariant quadratic form of a concept makes its generator a symmetry in that metric, hence closed-form alignment; an invariant along the stream is a test
  of a concept and a label-free way to find one; the probability reading of a conserved norm is kept as a speculation. (B) the Lax pair — L the concept, M a generator of frames, dL/ds = [M, L]
  = the frame moves the concept without changing its spectrum; Eq. 7 is the case [p, p² + ω²] = 0; with V(q) the shift moves the potential and a sample is the concept in a frame; the higher
  flows of the hierarchy are non-rigid frames; the Gelfand–Levitan–Marchenko equation is a linear route from data to V.
- New bib entries, not cited: lax1968, ggkm1967. To read: a review of the inverse scattering transform, Gelfand–Levitan, Marchenko, the factorisation method (Infeld & Hull).

## Seventh round of 2026-11-30: "the operator of knowledge" — a first formulation and a first check (no change to the paper)
- Written as section 7 of `literature_learning_a_concept.md`: the operator 𝓛 = g^{ab} p_a p_b + V(q); frames as flows that keep its spectrum, d𝓛/ds_k = [M_k, 𝓛] (the Lax equation); for the
  symmetries of the bulk only the potential moves, so THE BULK SAYS NOTHING OF THE FRAME AND ALIGNMENT IS POSSIBLE ONLY THROUGH THE POTENTIAL; the eigenvalues are the invariants (context), the
  logarithms of the norming constants the angles (frames), c_n → c_n e^{κ_n s} under a shift; the higher flows of a hierarchy give one frame per bound state; the Gelfand–Levitan–Marchenko
  equation is the linear route back from (context, frames) to a potential. Constants of the inverse scattering transform NOT re-checked against a review.
- TWO WAYS for the potential: (a) V the learned law, the same for every sample up to its frame; (b) V the RECORD itself, 𝓛_z = −h² D² − z, as in the inverse scattering transform: its
  eigenvalues are invariants of the record under rigid motions in ANY dimension (unitary equivalence), its bound states sit on the structures. Nothing learned, only the bulk used.
- CHECK of (b), `check_record_as_potential.py`: one bump (E = 50, background 1): position from the centre of the ground state, rms error 0.85 px (h² = 20), 0.94 (50), 1.25 (100), against 0.90
  for the matched filter WITH the true footprint and 11–13 for the centre of z²; the lowest eigenvalue spreads by 17–21% over the records. Two bumps (E = 100, 50): the two lowest states sit
  one on each bump in 98% of the records, positions to 0.60 and 0.94 px. LIMITS: positive bumps only; the scale h to be chosen; shallow states made by the background (the 2% failures); 1-D.
- SUGGESTION put to the user: the first step of the game (alignment with the known concepts) might need no reference density — the bulk with the record as its potential gives frames and
  invariants directly; the new concept would relate them to the response. Not derived.
- To verify: signal analysis with the signal as a Schrödinger potential; the nonlinear Fourier transform in optical communication; Gerbeau & Lombardi (approximated Lax pairs); a review of the
  inverse scattering transform for the constants; the factorisation method.

## Eighth round of 2026-11-30: NEW SUBSECTION 3.5 "Learning the operator of knowledge" — WORKING DRAFT for the user's pass through the equations
The earlier draft "Learning a concept" is in archive/games_subsection_learning_a_concept_2026-11-30.tex; its content is kept as "the second way". Equation numbers: operator 18, filter 19,
ground 20, Lax 21, record as potential 22, the law 23, χ 24, its variance 25.
- THE OPERATOR (Eq. 18): 𝓛 = −b² g^{ab} p_a p_b + V(q), p_a = ∂/∂q_a, on the functions of the coordinates q of a frame; first term the same for every learner, the potential what is specific.
- WHERE IT COMES FROM (Eqs. 19, 20) — DERIVED 2026-11-30, new: 𝓛 is the GENERATOR OF THE EVIDENCE OF A STREAM. The frame persists (a random step of variance 2 b² g dτ), the record multiplies
  the probability of each frame by e^{ℓ(q) dτ}; the unnormalised probability of the frame obeys ∂π/∂τ = −𝓛 π with V = −ℓ. So the bulk IS the temporal continuity of the frame and the potential
  IS what the record says of its frame. For a record that lasts: π → e^{−λ_0 τ} ψ_0; ψ_0 = the posterior of the frame given the past; ψ_0² = the posterior given past and future; −λ_0 = the
  evidence per unit time ("how well the record agrees with what the learner knows"). This gives the probability reading of the squared eigenfunction that I had called a speculation — it holds
  for this diffusion form, not as a postulate. References to verify before citing: Feynman–Kac; the filtering equation of Zakai; (the relation to the ground state is standard in the
  path-integral literature).
- FRAMES AND INVARIANTS (Eq. 21): 𝓛(s) = e^{sM} 𝓛 e^{−sM}, d𝓛/ds = [M, 𝓛(s)] (Lax; lax1968, ggkm1967 cited); only the potential moves; the eigenvalues are the invariants, the places of the
  eigenfunctions the frames.
- THE POTENTIAL IN TWO WAYS: (first, studied first) the record itself, 𝓛_z = −b² g p p − z (Eq. 22; ggkm1967, laleg2013 = semi-classical signal analysis, verified: the signal as a Schrödinger
  potential, used for representation and denoising); (second) a law to be found, V = Σ θ_α W_α (Eq. 23; calogero refs, peter2013, ramsay2005, qi2019, bairey2019 now cited).
- THE RECORD AS THE POTENTIAL, FIRST ORDER IN THE BACKGROUND (Eqs. 24, 25) — DERIVED and CHECKED: δ⟨q⟩ = ∫χ e, χ = 2ψ_0 Σ_{m>0} ⟨ψ_m|q|ψ_0⟩ψ_m/(λ_m − λ_0); the identity ∫χ(−∂z̄) = 1;
  variance σ²∫χ² ≥ σ²/∫(∂z̄)² (Schwarz; = the bound of a filter matched to the structure), equality when χ ∝ ∂z̄, which the scale b sets; δλ_0 = −∫ψ_0² e. `check_operator_first_order.py`:
  identity 0.98–0.99; predicted rms 0.81 / 0.87 / 1.14 px for b² = 20 / 50 / 100 (simulated 0.85 / 0.94 / 1.25; bound 0.81); overlap of χ with ∂z̄ 0.99 / 0.93 / 0.71; eigenvalue spread
  predicted 0.18 / 0.20 / 0.23 (simulated 0.17 / 0.19 / 0.21).
- THE FIRST STEP OF THE GAME with the record as potential: no reference density to learn; frames = centres of the lowest eigenfunctions, invariants = their eigenvalues; b and the number of
  eigenfunctions to be chosen (the evidence −λ_0 proposed; NOT shown).
- THE NEW CONCEPT: stated only — the law that ties frames, invariants and response; to be developed.
- SI S5: new paragraphs with the derivation of Eq. 19–20, the first-order theory and the two checks; the two earlier checks renamed "the potential as a law".
- OPEN in this draft: structures of either sign; the choice of b; several dimensions and rotations (stated, not checked); what the eigenvalue is as "context" when the amplitude varies; the
  whole of the second step.

## Ninth round of 2026-11-30: 3.1 and 3.5 revised after the user's first pass (equation numbers changed: walk 18, recursion 19, step 20, operator 21, match 22, ground 23, Lax 24,
## record as potential 25, the law 26, χ 27, its variance 28)
- 3.1 (user): Eq. 7 is now F(y_0 + s) = e^{sp} F(y_0) = a cos ωs + b sin ωs with p = ±iω from p² + ω² = 0; "two things were needed: the generator of the shifts, common to all functions, and
  the relation p² + ω² = 0, which is this one". The e^{s(p²+ω²)} identity is out of the text.
- 3.5 REBUILT FROM THE EVIDENCE OF THE STREAM, sample by sample (user: no "short time", define every object, derive in the main text):
  Eq. 18 the frames of a stream: s_k(t+1) = s_k(t) + ξ_k(t), ⟨ξ⟩ = 0, ⟨ξ_k ξ_l⟩ = 2 D^{kl}. D^{kl} is HALF THE SECOND MOMENT OF THE STEP, a property of the stream — it is NOT one of the metrics
  of Eq. 9 (the old "b² g^{ab}" is gone). D = 0: the frame never changes; D large: independent frames, as in Eq. 13. THIS is what "persistence" meant: the frame itself, up to the step.
  Eq. 19 the rule of Bayes for π_t(s) = p(z_1..z_t, s(t) = s): π_{t+1}(s) = p(z_{t+1}|s) ∫dξ p_ξ(ξ) π_t(s − ξ); the evidence of the stream = ln ∫π_t ds (it replaces the practice sum of Eq. 15,
  whose samples were taken one by one; training is unchanged).
  Eq. 20 the step as an exponential: ∫ p_ξ e^{−ξ·p} π = e^{D^{kl} p_k p_l} π, p_k = ∂/∂s_k, exact for a Gaussian step.
  Eq. 21 THE OPERATOR: π_{t+1} = e^{ℓ_{t+1}(s)} e^{D p p} π_t ≃ e^{−𝓛_{t+1}} π_t, 𝓛_t = −D^{kl} p_k p_l − ℓ_t(s), ℓ_t(s) = ln p(z_t|s). First form EXACT; the joining of the two exponentials
  drops the commutator (one sample changes the probability by little). "The form of Lie for a probability: the rule of Bayes is the composition of exponentials, and the logarithm of a
  probability is its generator."
  THE COORDINATE: the "q" of the first draft WAS the frame; the text now uses s throughout 3.5 (a global rename s → q is possible if the user prefers the pair p, q).
  ITS TWO TERMS, anchored: the first is made of the p_k, which act on the probability of the frame as the Q^k act on the records; second order because the step has no direction (a drift adds
  −v_k p_k); independent of s; it SPREADS the probability — knowledge of the frame is LOST at the rate D (so it is NOT "concepts that keep the information intact": told to the user).
  Examples: D p² on a line; D(p_1² + p_2²) + D_θ p_θ² for an image. The second, Eq. 22: ℓ_t(s) = (1/σ²) Σ_i z_{t,i} (e^{s·Q} z̄)_i + const (white Gaussian background, symmetries, known reference
  record) = the MATCH; knowledge of the frame is GAINED. In the terms of 3.2 on the probability of the frame: first order = symmetry, the potential = gain, second order = loss.
  Eq. 23 "records that say the same": π_t → e^{−λ_0 t} ψ_0; posterior given the records before = ψ_0; given before and after = ψ_0²; −λ_0 = evidence for each sample; "the structure that
  Schrödinger found for a diffusion and set beside the wave function [schrodinger1931, verified]; here it is the rule of Bayes".
  Eq. 24 Lax, with the parameter of the transformation now called a.
  Eq. 25 THE RECORD AS THE POTENTIAL now DERIVED as a case of Eq. 22: the learner takes the structure for a point of height c, ℓ(s) = c z(s)/σ², 𝓛_z = (c/σ²)(−b² p² − z(s)), b² = D σ²/c.
  Eqs. 27–28 unchanged in content, in the variable s. "The evidence is the natural judge of b … still to be shown."
- TOLD THE USER on "a generalisation of quantum mechanics": it is the same mathematics in its diffusive (imaginary-time) form, where the square is a theorem (forward × backward) and not a
  postulate; Schrödinger 1931 noticed it; what is ours is what the terms ARE (continuity of the frame; the match; the evidence per sample) and their use.
- SI S5: the paragraph "The operator of knowledge" rewritten to match (exact recursion, the series of the step, the commutator dropped, forward and backward).

## Tenth round (2026-12-01): the user's second pass on 3.1 and 3.5
- Eq. 7 has BOTH views again: e^{s(p²+ω²)} F(y) = F(y) (what the concept is: the transformation that moves every function except its own) and F(y_0 + s) = e^{sp} F(y_0) = a cos ωs + b sin ωs
  with p = ±iω (how its functions are produced).
- Eq. 18: "small" removed from the step (the theory holds for a Gaussian step of any size). The sentence on D rewritten: the records of Eq. 15 are independent; Eq. 18 adds a MEMORY that ties
  each frame to the one before, and D^{kl} says how loosely.
- Eq. 19 written with every conditional: p(z_{1:t+1}, s_{t+1}) = ∫ds_t p(z_{t+1} | s_{t+1}, s_t, z_{1:t}) p(s_{t+1} | s_t, z_{1:t}) p(z_{1:t}, s_t) = p(z_{t+1} | s_{t+1}) ∫ds_t p_ξ(s_{t+1} − s_t)
  p(z_{1:t}, s_t); then π_t(s) ≡ p(z_{1:t}, s_t = s), the evidence ln p(z_{1:t}) = ln ∫π_t, the posterior p(s_t | z_{1:t}) = π_t/∫π_t.
- The record is kept in the notation: ℓ(z_t, s) = ln p(z_t | s), p(z_t | s) = e^{ℓ(z_t, s)}.
- SIGN CHANGED (user): 𝓛_t = D^{kl} p_k p_l + ℓ(z_t, s), π_{t+1} = e^{ℓ} e^{Dpp} π_t ≃ e^{𝓛_{t+1}} π_t. λ_0 is now the LARGEST eigenvalue, ψ_0 the LEADING eigenfunction, λ_0 the evidence per
  sample; the record as potential is 𝓛_z = (c/σ²)(b² p² + z); in χ the denominators are λ_0 − λ_m and δλ_0 = +∫ψ_0² e. The Hamiltonian form is noted once: −𝓛 = −Dpp + V with V = −ℓ.
- WHY THE JOINING IS NOT EXACT (the user asked): ℓ is a function of s and p_k the derivative in s_k, so [p_k, ℓ] = ∂ℓ/∂s_k ≠ 0 — as a potential and a momentum; e^{ℓ} e^{Dpp} =
  e^{Dpp + ℓ + ½[ℓ, Dpp] + …}, with [ℓ, D^{kl} p_k p_l] = −D^{kl}(∂_k∂_lℓ) − 2D^{kl}(∂_kℓ) p_l, small when ℓ changes little over the length of a step. Now written in the text. In the SI:
  nothing needs the joining — the exact operator of one sample 𝓣 = e^{ℓ} e^{Dpp} has the same statements, with the leading eigenfunctions of 𝓣 and of its adjoint.

## DONE 2026-12-01 (late): 3.5 with the EXACT operator, practice and training in one evidence — for the user's line-by-line pass
Equation numbers now: walk 18, recursion 19, step 20, operator 21, sample with response 22, match 23, records that say the same 24, derivative of the evidence 25, Lax 26, record as
potential 27, the law 28, χ 29, its variance 30.
- Eq. 21 (EXACT): π_{t+1} = 𝓣_{t+1} π_t, 𝓣_t = e^{ℓ(z_t, s)} e^{D^{kl} p_k p_l}, p(z_{1:t}) = ∫ds 𝓣_t ⋯ 𝓣_1 π_0. The two exponentials are NOT joined: [p_k, ℓ] = ∂ℓ/∂s_k, "as a potential and a
  momentum"; the product is kept and the order of the samples matters. 𝓣_t is "the operator of knowledge of sample t".
- NEW paragraph "Practice and training", Eq. 22: a sample with a response has ℓ(z_t, F_t, s) = ln p(z_t|s) + ln p_η(F_t − e^{s·R} c), s gathering the positions on all the orbits of Eq. 11; the
  evidence of ALL the data is the last of Eq. 21; for samples that do not follow each other the step is replaced by the prior of the frame and the sum of Eq. 15 is recovered (SI).
- "Its two factors" (was "two terms"): the step (a loss), the record (a gain; Eq. 23 the match), a drift (a symmetry).
- Eq. 24 EXACT for records that say the same: 𝓢 = e^{−ℓ/2} 𝓣 e^{ℓ/2} = e^{ℓ/2} e^{Dpp} e^{ℓ/2}; 𝓢ψ_n = e^{λ_n}ψ_n; p(z_{1:t}) ∝ e^{λ_0 t}; p(s_t | z_{1:t}) ∝ e^{ℓ/2}ψ_0; p(s_t | all) = ψ_0².
  Eq. 25: ∂λ_0/∂θ = ∫ψ_0² ∂ℓ/∂θ ds (Hellmann–Feynman) = the stationarity of the game. 𝓛 = Dpp + ℓ only as the leading term ("when each sample changes the probability by little").
- Eq. 26 Lax for 𝓢. Eq. 27 the record as potential: 𝓢_z = e^{γz/2} e^{Dp²} e^{γz/2} = 1 + γ(b²p² + z) + …, γ = c/σ², b² = D/γ; TWO numbers now, γ and b. Eq. 28: ℓ = Σθ_αW_α.
- Eqs. 29–30 REDONE for 𝓢: χ = γψ_0 Σ_{m>0} coth((λ_0 − λ_m)/2) ⟨ψ_m|s|ψ_0⟩ψ_m; δλ_0 = γ∫ψ_0² e; identity and bound as before; variance of the invariant γ²σ²∫ψ_0⁴.
- CHECKS rerun with 𝓢 (`check_operator_first_order.py`, `check_record_as_potential.py`, `check_exact_operator.py`): (D, γ) = (2, 0.1): rms first order 0.81, simulated 0.86, bound 0.81,
  overlap 0.99, spread of λ_0 0.029 / 0.029; (5, 0.1): 0.86 / 0.90; (10, 0.1): 1.13 / 1.27 (4 records of 1000 off by > 5 px); (20, 1): 0.87 / 3.32 — ONE record of 1000 read on a spike of
  the background, 1.05 without it: with γ of order one the first order fails (stated in the text). Two structures (5, 0.1): 98% / 98%, 0.60 and 0.90 px. Exact vs joined: see the previous
  entry (1e-15 against up to 0.31).
- SI S5: paragraphs "The operator of knowledge" (product rule; the step; a sample that does not follow), "Records that say the same" (φ_t = e^{−ℓ/2}π_t; forward and backward; the derivative;
  the commutator; the check against the rule of Bayes), "to the first order" (coth, with the table), "simulated".
- STILL STATED, NOT SHOWN: that the evidence chooses γ and b; the second step in this formulation (the term of the response with the positions of the new concept); records that do NOT say
  the same (the product of different operators along a real stream); structures of either sign; several dimensions.

## Round of 2026-12-01 (morning): the user's line-by-line pass, first part
SECTION 2
- The sentence on networks: "In the networks of practice, the foundation models among them, the same exponent … is found when the number of parameters is varied in place of the number of
  samples [sharma2022, bahri2024], as if the parameters carry the equivalent information of fixed points."
- NEW PANEL (c) of Fig. 1, "the pace asked and the pace sustained": by the law each doubling of what is kept adds one bit of complexity; band = doubling every 4 to 8 months (the number of
  parameters of language models after 2016–18, sevilla2022 quoting their 2021 study) = 1.5 to 3 bits a year; line = Moore, 0.5 bit a year. Text: "the field has asked for more than that pace:
  the compute of the largest trainings doubled every 3.4 months from 2012 to 2018 [amodei2018], and the parameters of language models every 4 to 8 months … The difference is made up by
  building larger machines." CORRECTIONS to the user's recollection: OpenAI's 3.4 months is COMPUTE, not parameters; the parameter figure is Sevilla et al.'s. I plotted bits of complexity
  ΣN, not N/ν, which would need the accuracy to be fixed. ASSUMPTION stated in the text: the parameters as carriers of the fixed points. Both references verified (bib comments).
SECTION 3
- Eq. 11 CHANGED (user: the response must depend on the context): F_o = (e^{s_k R^k})_o^{o'} c_{o'}^j z̄_j(x̃) + η_o — the SAME frame s_k as the record, and c carrying the record in the
  reference frame into the channels of the response; "the new concept is c and the R^k". (The user wrote F = e^{sR} A with A = z̄; c is needed for the indices to close and so that the
  response does not vanish in the reference frame; R = 0 gives a response that does not depend on the frame.) The positions s' and the generators Q' of the earlier draft are gone.
  Eq. 12 the answer: F̂ = ∫ds∫dz̄ p(z̄, s | z) e^{s·R} c z̄. Eq. 14: p(z, F, z̄, s) = p_e(z − e^{s·Q} z̄) p_η(F − e^{s·R} c z̄) p̄(z̄) p(s), unknowns θ = (c, R^k, p̄); "the integral over the frame and
  the record in the reference frame is what ties record and response". Eq. 15 unchanged: first step = its maximisation in p̄ on the records, second in c and R on the pairs.
- 3.5: "Both factors … are exponentials" dropped. Eq. 20 made explicit: π_t is a FUNCTION of the frame; in the integral it is taken at s_t = s_{t+1} − ξ; with s ≡ s_{t+1}:
  ∫ds_t p_ξ(s − s_t) π_t(s_t) = ∫dξ p_ξ(ξ) π_t(s − ξ) = … = e^{Dpp} π_t(s) (no new definition of π_t was needed).
  "Its two factors" trimmed (no orbit, no drift): the factor with the p_k does not depend on s; examples; "it is a diffusion"; the other factor: Eq. 23 now GENERAL,
  ℓ(z_t, s) = ln ∫dz̄ p̄(z̄) p_e(z_t − e^{s·Q} z̄), "the logarithm of the probability that the record is a record of the reference frame carried to the frame s, plus a background"; it gathers the
  probability; a gain / a loss. The Gaussian "match" is gone from the text.
  𝓣_t everywhere for the operator of a sample; 𝓣_t = 𝓣 stated where the records say the same.
  "Practice and training" MOVED after the record as the potential, with Eq. 29 (was 22): ℓ(z_t, F_t, s) = ln ∫dz̄ p̄(z̄) p_e(z_t − e^{s·Q} z̄) p_η(F_t − e^{s·R} c z̄).
  The record as the potential: the height of the point is now u (γ = u/σ²), c being taken by the response.
- OPEN after this round: (i) c has as many entries as the record for each channel — it acts in effect on the few directions in which z̄ changes with the context, which has to be said and
  used; (ii) a new concept with a parameter that the record does not show cannot be answered for a new record — the present Eq. 11 ties it to the frame of the record; (iii) the SI section
  S5 still has the earlier-notation derivations for training.

## Round of 2026-12-01 (second): the user's pass, continued. Equation numbers in 3.5 now: walk 18, recursion 19, step 20, operator 21, ℓ 22, symmetric form 23, the held record 24,
## derivative 25, Lax 26, record as potential 27, the law 28, χ 29, its variance 30, sample with response 31.
- FIG. 1 has TWO panels: (a) the cost of accuracy, (b) the pace asked and the pace sustained. The simulations of the law are SI Fig. S1 (fig_law_simulations.pdf, same script), referred to
  from the main text as "SI, Fig. S1"; the paragraph on the simulations stays in the main text.
- Eq. 11 WITHOUT c (user): F_o = (e^{s_k R^k})_o^j z̄_j(x̃) + η_o. Text: "(e^{s_k R^k})_o^j is their exponential written from the records to the channels of the response, as (e^{s_k Q^k})_i^j
  is written from the records to the records; in the reference frame, s = 0, it is what carries the record into the response". So the map from record to response is INSIDE the matrix (the
  operator written between two spaces); it is still to be learned. c removed from Eqs. 12, 14, 31 and the text; θ = (R^k, p̄).
- NAME (user): 𝓣_t is "the operator of the evidence"; subsection 3.5 is "The evidence as a concept" (the user proposed "Learning the concept of evidence"; I chose the shorter form since
  the evidence is not learned — to confirm). Opening: "The evidence is itself a concept, and it can be written in the way of Lie, as what an operator generates. This is the rule of Bayes
  seen from its generators. Eqs. 13 to 15 do not need it, but it shows what the concepts do to what is known of a frame."
- After Eq. 21: "Written out, the evidence is a sum over the paths of the frame, each weighted by its steps and by the records along it." (the path-integral reading, one sentence).
- Eq. 20: "for any other step the exponent is the generating function of its cumulants, ln⟨e^{−ξ·p}⟩, of which D^{kl} p_k p_l is the term of the second order" — the formulation does NOT
  need a Gaussian step.
- "Records that say the same" → "A RECORD THAT IS HELD": ℓ(z_t, s) = ℓ(s) for every sample from t = 1 to T, as for a record that does not change. NEW Eq. 23 shows the steps
  𝓢 = e^{−ℓ/2} 𝓣 e^{ℓ/2} = e^{−ℓ/2} e^{ℓ} e^{Dpp} e^{ℓ/2} = e^{ℓ/2} e^{Dpp} e^{ℓ/2}. Stated: each factor of 𝓣 is its own adjoint, the product is NOT (they do not commute), 𝓢 is, and 𝓣 has
  the same eigenvalues, therefore real and positive (the user had taken 𝓣 itself for Hermitian). Eq. 24: p(z_{1:t}) ∝ e^{λ_0 t}; p(s_t | z_{1:t}) ∝ e^{ℓ/2} ψ_0 (records UP TO the sample);
  p(s_t | z_{1:T}) = ψ_0² (ALL the records of the stretch) — "the two are different".
- TOLD THE USER, not in the text: (i) cases beyond the Gaussian step to keep in mind — jumps and cuts (heavy tails; a reset of the frame), inertia (the velocity of the frame as part of
  the frame), a step that depends on the frame, frames on a group that does not commute; (ii) the product of Eq. 21 is the discrete form of the formula of Feynman and Kac; with records
  that change it is the partition function of a DIRECTED POLYMER in a random potential (the logarithms ℓ of the successive records), and its logarithm obeys the Kardar–Parisi–Zhang
  equation (π = e^h) — a literature the user knows from spin glasses; to read and verify before anything is cited.

## LITERATURE ON THE OPERATOR OF THE EVIDENCE (2026-12-01) — the full account is `literature_evidence_operator.md`; the paper is NOT changed
THE DICTIONARY (exact): our Eq. 21 with records that change is the STOCHASTIC HEAT EQUATION with a multiplicative potential = the partition function of a DIRECTED POLYMER IN A RANDOM
MEDIUM (path = the frame, elastic energy = the step D, potential = −ℓ) = KPZ for h = ln π (Cole–Hopf). Our log-evidence = the polymer's free energy; our posterior = its Gibbs measure.
WHAT IS KNOWN: (1) one frame parameter: free-energy fluctuations ~ t^{1/3} (Tracy–Widom), path wandering ~ t^{2/3}; solved by replicas → the Lieb–Liniger model = the QUANTUM NONLINEAR
SCHRÖDINGER equation, Bethe ansatz, bound states = quantum solitons. (2) WEAK / STRONG DISORDER: with 1 or 2 frame parameters the posterior always localises on a long stream, EVEN ON
PURE BACKGROUND (the game "finds" a path in noise — the effect we met three times); with ≥ 3 a transition at a critical strength. (3) The record that is held = the TILTED GENERATOR of
large deviations (Chetrite & Touchette 2015): leading eigenvalue = scaled cumulant generating function = our λ_0; left × right eigenfunction = the conditioned ("driven") process; the
Doob transform is a gauge transformation = our 𝓢; a variational formula for λ_0 = our self-consistent evidence; link to optimal control.
(4) OUR Eq. 27 EXISTS: Kim & Lamacraft, "The planted directed polymer: inferring a random walk from noisy images", PRE 111, 024135 (2025) — READ IN FULL: images = white noise + a POINT
at the walker; likelihood = exp(image read at the position × ε/σ²); teacher/student, Nishimori condition; ONE dimension: NO transition, error finite at any signal strength, a plateau
time ~ σ⁴ν/(ε_S ε_T³); tree: first-order transition at ε/σ = √(2 ln k); a transition expected for ≥ 3 dimensions. Agrees with our "no threshold" for one shift. They have no shape, no
learning of the structure, no generators beyond position, no response. Also Gerbino et al. 2025 (chaotic systems under Bayesian monitoring; transition in the posterior's entropy) and a
2026 preprint on Bayesian monitoring of a diffusing particle: the line is active NOW.
(5) THE LAX PAIR IS ALREADY THERE: the weak-noise (saddle-point) theory of KPZ gives the {P, Q} system, dQ/dt = Q'' + 2gPQ², −dP/dt = P'' + 2gP²Q, "a cousin of the nonlinear
Schrödinger equation" with a Lax pair, solved by inverse scattering (Krajenbrink & Le Doussal, PRL 127, 064101 (2021)). In our words Q = the forward probability, P = the backward
factor, PQ = the posterior, and the potential ∝ PQ: a potential fixed self-consistently by the posterior it produces. Whether our game's closure is of this class is OPEN — the thing
to work on if the user wants "the concept from a Lax pair".
(6) KOOPMAN / ARNOLDI: Koopman (observables) and Perron–Frobenius (probabilities) are adjoint; DMD/Arnoldi approximate the first; our operator is the second, WEIGHTED by the record (a
Ruelle-type transfer operator). The two "emergences of eigenvalues" differ: in the linear game it is the random-matrix transition in M/B; in Eq. 24 it is the localisation of the
posterior — a true phase transition only from three frame parameters on.
New bib entries (not cited): kpz1986, kim2025, krajenbrink2021, chetrite2015, zdeborova2016, calabrese2010, derridaspohn1988, gerbino2025.
PROPOSED USE: cite kim2025 at Eq. 27, KPZ/polymer at the sum over paths, chetrite2015 at Eq. 24, zdeborova2016 where right/wrong model is discussed; use the driven process, the plateau
time, the expected threshold in ≥ 3 frame parameters; explore the P, Q closure. UNREAD (from memory): Feynman–Kac, Zakai, Donsker–Varadhan, Ruelle, Kappen, Todorov, Mézard–Parisi,
Halpin-Healy–Zhang, BBP, Offer 2018, Yuille–Coughlan 2000, Agaskar–Lu 2015.

## MANUSCRIPT CHANGED WITH THE PHYSICS LITERATURE (2026-12-01, last) — main 19 pages, SI 15
Equation numbers in 3.5 now: walk 18, recursion 19, step 20, operator 21, ℓ 22, symmetric form 23, the held record 24, THE WALK GIVEN THE RECORDS 25 (new), derivative 26, Lax 27,
record as potential 28, the law 29, χ 30, its variance 31, sample with response 32.
- After Eq. 21, three names for the sum over paths: Feynman–Kac [kac1949]; filtering [zakai1969]; the directed polymer in a random medium and KPZ [kpz1986], studied by replicas
  [parisi1990, mezardparisi1991].
- Eq. 24: 𝓢 is the tilted operator of large deviations, λ_0 the generating function of the cumulants of ℓ along the walk [chetrite2015]. NEW Eq. 25, the walk of the frame given all the
  records: p(s_{t+1} | s_t, z_{1:T}) = e^{−λ_0} ψ_0(s_{t+1}) 𝓢(s_{t+1}, s_t)/ψ_0(s_t), stationary law ψ_0² (SI: proof; drift 2D∇ln ψ_0 for a small step).
- Eq. 28 (record as potential): the planted directed polymer [kim2025]; one frame parameter: no threshold; ≥ 3: a threshold expected [zygouras2024]; right model → no glassy phase
  [zdeborova2016]; background alone gathers the probability with one or two frame parameters ("what a learner has to guard against").
- "The new concept": the potential is found from the posterior it produces; the Lax pair of the most-probable-potential problem of KPZ [krajenbrink2021]; whether the closure of Eq. 26 is
  of this kind is OPEN and "the next thing to be developed".
- New verified bib entries: kac1949, zakai1969, mezardparisi1991, parisi1990, zygouras2024 (plus those of the previous entry). Level of reading: Kim & Lamacraft in full; all others at
  abstract / introduction level (stated in each bib comment).
- NOT done: reading the long reviews through; Kappen, Todorov, Ruelle, Donsker–Varadhan, Yuille–Coughlan, Offer, Agaskar–Lu remain from memory and are not cited.

## READING IN FULL, continued (2026-12-01, late) — the manuscript is NOT changed by this entry
READ IN FULL since the last entry (notes in `literature_evidence_operator.md`, sections 5c, 6b, 6c):
- Gerbino, Giachetti, Le Doussal & De Luca 2026, "Bayesian monitoring of a diffusive particle in one dimension" (arXiv:2609.28655, with supplement) [gerbino2026]: our Eq. 21 for one frame
  parameter. The strength of the noise in the stochastic heat equation IS the information of one round of measurements, a KL divergence. The Shannon entropy of the posterior saturates at
  1 + γ_E + ln 2 − ln c: no threshold. If the information per sample decays as t^{−α} the frame is lost for α > 1/2. The average over records that hold the structure = the average over
  background alone weighted by the evidence (replicas at n → 1).
- Krajenbrink & Le Doussal 2022 (PRE 105, 054142, arXiv:2107.13497, with supplement) [krajenbrink2022]: the {P, Q} system with Q fixed at the start and P at the end; the Lax pair written
  out; scattering data evolve as the heat equation forwards and backwards; the solution is built from two linear heat solutions; solitons for attraction; the x-equation of the Lax pair is
  a Schrödinger equation whose POTENTIAL IS THE PRODUCT PQ.
NEW RESULT FOLLOWING FROM THE READING (derived and checked; `check_selfconsistent_potential.py`): with Eq. 26 (∂λ_0/∂ℓ(s) = ψ_0(s)²), a potential that is free with a quadratic cost,
maximise λ_0[ℓ] − (1/2g)∫ℓ², satisfies ℓ = g ψ_0² and D ψ_0'' + g ψ_0³ = λ_0 ψ_0: the stationary NONLINEAR SCHRÖDINGER equation; the solution is the soliton ψ_0 = √(κ/2)/cosh(κ(s − s_0)),
κ = g/4D, λ_0 = g²/16D (numerics: λ_0 = 1.0005 / 0.5001 / 4.008 against 1 / 0.5 / 4; ψ_0 within 1e-3 of the soliton). So "the concept from a Lax pair" holds exactly for a potential that
is a free field with a Gaussian prior; its time-dependent form is the {P, Q} system. OPEN: whether it survives when the potential is tied to the records through a model.
NOT YET READ IN FULL: Chetrite & Touchette 2015; Zdeborová & Krzakala 2016; Zygouras 2024; Calabrese et al. 2010; KPZ 1986; Parisi 1990; Mézard & Parisi 1991; Zakai 1969; Kac 1949;
Gerbino et al. 2025; the 2021 Letter of Krajenbrink & Le Doussal (download refused by the host).

## MANUSCRIPT CHANGED (2026-12-01, last of the day): the soliton, and the results in one, two and three frame parameters — main 19 pages, SI 15
- NEW paragraph in 3.5, "A potential found from the evidence", with NEW Eq. 34 (eq:G-nls): by Eq. 26, δλ_0/δℓ(s) = ψ_0(s)²; a free potential with a quadratic cost, maximising
  λ_0[ℓ] − (1/2g)∫ℓ², is ℓ = gψ_0², and D ψ_0'' + gψ_0³ = λ_0ψ_0 with the soliton ψ_0 = √(κ/2)/cosh κ(s − s_0), κ = g/4D, λ_0 = g²/16D; when the potential changes from sample to sample
  the same closure is the most probable history of KPZ, with a Lax pair [krajenbrink2021, krajenbrink2022]; "a potential found from the evidence under a Gaussian prior is a soliton, and
  its equation is integrable"; open: the game, where the potential is tied to the records through a model. SI S5: the derivation and `check_selfconsistent_potential.py`.
- The record as the potential (Eq. 28), results now stated: ONE frame parameter — followed at any strength, no threshold [kim2025]; what a sample brings is a KL divergence; constant
  → the entropy of the posterior settles at a universal value; decaying faster than t^{−1/2} → the frame is lost [gerbino2026]. TWO — a learner with the true model still follows, over a
  length exponential in the weakness of the structure; THREE — a threshold [jin2022, mcculloch2026, zygouras2024]. A learner that takes too much (γ > u/σ²) is sharp and wrong from two
  parameters on; one that takes too little, with three, spreads [mcculloch2026]. The true model is the best to assume and has no glassy phase [zdeborova2016]; a learner that tries
  values can tell from its posterior when the frame is followed [mcculloch2026]. The γ = 1 failure is now named in the text as the overconfident learner.
- READ IN FULL so far: Kim & Lamacraft 2025; Gerbino et al. 2026; Krajenbrink & Le Doussal 2022; McCulloch & Nahum 2026. New bib: mcculloch2026, jin2022 (abstract), krajenbrink2022,
  gerbino2026. STILL NOT READ IN FULL: Chetrite & Touchette 2015; Zdeborová & Krzakala 2016; Zygouras 2024; Calabrese et al. 2010; KPZ 1986; Parisi 1990; Mézard & Parisi 1991; Zakai 1969;
  Kac 1949; Gerbino et al. 2025; Jin & Martin 2022; the 2021 Letter of Krajenbrink & Le Doussal (arXiv:2103.17215 — the link the user gave, 2107.13497, is the companion, which IS read);
  Junk & Lacoin's rigorous papers; Offer 2018; Yuille & Coughlan 2000; Nahum & Jacobsen 2025.
- TOLD THE USER on "why so many connections": the structure is forced — a hidden variable that persists plus the rule of Bayes is a sum over paths weighted by a potential, and every
  field that has such a sum (polymers, growth, filtering, quantum mechanics in imaginary time) has met the same mathematics; the connections show the formulation is the natural one,
  they do not by themselves show that our specific claims (learning the structure, the second step) hold.

## THE LETTER READ IN FULL (2026-12-01; PDF from the user) — and the digest of all findings
- Krajenbrink & Le Doussal 2021 (PRL 127, 064101; arXiv:2103.17215v3), Letter + 30 pages of supplement: READ IN FULL; notes in `literature_evidence_operator.md` section 6a'.
  Key facts: the question is the probability that a white background alone gives the log-evidence H; the action has a QUADRATIC cost on the noise, Φ(H) = ∫∫h̃² with h̃ = gPQ; the
  {P, Q} system is the nonlinear Schrödinger equation in imaginary time (their note [70]); the Lax pair is the Dirac system of Zakharov and Shabat with P and Q as its two potentials
  (my earlier "the potential is the product" was loose — corrected in the manuscript and the note); solution by Fredholm determinants on two linear heat solutions, gPQ = ∂²ln Det(1 +
  gBA); solitons = finite rank; the standing soliton gPQ = κ²/cosh²(κx), Q = κe^{κ²t}/cosh(κx) IS our Eq. 34; it appears spontaneously above a critical H and gives the right tail
  Φ ~ (4/3)H^{3/2}; the point start reduces to the linear Hopf–Ivanov equation (a random walk that stays on one side); rate function −Li_{5/2}(−z)/√(4π).
- MANUSCRIPT (paragraph "A potential found from the evidence"): now says the pair is the nonlinear Schrödinger equation in imaginary time with the Lax pair of Zakharov and Shabat, in
  which the two solutions are the two potentials; that Eq. 34 is its soliton at rest; and that the same soliton is the most probable way for a background alone to give a large
  evidence, with probability falling as the exponential of the power 3/2 of that evidence [krajenbrink2021].
- `literature_evidence_operator.md` now OPENS with section 0, "All the findings in one page" (A–H): what the operator is; the held record; how well a frame is followed for d = 1, 2,
  3, trees, chaos; the protection of the true model; background alone; where NLS and the Lax pair are; Koopman; what none of the literature has.
- READ IN FULL so far: kim2025, gerbino2026, krajenbrink2021, krajenbrink2022, mcculloch2026. Still at abstract level: chetrite2015, zdeborova2016, zygouras2024, calabrese2010,
  kpz1986, parisi1990, mezardparisi1991, zakai1969, kac1949, gerbino2025, jin2022; unread: Junk & Lacoin, Offer, Yuille & Coughlan, Nahum & Jacobsen.

## Section 1 gets the paragraph on the connections; one more paper read in full (2026-12-01)
- NEW last paragraph of Section 1 (user's request; to be sharpened in the introduction): "The problem has been met before, under other names" — filtering [zakai1969]; the sum over
  paths [kac1949]; the polymer in a random medium and the growth of a surface [kpz1986]; Schrödinger's diffusion [schrodinger1931]; with the most probable weight, the nonlinear
  Schrödinger equation and its solitons [krajenbrink2021]. "These are one structure, a variable that persists and a weight on each of its histories … This work brings those parts
  together." Written with no reference to later equations.
- THE USER'S CONJECTURE (for the introduction, NOT in the text): these fields are mirrors of one operator that the mind keeps running — a persistent variable that walks — and it is
  no coincidence that the theory of nonlinear waves (inverse scattering) describes how a structure is planted. MY POSITION told to the user: the structural reason (above) is solid;
  the claim about the mind is a hypothesis that the paper can state as such; and inverse scattering is the only EXACT theory of nonlinear waves from general initial data, not the
  only theory.
- Jin & Martin 2022 READ IN FULL (note section 5e): the equation of the NORMALISED posterior with the innovation noise (the nonlinear twin of our Eq. 21, valid for the true model);
  KPZ at weak monitoring; in 1-D a crossover to roughness exponent 1 (= the pinned phase); in 3-D a transition.
- READ IN FULL so far: kim2025, gerbino2026, krajenbrink2021, krajenbrink2022, mcculloch2026, jin2022.

## Gerbino et al. 2025 READ IN FULL (2026-12-01) — one sentence added to the manuscript
- Chaotic systems under Bayesian monitoring (tree model): control parameter v = D_KL(P_1||P_0)/dt − λ, information rate minus Lyapunov exponent; entropy of the posterior grows at
  rate |v| for v < 0, bounded for v > 0; exact scaling function at v = 0; same location as the polymer's freezing transition. Note section 5b (rewritten).
- MANUSCRIPT, record as the potential: "When the frame does not walk but moves as a chaotic system, it is followed if a sample brings more information than the motion loses, the
  divergence of Kullback and Leibler of a sample above the Lyapunov exponent [gerbino2025]."
- THE USER'S THOUGHT (kept out of the paper, by agreement): if the mind itself runs such structures — coherent states made from noise — a person looking at the sea would be drawn to
  the soliton among a thousand things; unprovable, but a guide that brought the work here.
- READ IN FULL so far (seven): kim2025, gerbino2025, gerbino2026, krajenbrink2021, krajenbrink2022, mcculloch2026, jin2022. NEXT: Calabrese, Le Doussal & Rosso 2010 (short);
  Kardar–Parisi–Zhang 1986 (short); then Chetrite & Touchette 2015 (53 pages) and the reviews in parts.

## CHAOTIC ORBITS: a section of their own (2026-12-01)
- The user supplied Ott, Chaos in Dynamical Systems (2nd ed., 2002), chapter 10, "Control and synchronization of chaos". Its text layer is unreadable; READ BY CHARACTER
  RECOGNITION (text kept in /home/claude/ott/chapter.txt for this session only): 10.1 and 10.3 in full; 10.2, 10.4, 10.5, 10.6 in their main statements; 10.7 by its opening and figures.
- NOTE: new section 7b of `literature_evidence_operator.md`: (i) following a chaotic orbit (Gerbino 2025: v = D_KL/dt − λ); (ii) holding, targeting, synchronising (Ott: unstable
  periodic orbits #(P) ~ e^{h_T P}; small controls; forward–backward targeting and the tree of paths; transverse Lyapunov exponent; bubbling; generalised synchronisation
  y = Φ(x)); (iii) how they fit: following by Bayes = synchronising, same condition; bubbling = our rare failures at γ = 1; (iv) THE USER'S IDEA, not in the paper — a chaotic
  generator as a compact general form of R, with a small control that selects and holds the orbit ("a targeting system for learning"); my assessment (the price: information above
  the Lyapunov exponent at every sample); the user's recollection on reservoir computing near the edge of chaos, which fits generalised synchronisation; (v) THE LIST TO READ LATER
  (control, synchronisation, reservoirs and the edge of chaos; all from memory, to verify).
- MANUSCRIPT: new paragraph in 3.5, "A frame on a chaotic orbit" (before "Practice and training"): the condition information > λ [gerbino2025]; the same condition as for coupled
  chaotic systems, with bursts near it [ott2002]; one generator holds exponentially many orbits, held and reached by small steps [ott2002]. The earlier single sentence is replaced.
  New bib: ott2002.

## Two more read in full (2026-12-01): Calabrese–Le Doussal–Rosso 2010 and Kardar–Parisi–Zhang 1986
- calabrese2010 (note 2b): the replicas attract through the CORRELATOR R(x) of the potential; the delta (Lieb–Liniger) model is the high-temperature limit, valid when the thermal
  scale T³/(cκ) exceeds the range of R; below it "the finite range of R is essential". CONSEQUENCE FOR US, now in the manuscript (record as the potential): the results for a point
  hold while the structure is narrower than what is known of its frame; when the frame is known within the width of the structure (OUR regime: 0.8 px against a width of 4) the
  shape enters and those results do not carry over as they are. Also: strings with energy cubic in the number of replicas → the exponent 1/3; Fredholm determinant at any time;
  short-time cumulants (variance of ln Z ~ t^{1/2} → t^{2/3}).
- kpz1986 (note 1b): the mapping in the authors' words; the exact noiseless solution — paraboloids joined at kinks, the larger growing at the expense of the smaller (for us: what
  is known of competing frames between records); z = 3/2 exact in one dimension; TWO the critical dimension; a possible transition above.
- READ IN FULL so far (nine papers + Ott ch. 10 in part): kim2025, gerbino2025, gerbino2026, krajenbrink2021, krajenbrink2022, mcculloch2026, jin2022, calabrese2010, kpz1986.
  NEXT: chetrite2015 (53 pages, in parts), then zygouras2024 and zdeborova2016 in parts, parisi1990, mezardparisi1991, zakai1969, kac1949.

## Chetrite & Touchette 2015 READ (2026-12-01): the whole main text and appendices A, B
- Note section 4b. Our evidence is their CANONICAL path ensemble (every path of the frame reweighted by the exponential of the sum of ℓ along it); the tilted generator L + kf;
  Λ_k = scaled cumulant generating function; l_k = marginal at the END of the interval, l_k r_k = marginal in the INTERIOR (= the two posteriors of our Eq. 24); the driven process
  = Doob transform with r_k (drift D∇ln r_k in their convention = 2D∇ln ψ_0 in ours); "ρ_k = ψ_k², in a clear analogy with quantum mechanics" is THEIR remark for a self-dual
  generator. Exact at finite length: the canonical ensemble is a time-dependent Markov process, Doob transform with h_{t,T} = e^{(T−t)L_k}1 (the factor of the future).
  Cautions: a spectral gap is needed; the end of the interval is a different regime; a non-convex rate function has no single driven process.
- SI S5, paragraph "The walk of the frame given the records": added the exact finite-length form with β_t in place of ψ_0 [chetrite2015], and that at the end of a stretch the
  posterior is not ψ_0².
- Useful for later: the "cloning" (population) algorithms estimate λ_0 without a grid — the way around the cost of frames with many parameters; the control representation
  (Fleming & Sheu) of the same eigenproblem.
- READ so far (ten papers + Ott ch. 10 in part): kim2025, gerbino2025, gerbino2026, krajenbrink2021, krajenbrink2022, mcculloch2026, jin2022, calabrese2010, kpz1986,
  chetrite2015. LEFT at abstract level: zygouras2024 and zdeborova2016 (long reviews), parisi1990, mezardparisi1991, zakai1969, kac1949; unread: Junk & Lacoin, Offer, Yuille &
  Coughlan, Nahum & Jacobsen, Derrida & Spohn.

## Results in hand (scripts in theory_figures/)
Fig. 1: make_complexity_curves.py, make_complexity_collapse.py, make_fig_memory.py (law with its constant: slope 0.955, factor 2.9, scatter ×1.4; cost of accuracy ×9 … ×36000, 6.5 … 30 years).
The game, earlier notation: concepts_game.py (reference code) + demo_concepts_game.py; make_fixed_point_check.py; make_profile_equation_test.py; make_information_law_test.py (analysis
archived); make_concept_test.py (law vs predictor: 10/15/15/30 against 20/80/640/1280 samples); make_alignment_pipeline_test.py; make_accumulation_test.py (new responses and a response of
two frames from a handful of labels); check_equivariance.py; check_new_concept_on_context.py (a new concept driven by the context read: error 0.15 at 4 labels, floor 0.10);
check_new_generator_from_pairs.py (a new generator with its own hidden frame from pairs: works with two output channels, not reliably with one).

## Next
1. The user's verdict on the setting of Section 3 (3.1–3.3). 2. Then rewrite 3.4–3.6 in it, equation by equation with the user. 3. Then numerics as a growing learning. 4. Abstract last.
