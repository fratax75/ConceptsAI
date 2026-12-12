"""
demo_concepts_game.py -- the reference code of Section 4 run end to end, as a base for the tests to come.

One component on a ring of M = 96 pixels, a Gaussian footprint of width 4 pixels and energy 50 (units of the variance of the background). The frame is a shift, with the generator
Q = -v D, v = 3: a frame parameter s of unit variance moves the footprint by 3 s pixels.
  1. PRACTICE with the generator known: the footprint from 3000 records alone.
  2. A GENERATOR BY THE EVIDENCE: Q = theta_1 (-D) + theta_2 D^2 (a transport and a smoothing), both coefficients unknown, started at (1, 0); the truth is (3, 0).
  3. A GENERATOR FROM THE INCREMENTS of a slow stream (persistence 0.995 of the frame, energy 500), as a stencil of seven numbers the same at every pixel, with no footprint and no
     posterior. Checked by how well exp(s Q) of the learned generator moves the true footprint, against the true frame, for displacements of 1 to 6 pixels. Run twice: with a context
     that stays constant, and with a context that changes as slowly as the frame, in which case the increments hold the change of the context as well, a gain, and one generator is
     not enough.
  4. TRAINING AND THE ANSWER: every record holds the component; the response is a rotation read on one axis, R = [[0, -om], [om, 0]] with om = 1.2 per unit of s, c = (0.64, 0.77);
     the law from n = 4, 8, 32 samples of training, with om searched on a grid, and the answer to 2000 new records.
Output: demo_concepts_game_results.txt.
Usage: python3 demo_concepts_game.py
"""
import numpy as np, time
import concepts_game as cg

M = 96; pix = np.arange(M); out = []; t0 = time.time()
def say(line): out.append(line); print(line, flush=True)
w_true = np.exp(-0.5 * (pix - M / 2) ** 2 / 4.0 ** 2)[:, None]; w_true *= np.sqrt(50.0) / np.linalg.norm(w_true)      # the footprint: width 4 pixels, energy 50
D = cg.derivative(M); Q_true = [cg.transport(M, v=3.0)]; grid = cg.grid_1d(3.0, 49)

# ---------------------------------------------------------------- 1. practice, the generator known
data = cg.simulate(3000, w_true, Q_true, seed=1)
w, post, hist = cg.practice(data["Z"], Q_true, grid, iterations=8)
say(f"1. practice (generator known): agreement of the start with the true footprint {cg.agreement(cg.pca_start(data['Z'], 1), w_true):.4f}, after 8 iterations {cg.agreement(w, w_true):.4f}; "
    f"evidence per record {hist[0] / 3000:.3f} -> {hist[-1] / 3000:.3f}, never decreasing: {bool(np.all(np.diff(hist) > -1e-6))}   ({time.time() - t0:.0f} s)")

# ---------------------------------------------------------------- 2. a generator by the evidence
theta, w2, L2 = cg.learn_generator_by_evidence(data["Z"], [-D, D @ D], [1.0, 0.0], grid)
say(f"2. generator by the evidence: theta = ({theta[0]:.3f}, {theta[1]:.4f}), truth (3, 0); agreement of the footprint {cg.agreement(w2, w_true):.4f}; "
    f"evidence per record {L2 / 3000:.3f} (with the true generator {hist[-1] / 3000:.3f})   ({time.time() - t0:.0f} s)")

# ---------------------------------------------------------------- 3. a generator from the increments of a slow stream
w_strong = w_true * np.sqrt(10.0)                                                                                      # energy 500
for px, label in ((1.0, "context constant"), (0.995, "context changing (persistence 0.995)")):
    slow = cg.simulate(4000, w_strong, Q_true, persistence_s=0.995, persistence_x=px, seed=2)
    Q_inc, stencil, delta = cg.learn_generator_from_increments(slow["Z"], half_width=3)
    moves = []
    for d_px in (1, 2, 4, 6):                                                                                          # displace the true footprint by d_px pixels with both generators
        target = cg.frame(Q_true, [d_px / 3.0]) @ w_true
        moved = lambda s: cg.frame([Q_inc], [s]) @ w_true
        s_best = max(np.linspace(-40, 40, 1601), key=lambda s: float(moved(s).ravel() @ target.ravel() / np.linalg.norm(moved(s))))
        moves.append(cg.agreement(moved(s_best), target))
    say(f"3. generator from the increments, {label}: stencil {np.round(stencil / np.abs(stencil).max(), 2)} (largest entry set to 1), antisymmetric share "
        f"{np.linalg.norm(stencil - stencil[::-1]) / (2 * np.linalg.norm(stencil)):.2f}; the true footprint moved by 1, 2, 4, 6 pixels with the learned generator agrees with the true frame at "
        + ", ".join(f"{m:.3f}" for m in moves) + f"   ({time.time() - t0:.0f} s)")

# ---------------------------------------------------------------- 4. training and the answer
om, c_true = 1.2, np.array([0.64, 0.77]); R = lambda o: [np.array([[0.0, -o], [o, 0.0]])]
w_pres = w_true * np.sqrt(2.0)                                                                                          # energy 100, every record holds the component
prac = cg.simulate(3000, w_pres, Q_true, context="present", seed=3); w4, _, _ = cg.practice(prac["Z"], Q_true, grid, iterations=8)
bank = cg.frame_bank(Q_true, grid)
new = cg.simulate(2000, w_pres, Q_true, context="present", R_list=R(om), c=c_true, seed=4); post_new = cg.e_step(new["Z"], w4, bank, grid)[0]
clean = np.array([(cg.frame(R(om), s) @ c_true)[0] for s in new["s"]]); var = clean.var()
floor = np.mean((cg.answer(post_new, R(om), c_true, grid) - clean) ** 2) / var
say(f"4. training and the answer: footprint from practice {cg.agreement(w4, w_pres):.4f}; floor (the true law through the posteriors of the new records) {floor:.3f} of the variance")
for n in (4, 8, 32):
    errs = []; oms = []
    for draw in range(5):
        tr = cg.simulate(n, w_pres, Q_true, context="present", R_list=R(om), c=c_true, seed=100 * n + draw); post_tr = cg.e_step(tr["Z"], w4, bank, grid)[0]
        th, c_fit, _ = cg.train_law(post_tr, tr["F"], R, np.linspace(0.2, 3.0, 141), grid)
        errs.append(np.mean((cg.answer(post_new, R(th), c_fit, grid) - clean) ** 2) / var); oms.append(th)
    say(f"   n = {n:2d} samples of training: error of the answer {np.median(errs):.3f} of the variance (median of 5 draws); generator of the response om = {np.median(oms):.2f} (true {om})   ({time.time() - t0:.0f} s)")
open("demo_concepts_game_results.txt", "w").write("\n".join(out))
