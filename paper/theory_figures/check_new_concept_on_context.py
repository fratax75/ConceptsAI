"""
check_new_concept_on_context.py -- the two steps as the user states them (2026-11-28): the generators of the records are KNOWN; step 1 aligns the records and reads their context; step 2 learns
a NEW concept K from the outputs of a few labelled samples, its parameter being the context read in step 1.

Ring of M = 96 pixels (concepts_game.py), one component, footprint of width 4 and energy 50, context x ~ N(0, 1), frame a shift with the known generator Q = -3 D, white background.
The response is the orbit of a new generator K = [[0, -om], [om, 0]] (a rotation), read on its first channel, with the CONTEXT as its parameter: F = [exp(x K) c]_0 + eta = c1 cos(om x) - c2 sin(om x) + eta,
om = 2, c = (0.64, 0.77), eta of standard deviation 0.05. Nothing in F depends on the shift.
Step 1: practice on 3000 records without response (footprint from the records, generator known); every record is then read: its context, averaged over the posterior of its frame.
        The stream fixes the context up to its sign (a gauge); the labels fix it, through the sign of om.
Step 2: n labelled samples; om on a grid from -4 to 4 and c by least squares on the contexts read; the answer to 2000 new records is the law at their context read.
Measured: the error of the answer relative to the variance of the response, median of five draws of the n samples, and the floor (the true law at the contexts read, with the better of the two signs).
Usage: python3 check_new_concept_on_context.py
"""
import numpy as np, concepts_game as cg
M = 96; pix = np.arange(M); w_true = np.exp(-0.5 * (pix - M / 2) ** 2 / 16.0)[:, None]; w_true *= np.sqrt(50.0) / np.linalg.norm(w_true)
Q = [cg.transport(M, 3.0)]; grid = cg.grid_1d(3.0, 49); bank = cg.frame_bank(Q, grid); om, c = 2.0, np.array([0.64, 0.77]); out = []
law = lambda x, o, cc: cc[0] * np.cos(o * x) - cc[1] * np.sin(o * x)                                   # the first channel of exp(x K) c
def read_context(Z, w):                                                                                 # step 1 applied to records: the context, averaged over the posterior of the frame
    post, xhat, _, _ = cg.e_step(Z, w, bank, grid); return (post * xhat[:, :, 0]).sum(1)
prac = cg.simulate(3000, w_true, Q, seed=1); w, _, _ = cg.practice(prac["Z"], Q, grid, iterations=8)
out.append(f"step 1: footprint from practice, agreement {cg.agreement(w, w_true):.4f}")
new = cg.simulate(2000, w_true, Q, seed=2); x_new = read_context(new["Z"], w); F_new = law(new["x"][:, 0], om, c); var = F_new.var()
sign = 1.0 if np.corrcoef(x_new, new["x"][:, 0])[0, 1] > 0 else -1.0
out.append(f"        context read against the true one: correlation {abs(np.corrcoef(x_new, new['x'][:, 0])[0, 1]):.4f} (sign of the reading {sign:+.0f}, a gauge)")
out.append(f"floor: the true law at the contexts read: {np.mean((law(sign * x_new, om, c) - F_new) ** 2) / var:.3f} of the variance")
for n in (4, 6, 8, 16, 32):
    errs = []; oms = []
    for draw in range(5):
        rng = np.random.default_rng(100 * n + draw); lab = cg.simulate(n, w_true, Q, seed=1000 * n + draw); x_lab = read_context(lab["Z"], w)
        F_lab = law(lab["x"][:, 0], om, c) + 0.05 * rng.standard_normal(n); best = None
        for o in np.linspace(-4, 4, 321):
            A = np.stack([np.cos(o * x_lab), -np.sin(o * x_lab)], 1); cc = np.linalg.lstsq(A, F_lab, rcond=None)[0]; res = ((A @ cc - F_lab) ** 2).sum()
            if best is None or res < best[0]: best = (res, o, cc)
        errs.append(np.mean((law(x_new, best[1], best[2]) - F_new) ** 2) / var); oms.append(abs(best[1]))
    out.append(f"step 2, n = {n:2d} labelled samples: error of the answer {np.median(errs):.3f}; |om| found {np.median(oms):.2f} (true {om})")
open("check_new_concept_on_context_results.txt", "w").write("\n".join(out)); print("\n".join(out))
