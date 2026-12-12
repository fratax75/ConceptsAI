"""
First trial of the whole pipeline of learning by concepts (Section 5): the concepts from an unlabelled stream, the law of the response from a few labelled samples, prediction by alignment.

Ring of M = 200 pixels, one component, Gaussian footprint of width 4 and energy E = 100 (units of the variance of the background), context x of random sign and modulus 1 + 0.2 n
(every record carries the component with a comparable energy, so that its frame is defined), frames = shifts s ~ N(0, 4^2) rounded to the grid, white background of unit variance. The response is a law of the frame, the orbit of a rotation in a plane read on one axis:
  F = c1 cos(om s) + c2 sin(om s) + eta,   om = 2 pi / 16, (c1, c2) = (sin 0.7, cos 0.7), eta of standard deviation 0.05.
Stage 1 (no labels): the self-consistent game on B = 6000 records, ten iterations from the leading eigenvector of their covariance, the generator (the shift) known: the footprint, in a
reference frame and with a sign that the stream does not fix (the gauge).
Stage 2 (n labels): n records with their response. Two learners, both reading each record through its posterior over the frame, p(s | z), computed with the footprint of stage 1:
  the concept   the generator of the response (om) and its footprint (c1, c2) by the evidence of the labelled samples, sum_t log sum_s p(s | z_t) N(F_t; c.f_om(s), s_o^2), maximised over a grid of om
                with c by weighted least squares at each om; prediction for a new record F = sum_s p(s | z) c.f_om(s): the response read on the orbit at the frame that aligns the record;
  the examples  Section 4: Gaussian-process regression (Matern 5/2, constants by the evidence) of F on the frame read, the mean of p(s | z), on the same n samples.
Measured on 3000 new records: the error of each learner relative to the variance of the response, median of five draws of the labelled set, for n = 3, 4, 6, 8, 12, 16, 24, 32, 64, 128; and the
floor, the error of the true law read through the same posteriors, which is what the uncertainty of the frame leaves.
With the argument 'gaussian': the context drawn from N(0, 1) and the footprint of energy 50, where the records of small context carry little on their frame.
Output: alignment_pipeline_results.txt (alignment_pipeline_results_gaussian.txt).
Usage: python3 make_alignment_pipeline_test.py [gaussian]
"""
import numpy as np, warnings, sys
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel, WhiteKernel
warnings.filterwarnings("ignore")
GAUSS = len(sys.argv) > 1 and sys.argv[1] == "gaussian"      # the second configuration: a context drawn from N(0, 1) and a footprint of energy 50
M = 200; a = 4.0; E = 50.0 if GAUSS else 100.0; pix = np.arange(M); d = (pix - 100 + M / 2) % M - M / 2; grid = np.arange(-24, 25); out = []
ws = np.exp(-0.5 * d ** 2 / a ** 2); ws *= np.sqrt(E) / np.linalg.norm(ws); om0 = 2 * np.pi / 16; c0 = np.array([np.sin(0.7), np.cos(0.7)]); so = 0.05
def stream(B, rng):
    x = rng.standard_normal(B) if GAUSS else rng.choice([-1.0, 1.0], B) * (1 + 0.2 * rng.standard_normal(B)); s = np.rint(4.0 * rng.standard_normal(B)).astype(int)
    Z = np.stack([np.roll(ws, k) * x[t] for t, k in enumerate(s)]) + rng.standard_normal((B, M)); F = c0[0] * np.cos(om0 * s) + c0[1] * np.sin(om0 * s) + so * rng.standard_normal(B)
    return Z, F, s
def posterior(Z, w):
    n2 = w @ w; U = Z @ np.stack([np.roll(w, k) for k in grid]).T; lp = U ** 2 / (2 * (1 + n2)) - 0.5 * (grid / 4.0) ** 2
    post = np.exp(lp - lp.max(1, keepdims=True)); return post / post.sum(1, keepdims=True), U / (1 + n2)
def game(Z, nit=10):
    ev, V = np.linalg.eigh(Z.T @ Z / len(Z)); w = V[:, -1] * np.sqrt(max(ev[-1] - 1, 1e-6))
    for _ in range(nit):
        post, xhat = posterior(Z, w); n2 = w @ w; den = (post * (xhat ** 2 + 1 / (1 + n2))).sum(); num = np.zeros(M)
        for j, k in enumerate(grid): num += (post[:, j] * xhat[:, j]) @ np.roll(Z, -k, axis=1)
        w = num / den
    return w
feat = lambda om: np.stack([np.cos(om * grid), np.sin(om * grid)], 1)                    # the orbit of the response on the grid of frames
def fit_concept(post, F):
    best = None
    for om in np.linspace(0.05, 1.5, 580):
        f = feat(om); A = np.einsum("ts,si,sj->ij", post, f, f); b = np.einsum("ts,si,t->i", post, f, F); c = np.linalg.solve(A + 1e-9 * np.eye(2), b)
        ll = np.log((post * np.exp(-0.5 * (F[:, None] - (f @ c)[None, :]) ** 2 / so ** 2)).sum(1) + 1e-300).sum()
        if best is None or ll > best[0]: best = (ll, om, c)
    return best[1], best[2]
rng = np.random.default_rng(11); Zu, _, _ = stream(6000, rng); w = game(Zu)
shift = grid[np.argmax([abs(np.roll(w, -k) @ ws) for k in grid])]; agree = abs(np.roll(w, -shift) @ ws) / (np.linalg.norm(w) * np.linalg.norm(ws))
out.append(f"stage 1: footprint from 6000 unlabelled records: agreement with the true one {agree:.4f} after a shift of the reference by {shift} pixels, sign {np.sign(np.roll(w, -shift) @ ws):+.0f} (the gauge)")
Zq, Fq, sq = stream(3000, rng); Fq0 = c0[0] * np.cos(om0 * sq) + c0[1] * np.sin(om0 * sq); var = Fq0.var(); pq, _ = posterior(Zq, w); mq = pq @ grid
# the floor: the true law read through the same posteriors (the frame of the game is the true one displaced by -shift)
floor = np.mean((pq @ (c0[0] * np.cos(om0 * (grid + shift)) + c0[1] * np.sin(om0 * (grid + shift))) - Fq0) ** 2) / var
out.append(f"floor (the true law through the posteriors of the new records): {floor:.3f} of the variance; fraction of new records whose posterior over the frame has a spread above 2 pixels: {np.mean(np.sqrt((pq * grid ** 2).sum(1) - mq ** 2) > 2):.2f}")
for n in (3, 4, 6, 8, 12, 16, 24, 32, 64, 128):
    ec = []; ee = []; oms = []
    for dr in range(5):
        r2 = np.random.default_rng(100 * n + dr); Zl, Fl, sl = stream(n, r2); pl, _ = posterior(Zl, w)
        om, c = fit_concept(pl, Fl); oms.append(om); ec.append(np.mean((pq @ (feat(om) @ c) - Fq0) ** 2) / var)
        k = ConstantKernel(1.0) * Matern(length_scale=3.0, nu=2.5, length_scale_bounds=(0.3, 50)) + WhiteKernel(0.01, (1e-6, 1.0))
        gp = GaussianProcessRegressor(kernel=k, normalize_y=True, random_state=0).fit((pl @ grid)[:, None], Fl); ee.append(np.mean((gp.predict(mq[:, None]) - Fq0) ** 2) / var)
    out.append(f"n = {n:3d} labels: error of the concept {np.median(ec):.3f} (its generator: om = {np.median(oms):.3f}, true {om0:.3f}); error of the examples {np.median(ee):.3f}")
    print(out[-1], flush=True)
open("alignment_pipeline_results_gaussian.txt" if GAUSS else "alignment_pipeline_results.txt", "w").write("\n".join(out)); print("\n".join(out[:2]))
