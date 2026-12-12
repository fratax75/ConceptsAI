"""
Is the true footprint a fixed point of the self-consistent iteration, or its blur? (Section 5.3, check of the averaged equation.)

Ring of M = 200 pixels, one component, Gaussian footprint of width a = 4 and energy E, context x ~ N(0,1), shifts s_t ~ N(0, 4^2) rounded to the grid, white background of unit variance,
T samples. One step of the iteration (the M-step with the exact posterior over a grid of shifts) is applied AT the true footprint, w = w*, and its numerator is split into the part that comes
from the signal of each record, sum_t sum_s post_t(s) xhat_ts T_s^-1 (T_{s_t} w* x_t), and the part that comes from its background, sum_t sum_s post_t(s) xhat_ts T_s^-1 e_t.
If the posterior were independent of the background the second part would average to zero and the step would return the signal part, the footprint blurred by the error of the frame.
Measured: the width (Gaussian fit of w^2 on the core) and the agreement with w* of the signal part alone, of the full step, and the size of the background part; the prediction of the
blur with the variance of the error 2 Delta (posterior variance Delta = 1/I plus the variance of the posterior's centre, also Delta), I = <x^2> |D w*|^2.
Usage: python3 make_fixed_point_check.py
"""
import numpy as np
M = 200; a = 4.0; pix = np.arange(M); d = (pix - 100 + M / 2) % M - M / 2; grid = np.arange(-20, 21); out = []
def width(w):
    core = np.abs(d) <= 12; e = w[core] ** 2 / (w[core] ** 2).sum(); return np.sqrt(2 * (e * d[core] ** 2).sum())
for E, T in ((50.0, 40000), (20.0, 40000), (10.0, 40000)):
    rng = np.random.default_rng(int(E)); ws = np.exp(-0.5 * d ** 2 / a ** 2); ws *= np.sqrt(E) / np.linalg.norm(ws)
    x = rng.standard_normal(T); si = np.rint(4.0 * rng.standard_normal(T)).astype(int)
    Sig = np.stack([np.roll(ws, k) * x[t] for t, k in enumerate(si)]); Noi = rng.standard_normal((T, M)); Z = Sig + Noi
    n2 = ws @ ws; Tw = np.stack([np.roll(ws, k) for k in grid]); U = Z @ Tw.T
    lp = U ** 2 / (2 * (1 + n2)) - 0.5 * (grid / 4.0) ** 2; post = np.exp(lp - lp.max(1, keepdims=True)); post /= post.sum(1, keepdims=True)
    xhat = U / (1 + n2); den = (post * (xhat ** 2 + 1 / (1 + n2))).sum(); ns = np.zeros(M); nn = np.zeros(M)
    for j, k in enumerate(grid):
        wgt = post[:, j] * xhat[:, j]; ns += wgt @ np.roll(Sig, -k, axis=1); nn += wgt @ np.roll(Noi, -k, axis=1)
    sig_part = ns / den; noi_part = nn / den; full = sig_part + noi_part
    ag = lambda w: abs(w @ ws) / (np.linalg.norm(w) * np.linalg.norm(ws))
    I = (np.gradient(ws) ** 2).sum(); Delta = 1 / I
    out.append(f"E = {E:g}, T = {T}: true width {width(ws):.3f}; signal part alone: width {width(sig_part):.3f}, agreement {ag(sig_part):.5f}, norm^2/E {sig_part @ sig_part / E:.3f}; "
               f"full step: width {width(full):.3f}, agreement {ag(full):.5f}, norm^2/E {full @ full / E:.3f}; background part: norm^2/E {noi_part @ noi_part / E:.4f}, "
               f"its overlap with (w* - signal part) {abs(noi_part @ (ws - sig_part)) / (np.linalg.norm(noi_part) * np.linalg.norm(ws - sig_part)):.3f}; "
               f"blur predicted with 2 Delta = {2 * Delta:.2f}: width {np.sqrt(a ** 2 + 2 * Delta):.3f}, with Delta: {np.sqrt(a ** 2 + Delta):.3f}")
open("fixed_point_check_results.txt", "w").write("\n".join(out)); print("\n".join(out))
