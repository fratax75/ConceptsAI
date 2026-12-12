"""
The information law of the self-consistent game (Section 5.3): the error of the learned footprint against the information that the stream carries on it, mode by mode.

Ring of M = 200 pixels, one component, Gaussian footprint w* of width a = 4 and energy E (in units of the variance of the background), context x ~ N(0, 1) independent from sample to sample,
shifts s_t ~ N(0, 4^2) rounded to the grid, white background of unit variance, B samples. The game is iterated from the true footprint (the M-step with the exact posterior over a grid of 41
shifts) for 60 iterations, R = 4 independent streams (one at B = 48000).
Prediction (the missing-information identity, observed = complete - missing, for a mode k on which the footprint has no signal): the information per sample on the Fourier mode k is
  I_k = < | <xhat_s e^{-i k s}>_t |^2 > / sigma^2,
the squared modulus of the posterior average, over the frame of sample t, of the context read times the phase that the frame gives to the mode, averaged over the samples; the complete
information is <xhat^2 + c>/sigma^2, and the variance of the estimated mode after B samples is sigma^2 / (B I_k sigma^2) = 1/(B A_k), A_k = I_k sigma^2. The fraction retained is A_k / <xhat^2 + c>;
to the leading order in 1/E it is 1 - 1/E - k^2/I, I = |D w*|^2/sigma^2.
Measured: (1) on the modes without signal (k a > 3.5) whose retained fraction is above 0.15 (the others have not converged in 80 iterations, their rate being 1 - retained), the ratio of the
measured |what_k - w*_k|^2 to 1/(B A_k), averaged over modes and streams; (2) the retained fraction at k = 0.5, 1, 2 rad/pixel and its Gaussian form; (3) the error of the footprint on its own
modes (k a < 2.5), relative to its energy, after the gauge directions (w* and D w*) are projected out, against sum_k 1/(B A_k)/E and against the complete-information value; (4) the same at B/4,
for the scaling in B. Output: information_law_results.txt.
Usage: python3 make_information_law_test.py
"""
import numpy as np, time
M = 200; a = 4.0; pix = np.arange(M); d = (pix - 100 + M / 2) % M - M / 2; grid = np.arange(-20, 21); kk = 2 * np.pi * np.fft.fftfreq(M); out = []; t0 = time.time()
ph = np.exp(-1j * np.outer(grid, kk))                                           # the phase e^{-i k s} for each shift of the grid and each mode
def em(Z, w, nit):
    for _ in range(nit):
        n2 = w @ w; Tw = np.stack([np.roll(w, k) for k in grid]); U = Z @ Tw.T
        lp = U ** 2 / (2 * (1 + n2)) - 0.5 * (grid / 4.0) ** 2; post = np.exp(lp - lp.max(1, keepdims=True)); post /= post.sum(1, keepdims=True)
        xhat = U / (1 + n2); den = (post * (xhat ** 2 + 1 / (1 + n2))).sum(); num = np.zeros(M)
        for j, k in enumerate(grid): num += (post[:, j] * xhat[:, j]) @ np.roll(Z, -k, axis=1)
        w = num / den
    A = (np.abs((post * xhat) @ ph) ** 2).mean(0); comp = (post * (xhat ** 2 + 1 / (1 + n2))).sum(1).mean(); Delta = ((post * grid ** 2).sum(1) - (post * grid).sum(1) ** 2).mean()
    return w, A, comp, Delta
def estep(Z, w):
    n2 = w @ w; Tw = np.stack([np.roll(w, k) for k in grid]); U = Z @ Tw.T
    lp = U ** 2 / (2 * (1 + n2)) - 0.5 * (grid / 4.0) ** 2; post = np.exp(lp - lp.max(1, keepdims=True)); post /= post.sum(1, keepdims=True); xhat = U / (1 + n2)
    return (np.abs((post * xhat) @ ph) ** 2).mean(0), (post * (xhat ** 2 + 1 / (1 + n2))).sum(1).mean()
def run(E, B, R=4, nit=80):
    ws = np.exp(-0.5 * d ** 2 / a ** 2); ws *= np.sqrt(E) / np.linalg.norm(ws); tang = np.gradient(ws)
    noise_modes = np.abs(kk) * a > 3.5; own = np.abs(kk) * a < 2.5; r_fit = []; r_true = []; own_err = []; own_pred = []; At = 0; ct = 0
    for r in range(R):
        rng = np.random.default_rng(int(100 * E) + 7 * r + B); x = rng.standard_normal(B); si = np.rint(4.0 * rng.standard_normal(B)).astype(int)
        Z = np.stack([np.roll(ws, k) * x[t] for t, k in enumerate(si)]) + rng.standard_normal((B, M))
        A0, c0 = estep(Z, ws); At = At + A0 / R; ct += c0 / R                       # the information at the true footprint: the asymptotic prediction
        w, A, comp, Delta = em(Z, ws.copy(), nit)
        err = w - ws; G = np.stack([ws, tang]).T; err_g = err - G @ np.linalg.lstsq(G, err, rcond=None)[0]      # the gauge directions out
        ek = np.abs(np.fft.fft(err) / np.sqrt(M)) ** 2; sel = noise_modes & (A0 / c0 > 0.15); r_true.append((ek[sel] * B * A0[sel]).mean()); r_fit.append((ek[sel] * B * A[sel]).mean())
        ekg = np.abs(np.fft.fft(err_g) / np.sqrt(M)) ** 2; own_err.append(ekg[own].sum() / E); own_pred.append((1 / (B * A0[own])).sum() / E)
    ret = lambda k0: At[np.argmin(np.abs(kk - k0))] / ct; nown = int(own.sum())
    return (f"E = {E:g}, B = {B}: own modes (k a < 2.5, {nown} modes): relative error {np.mean(own_err):.2e}, predicted by the identity {np.mean(own_pred):.2e}, complete-information value {nown / (B * E):.2e} "
            f"(ratio measured/complete {np.mean(own_err) * B * E / nown:.2f}); retained fraction at k = 0.25, 0.5, 1, 2: {ret(0.25):.2f}, {ret(0.5):.2f}, {ret(1.0):.2f}, {ret(2.0):.2f}; "
            f"modes without signal: measured variance / asymptotic 1/(B A_k) = {np.mean(r_true):.2f} (+- {np.std(r_true):.2f}), with A_k at the fitted footprint {np.mean(r_fit):.2f}  ({time.time() - t0:.0f} s)")
for E, B, R in ((50.0, 12000, 4), (20.0, 12000, 4), (10.0, 12000, 4), (5.0, 12000, 4), (2.0, 12000, 4), (20.0, 750, 4), (20.0, 3000, 4), (20.0, 48000, 1)):
    out.append(run(E, B, R, 60)); print(out[-1], flush=True)
open("information_law_results.txt", "w").write("\n".join(out))
