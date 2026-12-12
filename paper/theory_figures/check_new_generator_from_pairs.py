"""
check_new_generator_from_pairs.py -- can a NEW generator K and the frame of each sample be learned from the labelled set alone, when the frame of K is not known for any sample?

The labelled set is n pairs. The input side is what step 1 gives for the record: its context read, xr = x + an error of standard deviation 0.14 (the cloud of a footprint of energy 50).
The output has TWO channels: F = exp(s K) c x + eta, with K = [[a, -om], [om, a]], a = 0.2, om = 1.2 (a rotation with a growth: the orbit is a spiral), c = (0.64, 0.77), eta of standard
deviation 0.05, and s ~ N(0, 1) the frame of the new concept, different for every sample and NOT given.
The unknowns are the four entries of K, the two of c, and one s for each sample. They are found by the evidence of the outputs with s integrated on a grid under its prior of unit variance
(the prior fixes the scale of K; the sign of s is a gauge, s -> -s with K -> -K): maximised over K and c from 12 random starts (Nelder-Mead).
Measured: the eigenvalues of the K found against a +- i om; the correlation of the frame read for each sample (the mean of its posterior) with the true one; median over five draws.
The same with ONE channel observed (the first), to show what is lost.
Usage: python3 check_new_generator_from_pairs.py
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.special import logsumexp
a, om = 0.2, 1.2; K_true = np.array([[a, -om], [om, a]]); c_true = np.array([0.64, 0.77]); grid = np.linspace(-3.5, 3.5, 71); logprior = -0.5 * grid ** 2; logprior -= logsumexp(logprior); out = []
def orbit(K, c): return np.stack([expm(s * K) @ c for s in grid])                                    # (G, 2): the response on the orbit, for unit context
def evidence(p, xr, F, channels):
    O = orbit(p[:4].reshape(2, 2), p[4:])[:, channels]                                               # (G, channels)
    r = F[:, None, :] - xr[:, None, None] * O[None, :, :]                                            # (n, G, channels)
    ll = -0.5 * (r ** 2).sum(2) / 0.05 ** 2 + logprior[None, :]; return logsumexp(ll, axis=1).sum(), ll
for channels, label in (([0, 1], "two channels observed"), ([0], "one channel observed")):
    eig = []; corr = []
    for draw in range(5):
        for n in (16, 64):
            rng = np.random.default_rng(10 * n + draw); x = rng.choice([-1.0, 1.0], n) * (1 + 0.2 * rng.standard_normal(n)); xr = x + 0.14 * rng.standard_normal(n); s = rng.standard_normal(n)
            F = np.stack([expm(si * K_true) @ c_true * xi for si, xi in zip(s, x)])[:, channels] + 0.05 * rng.standard_normal((n, len(channels)))
            best = None
            for start in range(12):
                p0 = np.concatenate([0.8 * rng.standard_normal(4), rng.standard_normal(2)])
                res = minimize(lambda p: -evidence(p, xr, F, channels)[0], p0, method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-3, fatol=1e-3))
                if best is None or res.fun < best.fun: best = res
            Kf = best.x[:4].reshape(2, 2); ev = np.linalg.eigvals(Kf); ll = evidence(best.x, xr, F, channels)[1]; post = np.exp(ll - logsumexp(ll, axis=1, keepdims=True)); s_read = post @ grid
            eig.append((n, abs(ev.real).mean(), abs(ev.imag).max())); corr.append((n, abs(np.corrcoef(s_read, s)[0, 1])))
    for n in (16, 64):
        e = np.array([(r, i) for m, r, i in eig if m == n]); cr = np.array([c0 for m, c0 in corr if m == n])
        out.append(f"{label}, n = {n:2d} pairs: eigenvalues of the K found, |real part| {np.median(e[:, 0]):.2f} (true {a}), |imaginary part| {np.median(e[:, 1]):.2f} (true {om}); "
                   f"frame read against the true one, correlation {np.median(cr):.3f} (lowest of five draws {cr.min():.3f})")
        print(out[-1], flush=True)
open("check_new_generator_from_pairs_results.txt", "w").write("\n".join(out))
