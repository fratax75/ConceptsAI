"""
check_exact_operator.py -- the exact operator of one sample against its joined form (Section 3.5; the user's question of 2026-12-01).

Ring of M = 200 pixels. The frame s is a position on the ring; from one sample to the next it moves by a Gaussian step of variance 2 D. Every sample gives the same ell(s) = z(s)/b2-scale,
with z one Gaussian bump of width 4 and energy 50 plus a fixed background of unit variance: "records that say the same".
EXACT: the rule of Bayes sample by sample, pi_{t+1} = e^{ell} K pi_t with K the Gaussian kernel of the step; the posterior of the frame at the middle of 400 samples given all of them
       (forward times backward); the evidence per sample (the growth of the integral of pi).
OPERATOR, EXACT FORM: S = e^{ell/2} e^{D p^2} e^{ell/2}, symmetric; its leading eigenvalue e^{lambda_0} and eigenfunction psi_0. Claim: the posterior given all the records is psi_0^2 and the
       evidence per sample is lambda_0, with no approximation.
OPERATOR, JOINED FORM: L = D p^2 + ell, its largest eigenvalue and its eigenfunction; the commutator dropped.
Printed for three sizes of the step and of ell: the distance (total variation) of each of the two forms to the exact posterior, and the three values of the evidence per sample.
Usage: python3 check_exact_operator.py
"""
import numpy as np
M = 200; pix = np.arange(M); d = (pix - 100 + M / 2) % M - M / 2; rng = np.random.default_rng(0); out = []
z = np.exp(-0.5 * d ** 2 / 16.0); z *= np.sqrt(50.0) / np.linalg.norm(z); z = z + rng.standard_normal(M)
k = 2 * np.pi * np.fft.fftfreq(M); Fm = np.fft.fft(np.eye(M), axis=0)
for D, scale in ((0.5, 0.05), (2.0, 0.2), (8.0, 1.0)):
    ell = scale * z; K = np.real(np.fft.ifft(np.exp(-D * k[:, None] ** 2) * Fm, axis=0))                      # e^{D p^2}: the Gaussian step of variance 2 D
    T = 400; f = np.ones(M) / M; logZ = 0.0; fw = []
    for t in range(T):
        f = np.exp(ell) * (K @ f); n = f.sum(); logZ += np.log(n); f /= n; fw.append(f.copy())
    bwd = np.ones(M)
    for t in range(T - 1, T // 2, -1): bwd = K @ (np.exp(ell) * bwd); bwd /= bwd.sum()
    post = fw[T // 2] * bwd; post /= post.sum(); ev_exact = np.log(n)                                         # the last normalisation is the growth per sample
    S = np.exp(ell / 2)[:, None] * K * np.exp(ell / 2)[None, :]; val, vec = np.linalg.eigh((S + S.T) / 2); p_exact = vec[:, -1] ** 2; ev_S = np.log(val[-1])
    P2 = np.real(np.fft.ifft(-(k[:, None] ** 2) * Fm, axis=0)); L = D * P2 + np.diag(ell); valL, vecL = np.linalg.eigh((L + L.T) / 2); p_join = vecL[:, -1] ** 2; ev_L = valL[-1]
    tv = lambda a, b: 0.5 * np.abs(a - b).sum()
    out.append(f"D = {D}, ell = {scale} z: posterior given all the records: exact form of the operator differs from the rule of Bayes by {tv(p_exact, post):.1e}, joined form by {tv(p_join, post):.3f} "
               f"(total variation); evidence per sample: rule of Bayes {ev_exact:.5f}, exact form {ev_S:.5f}, joined form {ev_L:.5f}")
open("check_exact_operator_results.txt", "w").write("\n".join(out)); print("\n".join(out))
