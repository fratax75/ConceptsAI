"""
check_operator_first_order.py -- the first-order theory of the EXACT operator of knowledge with the record as its potential (Section 3.5 of the main text), and its simulation.

Ring of M = 200 pixels. The operator of one sample, in its symmetric form, is S_z = e^{g z / 2} e^{D p^2} e^{g z / 2}: e^{D p^2} is the Gaussian step of the frame (variance 2 D) and
g z(s) = ell(z, s) the logarithm of the probability of the record for a structure taken as a point, g = c / sigma^2. The record is z = zbar + e, zbar one Gaussian bump of width 4 and energy 50,
e a white background of unit variance. With psi_m and e^{lambda_m} the eigenfunctions and eigenvalues of S for zbar alone, lambda_0 the largest, and s measured from the centre of psi_0^2:
  response of the centre of psi_0^2 to a change dz of the record:  d<s> = sum chi dz,   chi = g psi_0 sum_{m>0} coth((lambda_0 - lambda_m)/2) <psi_m|s|psi_0> psi_m;
  a displacement a of the bump is dz = -a D zbar and must move the centre by a:   sum chi (-D zbar) = 1;
  variance of the centre from the background: sigma^2 sum chi^2 >= sigma^2 / sum (D zbar)^2, the bound of a filter matched to the bump;
  the evidence per sample moves by d lambda_0 = g sum psi_0^2 dz, of variance g^2 sigma^2 sum psi_0^4.
For each (D, g): the identity; the predicted rms error of the position, the bound, and the overlap of chi with D zbar; then the SIMULATION on 1000 records with the bump at a random
position: the rms error of the centre of psi_0^2, the spread of lambda_0, against the predictions; and for comparison the same from the joined form D p^2 + g z.
Usage: python3 check_operator_first_order.py
"""
import numpy as np
M = 200; pix = np.arange(M); k = 2 * np.pi * np.fft.fftfreq(M); Fm = np.fft.fft(np.eye(M), axis=0); out = []
def bump(c0):
    d = (pix - c0 + M / 2) % M - M / 2; w = np.exp(-0.5 * d ** 2 / 16.0); return w * np.sqrt(50.0) / np.linalg.norm(w)
def S_of(z, D, g):
    K = np.real(np.fft.ifft(np.exp(-D * k[:, None] ** 2) * Fm, axis=0)); A = np.exp(g * z / 2); S = A[:, None] * K * A[None, :]; return (S + S.T) / 2
centre = lambda dens: (np.angle((dens * np.exp(2j * np.pi * pix / M)).sum()) * M / (2 * np.pi)) % M
circ = lambda x: (x + M / 2) % M - M / 2
zbar = bump(100.0); d = circ(pix - 100.0); Dz = (np.roll(zbar, -1) - np.roll(zbar, 1)) / 2; P2 = np.real(np.fft.ifft(-(k[:, None] ** 2) * Fm, axis=0)); rng = np.random.default_rng(4)
for D, g in ((2.0, 0.1), (5.0, 0.1), (10.0, 0.1), (20.0, 1.0)):
    val, vec = np.linalg.eigh(S_of(zbar, D, g)); val, vec = val[::-1], vec[:, ::-1]; lam = np.log(val[:60]); p0 = vec[:, 0]
    s0m = vec[:, :60].T @ (d * p0); chi = g * p0 * (vec[:, 1:60] @ (s0m[1:] / np.tanh((lam[0] - lam[1:]) / 2)))
    ident = chi @ (-Dz); pred = np.sqrt(chi @ chi); bound = 1 / np.linalg.norm(Dz); ov = abs(chi @ Dz) / (np.linalg.norm(chi) * np.linalg.norm(Dz)); pred_l = g * np.sqrt((p0 ** 4).sum())
    es = []; ls = []; ej = []
    for t in range(1000):
        c0 = rng.uniform(0, M); z = bump(c0) + rng.standard_normal(M)
        v, w = np.linalg.eigh(S_of(z, D, g)); es.append(circ(centre(w[:, -1] ** 2) - c0)); ls.append(np.log(v[-1]))
        vj, wj = np.linalg.eigh(D * P2 + np.diag(g * z)); ej.append(circ(centre(wj[:, -1] ** 2) - c0))
    out.append(f"D = {D:g}, g = {g:g} (D/g = {D / g:g}): identity {ident:.3f}; rms error of the position: first order {pred:.2f}, simulated {np.sqrt(np.mean(np.square(es))):.2f} "
               f"({int(np.sum(np.abs(es) > 5))} of 1000 records off by more than 5 pixels; without them {np.sqrt(np.mean(np.square(np.array(es)[np.abs(es) <= 5]))):.2f}), bound {bound:.2f}, "
               f"joined form simulated {np.sqrt(np.mean(np.square(ej))):.2f}; overlap of chi with D zbar {ov:.3f}; evidence per sample lambda_0 = {lam[0]:.3f}, its spread: first order {pred_l:.3f}, simulated {np.std(ls):.3f}")
    print(out[-1], flush=True)
open("check_operator_first_order_results.txt", "w").write("\n".join(out))
