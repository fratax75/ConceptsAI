"""
check_driven_and_derivative.py -- Eqs. 25-26 of the main text and the kernel of S, equation check section 3, 2026-12-02.

Ring of M frames, Gaussian step of variance 2D (kernel K[s', s] = p_xi(s' - s)), records ell(s).
(1) The kernel of S = e^{ell/2} K e^{ell/2}: matrix product against the entry formula S(s', s) = e^{ell(s')/2} p_xi(s' - s) e^{ell(s)/2}; symmetry; positivity.
(2) Eq. 25, held record: p(s_{t+1} | s_t, z_{1:T}) by brute force (forward pi_t, backward beta_t, joint of two successive frames) at the middle of a long stretch, against
    e^{-lambda_0} psi_0(s') S(s', s) / psi_0(s); its normalisation and its stationary law psi_0^2.
(3) The general form (records that change, short stretch): p(s_{t+1} | s_t, z_{1:T}) = p_xi(s_{t+1} - s_t) e^{ell_{t+1}(s_{t+1})} beta_{t+1}(s_{t+1}) / beta_t(s_t), against the joint by brute force.
(4) The mean step of the walk given the records: measured from the kernel, against 2 D grad ln psi_0 (the SI, 'for a small step') and against 2 D grad ln beta_t,
    beta = e^{-ell/2} psi_0 for a held record (exact for a Gaussian step of any size, by the identity of Stein); for three sizes of the step and two strengths of the record,
    and for records that change (short stretch), against 2 D grad ln beta_t.
(5) Eq. 26: d lambda_0 / d theta by finite differences, for ell = theta z, against the integral of psi_0^2 dell/dtheta; against the same with the one-sided posterior e^{ell/2} psi_0;
    against (1/T) d ln p(z_{1:T}) / d theta on a long stretch; and for an unknown of the STEP (theta = D), against the same formula (which leaves out the derivative of K).
Usage: python3 check_driven_and_derivative.py
"""
import numpy as np
out = []
def Kmat(M, D):
    d = (np.arange(M)[:, None] - np.arange(M)[None, :] + M // 2) % M - M // 2; K = np.exp(-d ** 2 / (4 * D)); return K / K.sum(0, keepdims=True)
def lead(S):
    v, w = np.linalg.eigh((S + S.T) / 2); psi = w[:, -1]; return np.log(v[-1]), psi * np.sign(psi.sum())
rng = np.random.default_rng(5); M = 50; x = np.arange(M)
z = 3.0 * np.exp(-0.5 * ((x - 20) / 4.0) ** 2) + 0.5 * rng.standard_normal(M)
D, g = 3.0, 0.3; ell = g * z; K = Kmat(M, D); E = np.exp(ell); h = np.exp(ell / 2)
# (1)
S = np.diag(h) @ K @ np.diag(h); S_entry = h[:, None] * K * h[None, :]
lam0, psi = lead(S)
out.append(f"(1) kernel of S: matrix product against e^(ell(s')/2) p_xi(s'-s) e^(ell(s)/2): {np.max(np.abs(S - S_entry)):.1e}; symmetric to {np.max(np.abs(S - S.T)):.1e}; "
           f"smallest entry {S.min():.2e} (positive); psi_0 > 0 everywhere: {bool((psi > 0).all())}")
# (2) held record, long stretch
T = 200; pis = [np.ones(M) / M]
for t in range(T): p_ = E * (K @ pis[-1]); pis.append(p_ / p_.sum())
betas = [np.ones(M)]
for t in range(T): b_ = K.T @ (E * betas[0]); betas.insert(0, b_ / b_.sum())
t = T // 2; J = (betas[t + 1] * E)[:, None] * K * pis[t][None, :]                                       # joint p(s_{t+1}=s', s_t=s | all) up to a constant
cond_bf = J / J.sum(0, keepdims=True)
cond_25 = np.exp(-lam0) * psi[:, None] / psi[None, :] * S
out.append(f"(2) Eq. 25, held record, middle of {T} samples: against the brute-force conditional {np.max(np.abs(cond_25 - cond_bf)):.1e}; columns sum to 1 within "
           f"{np.max(np.abs(cond_25.sum(0) - 1)):.1e}; psi_0^2 carried into itself within {np.max(np.abs(cond_25 @ psi ** 2 - psi ** 2)):.1e}")
# (3) records that change, short stretch, general form
T2 = 6; ells = [g * (z + rng.standard_normal(M)) for _ in range(T2 + 1)]
pis = [np.ones(M) / M]
for t in range(1, T2 + 1): pis.append(np.exp(ells[t]) * (K @ pis[-1]))
betas = [np.ones(M)]
for t in range(T2, 0, -1): betas.insert(0, K.T @ (np.exp(ells[t]) * betas[0]))
t = 2; J = (betas[t + 1] * np.exp(ells[t + 1]))[:, None] * K * pis[t][None, :]; cond_bf = J / J.sum(0, keepdims=True)
cond_gen = (betas[t + 1] * np.exp(ells[t + 1]))[:, None] * K / betas[t][None, :]
out.append(f"(3) general form with beta, records that change: against the brute-force conditional {np.max(np.abs(cond_gen - cond_bf)):.1e}")
# (4) mean step of the walk given the records; x in [0, 40), structure of width 2
for Dx, a_ in ((0.05, 0.1), (0.01, 0.04), (0.002, 0.02)):
    Mf = int(40.0 / a_); xf = np.arange(Mf) * a_; zf = 3.0 * np.exp(-0.5 * ((xf - 20) / 2.0) ** 2)
    Kf = Kmat(Mf, Dx / a_ ** 2); i = int(18.5 / a_); dst = ((np.arange(Mf) - i + Mf // 2) % Mf - Mf // 2) * a_
    for gamma in (0.05, 1.0):
        ellf = gamma * zf; hf = np.exp(ellf / 2); Sf = hf[:, None] * Kf * hf[None, :]; l0, ps = lead(Sf)
        col = ps * Sf[:, i]; mean = (col * dst).sum() / col.sum(); beta = ps * np.exp(-ellf / 2)
        gl = lambda f: (np.log(f[i + 1]) - np.log(f[i - 1])) / (2 * a_)
        out.append(f"(4) held record, D = {Dx}, record strength {gamma}: mean step / 2D measured {mean / (2 * Dx):.4f}; grad ln psi_0 = {gl(ps):.4f}; grad ln beta = grad ln(e^(-ell/2) psi_0) = {gl(beta):.4f}")
Mf = 400; a_ = 0.1; Dx = 0.05; xf = np.arange(Mf) * a_; Kf = Kmat(Mf, Dx / a_ ** 2); T3 = 8; i = 185; tt = 3
ells = [0.5 * (3.0 * np.exp(-0.5 * ((xf - 20 - 0.3 * k) / 2.0) ** 2) + 0.3 * rng.standard_normal(Mf)) for k in range(T3 + 1)]
betas = [np.ones(Mf)]
for t_ in range(T3, 0, -1): b_ = Kf.T @ (np.exp(ells[t_]) * betas[0]); betas.insert(0, b_ / b_.max())
col = Kf[:, i] * np.exp(ells[tt + 1]) * betas[tt + 1]; dst = ((np.arange(Mf) - i + Mf // 2) % Mf - Mf // 2) * a_
mean = (col * dst).sum() / col.sum(); gb = (np.log(betas[tt][i + 1]) - np.log(betas[tt][i - 1])) / (2 * a_)
out.append(f"(4) records that change, sample {tt} of {T3}: mean step / 2D measured {mean / (2 * Dx):.4f}; grad ln beta_t = {gb:.4f}")
# (5) Eq. 26
def lam_of(theta, Dv=D):
    Kt = Kmat(M, Dv); hh = np.exp(theta * z / 2); return lead(hh[:, None] * Kt * hh[None, :])
th, dth = g, 1e-5
l_p, _ = lam_of(th + dth); l_m, _ = lam_of(th - dth); fd = (l_p - l_m) / (2 * dth)
lam0, psi = lam_of(th); hf_ = (psi ** 2 * z).sum(); one = np.exp(th * z / 2) * psi; one = one / one.sum(); one_sided = (one * z).sum()
def logev(theta, T=400):
    p_ = np.ones(M) / M; L = 0.0; Ee = np.exp(theta * z)
    for _ in range(T): p_ = Ee * (K @ p_); n = p_.sum(); L += np.log(n); p_ /= n
    return L / T
fd_ev = (logev(th + 1e-4) - logev(th - 1e-4)) / 2e-4
out.append(f"(5) Eq. 26, theta in ell: finite difference {fd:.8f}; integral of psi_0^2 dell/dtheta {hf_:.8f}; with the one-sided posterior instead {one_sided:.8f}; "
           f"(1/T) d ln p(z_1:T)/d theta on 400 samples {fd_ev:.6f}")
lD_p, _ = lam_of(th, D + 1e-4); lD_m, _ = lam_of(th, D - 1e-4)
out.append(f"(5) theta = D, an unknown of the step: finite difference d lambda_0/dD = {(lD_p - lD_m) / 2e-4:.6f}; the formula of Eq. 26 gives 0 (ell does not depend on D)")
open("check_driven_and_derivative_results.txt", "w").write("\n".join(out)); print("\n".join(out))
