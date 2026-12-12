"""
check_density_operator.py -- the density operator of the frame. Equation check section 18, 2026-12-03.

(1) A STREAM. rho_t = |pi_t><beta_t| / <beta_t|pi_t>, pi_t the probability of the records up to t with the frame, beta_t that of the records after t given the frame.
    Then: trace 1; rho^2 = rho (a pure state); its diagonal is the posterior of the frame given all the records; rho_{t+1} T_{t+1} = T_{t+1} rho_t (the equation of Lax, of von
    Neumann without the i); the derivative of the evidence in any unknown of ell is sum_t Tr(rho_t d ell_t) (Eq. 26 for a stream).
(2) A RECORD THAT IS HELD, FOR T SAMPLES. rho_T = S^T / Tr S^T, the state of Gibbs with the number of samples as the inverse of the temperature: its weights on the structures
    are e^{lambda_a T} / sum, its purity Tr rho^2 = sum W^2, its entropy -sum W ln W; pure (psi_0 psi_0) as T grows.
(3) A KIND THAT PERSISTS, AND A KIND FOR EACH SAMPLE. Two records in the reference frame; streams made with ONE of them. Model A (Eq. 43): the kind is drawn anew at every sample,
    ell = ln sum_c rho_c e^{ell_c}: one operator, a pure state. Model B: the kind is the same along the stream: p(z) = sum_c rho_c p(z | c), a mixed state with the weights
    w_c = rho_c Z_c / sum. The evidence of each and the weight that B gives to the true kind.
Usage: python3 check_density_operator.py
"""
import numpy as np
from scipy.linalg import eigh
out = []
def P(s):
    out.append(s); print(s, flush=True)
rng = np.random.default_rng(5)
n = 96; x = np.arange(n); dist = (x[:, None] - x[None, :] + n / 2) % n - n / 2
def kernel(D): K = np.exp(-dist ** 2 / (4 * D)); return K / K.sum(0, keepdims=True)
bump = lambda c, hh, w: hh * np.exp(-0.5 * (((x - c + n / 2) % n - n / 2) / w) ** 2)
def passes(ells, K):
    T = len(ells); pi = np.zeros((T, n)); be = np.zeros((T, n)); lz = 0.0
    p = np.ones(n) / n
    for t in range(T):
        p = np.exp(ells[t]) * (K @ p) if t else np.exp(ells[t]) * p; c = p.sum(); lz += np.log(c); p = p / c; pi[t] = p
    b = np.ones(n); be[T - 1] = b
    for t in range(T - 2, -1, -1):
        b = K.T @ (np.exp(ells[t + 1]) * b); b = b / b.sum(); be[t] = b
    return pi, be, lz
# ---------------------------------------------------------------- (1)
D, gam, sig, T = 1.5, 1.0, 0.6, 14; K = kernel(D); zbar = bump(40, 1.0, 3.0); path = np.cumsum(rng.normal(0, np.sqrt(2 * D), T)).round().astype(int)
recs = np.array([np.roll(zbar, path[t]) + sig * rng.normal(size=n) for t in range(T)])
ell_of = lambda g_: [g_ * recs[t] / sig ** 2 for t in range(T)]
pi, be, lz = passes(ell_of(gam), K)
rho = [np.outer(pi[t], be[t]) / (be[t] @ pi[t]) for t in range(T)]
tr = max(abs(np.trace(r) - 1) for r in rho); idem = max(np.abs(r @ r - r).max() for r in rho); post = [pi[t] * be[t] / (pi[t] @ be[t]) for t in range(T)]
diag = max(np.abs(np.diag(rho[t]) - post[t]).max() for t in range(T))
lax = max(np.abs(rho[t + 1] @ (np.exp(ell_of(gam)[t + 1])[:, None] * K) - (np.exp(ell_of(gam)[t + 1])[:, None] * K) @ rho[t]).max() / np.abs(rho[t]).max() for t in range(T - 1))
eps = 1e-5; fd = (passes(ell_of(gam + eps), K)[2] - passes(ell_of(gam - eps), K)[2]) / (2 * eps); hf = sum(np.trace(rho[t] @ np.diag(recs[t] / sig ** 2)) for t in range(T))
P(f"(1) a stream of {T} records: |Tr rho - 1| {tr:.1e}; |rho^2 - rho| {idem:.1e}; |diag rho - posterior| {diag:.1e}; |rho_(t+1) T - T rho_t| / |rho| {lax:.1e}; "
  f"d ln p / d gamma = {fd:.6f}, sum_t Tr(rho_t d ell_t) = {hf:.6f}")
# ---------------------------------------------------------------- (2)
D = 1.0; K = kernel(D); ell = bump(28, 1.0, 3.0) + bump(68, 0.9, 3.0); S = np.exp(ell / 2)[:, None] * K * np.exp(ell / 2)[None, :]; S = (S + S.T) / 2
ev, vec = eigh(S); lam = np.log(ev[::-1]); vec = vec[:, ::-1]; mA = np.abs(x - 28) < 14; mB = np.abs(x - 68) < 14
P(f"(2) a record held, two structures: lambda_0, lambda_1, lambda_2 = {lam[0]:.5f}, {lam[1]:.5f}, {lam[2]:.5f}; psi_0^2 on the first structure {(vec[:, 0] ** 2)[mA].sum():.4f}, "
  f"psi_1^2 on the second {(vec[:, 1] ** 2)[mB].sum():.4f}")
for T in (2, 5, 10, 20, 50, 200):
    w = np.exp(T * (lam - lam[0])); w = w / w.sum(); rhoT = (vec * w) @ vec.T; d = np.diag(rhoT)
    P(f"     T = {T:3d}: weight on the two structures from the diagonal of rho_T {d[mA].sum():.4f}, {d[mB].sum():.4f}; e^(lambda T)/sum: {w[0]:.4f}, {w[1]:.4f}; "
      f"purity Tr rho^2 {np.trace(rhoT @ rhoT):.4f}; entropy {-(w[w > 1e-300] * np.log(w[w > 1e-300])).sum():.4f}")
# ---------------------------------------------------------------- (3)
D, sig, T = 1.0, 0.8, 40; K = kernel(D); zb = [bump(48, 1.0, 2.0), bump(44, 0.7, 2.0) + bump(53, 0.7, 2.0)]; rho_c = np.array([0.5, 0.5]); res = []
shifts = lambda zc: np.array([np.roll(zc, k) for k in range(n)])                # row k: the record in the reference frame carried by k
for rep in range(40):
    c = rep % 2; path = np.cumsum(rng.normal(0, np.sqrt(2 * D), T)).round().astype(int); recs = np.array([np.roll(zb[c], path[t]) + sig * rng.normal(size=n) for t in range(T)])
    lc = [np.array([-((recs[t][None, :] - shifts(zb[k])) ** 2).sum(1) / (2 * sig ** 2) + (recs[t] ** 2).sum() / (2 * sig ** 2) for t in range(T)]) for k in range(2)]
    ZB = np.array([passes(list(lc[k]), K)[2] for k in range(2)]); lzB = np.logaddexp(np.log(rho_c[0]) + ZB[0], np.log(rho_c[1]) + ZB[1])
    lA = np.logaddexp(np.log(rho_c[0]) + lc[0], np.log(rho_c[1]) + lc[1]); lzA = passes(list(lA), K)[2]
    res.append((lzB - lzA, np.exp(np.log(rho_c[c]) + ZB[c] - lzB)))
res = np.array(res)
P(f"(3) 40 streams of {T} records, one kind along each: ln p of the kind that persists minus ln p of a kind for each sample: mean {res[:, 0].mean():.2f}, least {res[:, 0].min():.2f} "
  f"(ln 2 x (T - 1) = {np.log(2) * (T - 1):.2f} is the most it can be); weight of the true kind in the mixed state: mean {res[:, 1].mean():.4f}, least {res[:, 1].min():.4f}")
open("check_density_operator_results.txt", "w").write("\n".join(out) + "\n")
