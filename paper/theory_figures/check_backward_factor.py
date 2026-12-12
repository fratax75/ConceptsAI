"""
check_backward_factor.py -- the backward factor beta_t of SI S5 ("A record that is held"), equation check section 2, 2026-12-02.

beta_t(s) = p(z_{t+1:T} | s_t = s), claimed to obey beta_t = e^{D p p} e^{ell} beta_{t+1}, "the adjoint of T".
A ring of M = 6 frames, T = 5 samples, records that CHANGE from sample to sample (ell_t random), so that every path of the frame (6^6) can be summed.
(1) beta_t by brute force over the paths s_{t+1}..s_T, against the recursion beta_t(s) = sum_{s'} p_xi(s' - s) exp(ell_{t+1}(s')) beta_{t+1}(s'), beta_T = 1,
    i.e. beta_t = K^T E_{t+1} beta_{t+1} (K[s', s] = p_xi(s' - s) the forward step, E = diag(exp ell)); for a symmetric step K^T = K.
(2) the posterior of the frame given ALL the records, p(s_t | z_{1:T}), by brute force, against pi_t * beta_t normalised.
(3) the same with an ASYMMETRIC step (a drift): the recursion with K^T (the adjoint) against the recursion with K (not transposed).
(5) the evidence cut at every sample: integral of pi_t beta_t = p(z_{1:T}) for t = 0..T (records that change, step with a drift).
(4) a held record (the same ell at every sample), long stretch T = 60 on a ring of 40: beta_t against e^{-ell/2} psi_0 of S = e^{ell/2} K e^{ell/2}, and the posterior against psi_0^2.
Usage: python3 check_backward_factor.py
"""
import itertools, numpy as np
rng = np.random.default_rng(2); out = []
def step(M, drift=0.0, width=1.0):
    d = (np.arange(M) + M // 2) % M - M // 2; p = np.exp(-0.5 * ((d - drift) / width) ** 2); return p / p.sum()      # p_xi indexed by the step (s' - s) mod M
def Kmat(p):
    M = len(p); return np.array([[p[(a - b) % M] for b in range(M)] for a in range(M)])                               # K[s', s] = p_xi(s' - s)
for drift in (0.0, 0.8):
    M, T = 6, 5; p = step(M, drift); K = Kmat(p); ell = rng.normal(0, 1, (T + 1, M)); pi0 = rng.random(M); pi0 /= pi0.sum()
    # brute force: weight of every path s_0..s_T
    W = {}
    for path in itertools.product(range(M), repeat=T + 1):
        w = pi0[path[0]]
        for t in range(1, T + 1): w *= p[(path[t] - path[t - 1]) % M] * np.exp(ell[t][path[t]])
        W[path] = w
    tt = 2                                                                                            # check at an interior sample
    beta_bf = np.zeros(M)
    for s in range(M):                                                                                # p(z_{t+1:T} | s_t = s): paths from s, without pi0 and the first t samples
        for tail in itertools.product(range(M), repeat=T - tt):
            w = 1.0; prev = s
            for k, s2 in enumerate(tail):
                w *= p[(s2 - prev) % M] * np.exp(ell[tt + 1 + k][s2]); prev = s2
            beta_bf[s] += w
    post_bf = np.zeros(M)
    for path, w in W.items(): post_bf[path[tt]] += w
    post_bf /= post_bf.sum()
    beta_adj = np.ones(M); beta_noT = np.ones(M)
    for t in range(T, tt, -1):
        beta_adj = K.T @ (np.exp(ell[t]) * beta_adj); beta_noT = K @ (np.exp(ell[t]) * beta_noT)
    pi = pi0.copy()
    for t in range(1, tt + 1): pi = np.exp(ell[t]) * (K @ pi)
    post = pi * beta_adj; post /= post.sum()
    rel = lambda x, y: np.max(np.abs(x - y) / np.abs(y))
    tag = "symmetric step" if drift == 0 else f"asymmetric step (drift {drift})"
    out.append(f"{tag}: beta_t by the recursion with the adjoint K^T against the sum over all paths {rel(beta_adj, beta_bf):.1e}; "
               f"with K not transposed {rel(beta_noT, beta_bf):.1e}; posterior given all the records, pi_t beta_t against the sum over all paths {rel(post, post_bf):.1e}")
# (4) a held record, long stretch
M, T = 40, 60; p = step(M, 0.0, 2.0); K = Kmat(p); x = np.arange(M); ell = 1.5 * np.exp(-0.5 * ((x - 15) / 3.0) ** 2) + 0.2 * rng.standard_normal(M)
E = np.exp(ell); S = np.sqrt(E)[:, None] * K * np.sqrt(E)[None, :]; val, vec = np.linalg.eigh(S); psi = np.abs(vec[:, -1])
beta = np.ones(M)
for t in range(T, T // 2, -1): beta = K.T @ (E * beta)
pi = np.ones(M) / M
for t in range(1, T // 2 + 1): pi = E * (K @ pi)
nb = lambda v: v / np.linalg.norm(v)
post = pi * beta; post /= post.sum()
out.append(f"held record, ring of {M}, {T} samples, middle sample: beta_t against e^(-ell/2) psi_0, largest difference after normalising {np.max(np.abs(nb(beta) - nb(psi / np.sqrt(E)))):.1e}; "
           f"posterior against psi_0^2 {np.max(np.abs(post - psi ** 2 / (psi ** 2).sum())):.1e}")
open("check_backward_factor_results.txt", "w").write("\n".join(out)); print("\n".join(out))

# (5) the evidence cut at every sample
M, T = 6, 5; p = step(M, 0.8); K = Kmat(p); ell = rng.normal(0, 1, (T + 1, M)); pi0 = rng.random(M); pi0 /= pi0.sum()
pis = [pi0.copy()]
for t in range(1, T + 1): pis.append(np.exp(ell[t]) * (K @ pis[-1]))
betas = [np.ones(M)]
for t in range(T, 0, -1): betas.insert(0, K.T @ (np.exp(ell[t]) * betas[0]))
cuts = np.array([pis[t] @ betas[t] for t in range(T + 1)]); ev = pis[T].sum()
out.append(f"the evidence cut at each of the samples 0..{T}: integral of pi_t beta_t / p(z_1:T) = " + ", ".join(f"{c / ev:.15f}" for c in cuts))
open("check_backward_factor_results.txt", "w").write("\n".join(out)); print("\n".join(out))
