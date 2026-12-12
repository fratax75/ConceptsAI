"""
Learning as a field: the order and strength of the field term, chosen by the data (Section 4.1 of the main text, working).

One component of the context, uniform on [-1, 1]; B = 20, 50, 200 samples; responses tanh(8x), max(0, x), |x|, sin(3 pi x), without noise and with
noise of standard deviation 0.02; 5 records each, medians. The field is computed on a periodic grid of 512 nodes on [-1.5, 1.5] (margins free).
Field terms of order m = 1, 2, 3 (energy of the m-th derivative, finite differences), their order and strength chosen in three ways:
  LOO       leave-one-out error on the record (exact for a linear field);
  Stein     the unbiased estimate of the error, record error + 2 s^2 tr(S)/B, s^2 from pseudo-residuals of three neighbours;
  evidence  the Bayesian evidence of the Gaussian field (prior precision lambda times the field term; the level, which the field term leaves
            free, of prior variance 100, matched to responses of order one; a jitter of 1e-12 of the largest eigenvalue of the covariance at the
            samples, at the level of rounding), maximised over the order, the strength and the noise variance;
  oracle    the best order and strength on the error on new contexts (a bound, not a method).
Wavelet fields with the quadratic penalty sum_j 2^(2 j s)|d_jk|^2, Daubechies 8, s and strength by leave-one-out.
Baselines: the field of first derivatives with the strength of the clouds, no tuning; the kernel average (the exact average over the clouds).
Printed: the error on new contexts against the response without noise; for each choice the order chosen (median).
"""
import numpy as np, pywt
rng = np.random.default_rng(11)
M = 512; g = np.linspace(-1.5, 1.5, M, endpoint=False); h = g[1] - g[0]; xt = np.linspace(-1, 1, 2001)
funcs = {"tanh(8x)": lambda x: np.tanh(8 * x), "max(0,x)": lambda x: np.maximum(0, x), "|x|": lambda x: np.abs(x), "sin(3 pi x)": lambda x: np.sin(3 * np.pi * x)}
def diffop(m):
    D = np.eye(M)
    for _ in range(m): D = (np.roll(np.eye(M), -1, 1) - np.eye(M)) @ D
    return D / h ** m
P = {m: diffop(m).T @ diffop(m) * h for m in (1, 2, 3)}
EIG = {m: np.linalg.eigh(P[m]) for m in (1, 2, 3)}
def synth(W):
    lev = pywt.dwt_max_level(M, pywt.Wavelet(W).dec_len); cs = pywt.wavedec(np.zeros(M), W, mode="periodization", level=lev); arr, sl = pywt.coeffs_to_array(cs)
    Wt = np.zeros((M, arr.size))
    for i in range(arr.size):
        a = np.zeros(arr.size); a[i] = 1; Wt[:, i] = pywt.waverec(pywt.array_to_coeffs(a, sl, output_format="wavedec"), W, mode="periodization")
    level = np.zeros(arr.size, int)
    for j, s_ in enumerate(sl[1:], start=1): level[s_["d"]] = j
    return Wt, level
WAV = {W: synth(W) for W in ("db8",)}
def interp(X):
    j = ((X + 1.5) / h).astype(int); f = (X - g[j]) / h; A = np.zeros((len(X), M)); A[np.arange(len(X)), j] = 1 - f; A[np.arange(len(X)), (j + 1) % M] += f; return A
def err(u, F): return np.mean((np.interp(xt, g, u) - F(xt)) ** 2)
def lin(A, Pen, Y, B):
    H = A.T @ A / B + Pen + 1e-12 * np.eye(Pen.shape[0]); Z = np.linalg.solve(H, A.T / B); S = A @ Z; return Z, S
def noise_est(X, Y):
    o = np.argsort(X); xs, ys = X[o], Y[o]; a = (xs[2:] - xs[1:-1]) / (xs[2:] - xs[:-2]); b = (xs[1:-1] - xs[:-2]) / (xs[2:] - xs[:-2])
    e = a * ys[:-2] + b * ys[2:] - ys[1:-1]; return np.mean(e ** 2 / (a ** 2 + b ** 2 + 1))
import sys
lams = 10.0 ** np.arange(-14, 2.1, 1.0)
out = {}
SEL = None if len(sys.argv) < 4 else (float(sys.argv[1]), sys.argv[2], int(sys.argv[3]))   # optional: one case, e.g. 0.02 "tanh(8x)" 200
for noise in (0.0, 0.02):
    for name, F in funcs.items():
        for B in (20, 50, 200):
            if SEL is not None and (noise, name, B) != SEL: continue
            rng = np.random.default_rng(abs(hash((noise, name, B))) % 2**32)                 # one seed per case (run with PYTHONHASHSEED=0)
            rows = []
            for rep in range(5):
                X = rng.uniform(-1, 1, B); Y = F(X) + noise * rng.standard_normal(B); A = interp(X); s2 = noise_est(X, Y)
                res = {}
                # baselines
                sc = (2.0 / B) ** 2 / 12; Z, S = lin(A, P[1] * 0.5 * sc, Y, B); res["clouds"] = (err(Z @ Y, F), 1)
                K = np.exp(-(g[:, None] - X[None, :]) ** 2 / (2 * sc)); res["kernel"] = (err((K @ Y) / np.maximum(K.sum(1), 1e-300), F), 0)
                best = {k: (np.inf, None, None) for k in ("LOO", "Stein", "oracle")}
                for m in (1, 2, 3):
                    for lg in lams:
                        Z, S = lin(A, lg * P[m], Y, B); fit = S @ Y; u = Z @ Y; e_new = err(u, F)
                        loo = np.mean(((Y - fit) / (1 - np.diag(S))) ** 2); stein = np.mean((Y - fit) ** 2) + 2 * s2 * np.trace(S) / B
                        for k, v in (("LOO", loo), ("Stein", stein), ("oracle", e_new)):
                            if v < best[k][0]: best[k] = (v, e_new, m)
                for k in best: res[k] = (best[k][1], best[k][2])
                # evidence: y ~ N(0, s2 I + A Qinv A^T), Q = lam P_m + 1e-6 I
                beste = (-np.inf, None, None)
                for m in (1, 2, 3):
                    ev, V = EIG[m]; AV = A @ V; i0 = int(np.argmin(ev))
                    for lg in lams:
                        den = lg * np.maximum(ev, 0); den[i0] = 1e-2                       # the constant mode, free, of prior variance 100
                        C0 = (AV / den) @ AV.T; C0 = 0.5 * (C0 + C0.T); jit = 1e-12 * np.linalg.eigvalsh(C0)[-1]
                        for sn in 10.0 ** np.arange(-10, -1.9, 1.0):
                            C = C0 + (sn + jit) * np.eye(B)
                            try: L = np.linalg.cholesky(C)
                            except np.linalg.LinAlgError: continue
                            al = np.linalg.solve(L, Y); lev = -0.5 * al @ al - np.sum(np.log(np.diag(L)))
                            if lev > beste[0]: beste = (lev, (m, lg, sn), None)
                m, lg, sn = beste[1]; ev, V = EIG[m]; den = lg * np.maximum(ev, 0); den[int(np.argmin(ev))] = 1e-2; Qi = (V / den) @ V.T
                C0 = A @ Qi @ A.T; C0 = 0.5 * (C0 + C0.T); jit = 1e-12 * np.linalg.eigvalsh(C0)[-1]
                u = Qi @ A.T @ np.linalg.solve(C0 + (sn + jit) * np.eye(B), Y); res["evidence"] = (err(u, F), m)
                # wavelets, quadratic penalty, leave-one-out
                for W, (Wt, level) in WAV.items():
                    AW = A @ Wt; bw = (np.inf, None)
                    for s in (0.5, 1, 1.5, 2, 2.5, 3):
                        wts = np.where(level == 0, 0.0, 2.0 ** (2 * s * level))
                        for lg in np.arange(-16, 0.1, 1.0):
                            Z, S = lin(AW, np.diag(10.0 ** lg * wts), Y, B); fit = S @ Y
                            loo = np.mean(((Y - fit) / (1 - np.diag(S))) ** 2)
                            if loo < bw[0]: bw = (loo, err(Wt @ (Z @ Y), F))
                    res[W] = (bw[1], s)
                rows.append(res)
            keys = rows[0].keys()
            med = {k: (np.median([r[k][0] for r in rows]), np.median([r[k][1] for r in rows])) for k in keys}
            out[(noise, name, B)] = med
            print(f"noise {noise:.2f} {name:12s} B={B:4d}: " + " | ".join(f"{k} {v[0]:.1e}" + (f" (m={v[1]:.0f})" if k in ('LOO', 'Stein', 'evidence', 'oracle') else "") for k, v in med.items()), flush=True)
