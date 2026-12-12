"""
Learning as a field: which field term, without noise (Section 4.1 of the main text, working).

One component of the context, uniform on [-1, 1]; B samples of the response without noise. The field is computed on a periodic grid of 512 nodes on [-1.5, 1.5]
(the margins free, so that the wavelet transform, periodised, does not wrap the response), interpolated linearly to the samples. Five field terms:
  1. first derivatives, the strength of the clouds (Eq. (16), uniform clouds), no tuning;
  2. the exact average over a Gaussian cloud of the same second moment, not expanded: its minimum is the kernel average of Nadaraya and Watson;
  3. derivatives of order m = 1, 2, 3 (finite differences), m and the strength chosen by leave-one-out on the record;
  4. wavelets (Daubechies 4), the quadratic penalty sum_j 2^(2 j s) |d_jk|^2, of Sobolev type, s and the strength chosen by leave-one-out;
  5. wavelets, the penalty sum_j 2^(j s) |d_jk|, of Besov type (l1), adaptive, s and the strength chosen by five-fold cross-validation on the record.
Printed: the error on new contexts against the response, medians over 5 records, for tanh(8x), max(0, x), |x| and sin(3 pi x), B = 20, 50, 200; and, for the
wavelet l1 field, the chosen s and the fraction of the fine-scale coefficients that are not zero.
"""
import numpy as np, pywt
rng = np.random.default_rng(5)
M = 512; g = np.linspace(-1.5, 1.5, M, endpoint=False); h = g[1] - g[0]
xt = np.linspace(-1, 1, 2001)
funcs = {"tanh(8x)": lambda x: np.tanh(8 * x), "max(0,x)": lambda x: np.maximum(0, x), "|x|": lambda x: np.abs(x), "sin(3 pi x)": lambda x: np.sin(3 * np.pi * x)}
W = "db4"; LEV = pywt.dwt_max_level(M, pywt.Wavelet(W).dec_len)
def synth_matrix():
    cs = pywt.wavedec(np.zeros(M), W, mode="periodization", level=LEV); arr, sl = pywt.coeffs_to_array(cs)
    Wt = np.zeros((M, arr.size))
    for i in range(arr.size):
        a = np.zeros(arr.size); a[i] = 1; Wt[:, i] = pywt.waverec(pywt.array_to_coeffs(a, sl, output_format="wavedec"), W, mode="periodization")
    level = np.zeros(arr.size, int)                                     # 0 for the scaling coefficients, j = 1.. from coarse to fine
    for j, s_ in enumerate(sl[1:], start=1): level[s_["d"]] = j
    return Wt, level
Wt, level = synth_matrix()
def interp_matrix(X):
    j = ((X + 1.5) / h).astype(int); f = (X - g[j]) / h; A = np.zeros((len(X), M)); A[np.arange(len(X)), j] = 1 - f; A[np.arange(len(X)), (j + 1) % M] += f; return A
def err(u, F): return np.mean((np.interp(xt, g, u) - F(xt)) ** 2)
def diffop(m):
    D = np.eye(M)
    for _ in range(m): D = (np.roll(np.eye(M), -1, 1) - np.eye(M))[:, :] @ D
    return D / h ** m
Dm = {m: diffop(m) for m in (1, 2, 3)}
def linear_fit(A, P, Y, B):                                              # minimise |Y - A u|^2/(2B) + u^T P u /2 ; leave-one-out error
    H = A.T @ A / B + P + 1e-12 * np.eye(P.shape[0]); Z = np.linalg.solve(H, A.T / B); S = A @ Z; fit = S @ Y
    loo = np.mean(((Y - fit) / (1 - np.diag(S))) ** 2); return Z @ Y, loo
def fista(A, Y, B, wts, lam, it=600):
    L = np.linalg.norm(A, 2) ** 2 / B; c = np.zeros(A.shape[1]); z = c.copy(); tk = 1.0
    for _ in range(it):
        grad = A.T @ (A @ z - Y) / B; v = z - grad / L
        cn = np.sign(v) * np.maximum(np.abs(v) - lam * wts / L, 0); tn = (1 + np.sqrt(1 + 4 * tk ** 2)) / 2
        z = cn + (tk - 1) / tn * (cn - c); c, tk = cn, tn
    return c
rows_out = []
for name, F in funcs.items():
    for B in (20, 50, 200):
        res = []
        for rep in range(5):
            X = rng.uniform(-1, 1, B); Y = F(X); A = interp_matrix(X); s_cell = (2.0 / B) ** 2 / 12
            # 1. first derivatives, clouds
            P1 = Dm[1].T @ (0.5 * s_cell * np.eye(M)) @ Dm[1] * h
            u1 = np.linalg.solve(A.T @ A / B + P1 + 1e-12 * np.eye(M), A.T @ Y / B); e1 = err(u1, F)
            # 2. exact cloud average: Nadaraya-Watson
            K = np.exp(-(g[:, None] - X[None, :]) ** 2 / (2 * s_cell)); u2 = (K @ Y) / np.maximum(K.sum(1), 1e-300); e2 = err(u2, F)
            # 3. order m by leave-one-out
            best = (np.inf, None)
            for m in (1, 2, 3):
                for lg in np.arange(-14, 2.1, 1.0):
                    u, loo = linear_fit(A, 10.0 ** lg * Dm[m].T @ Dm[m] * h, Y, B)
                    if loo < best[0]: best = (loo, u, m)
            e3, m3 = err(best[1], F), best[2]
            # 4. wavelet Sobolev, s and strength by leave-one-out
            AW = A @ Wt; best = (np.inf, None)
            for s in (0.5, 1, 1.5, 2, 2.5, 3):
                wts = np.where(level == 0, 0.0, 2.0 ** (2 * s * level))
                for lg in np.arange(-16, 0.1, 1.0):
                    c, loo = linear_fit(AW, np.diag(10.0 ** lg * wts), Y, B)
                    if loo < best[0]: best = (loo, c, s)
            e4 = err(Wt @ best[1], F)
            # 5. wavelet Besov l1, s and strength by five-fold cross-validation
            folds = np.array_split(rng.permutation(B), 5); best = (np.inf, None, None)
            for s in (0.5, 1, 1.5, 2):
                wts = np.where(level == 0, 0.0, 2.0 ** (s * level)); wts /= wts.max()
                for lg in np.arange(-7, -0.9, 0.5):
                    cv = 0
                    for fo in folds:
                        tr = np.setdiff1d(np.arange(B), fo); c = fista(AW[tr], Y[tr], len(tr), wts, 10.0 ** lg, 300); cv += np.sum((AW[fo] @ c - Y[fo]) ** 2)
                    if cv < best[0]: best = (cv, s, lg)
            s5, lg5 = best[1], best[2]; wts = np.where(level == 0, 0.0, 2.0 ** (s5 * level)); wts /= wts.max()
            c5 = fista(AW, Y, B, wts, 10.0 ** lg5, 1500); e5 = err(Wt @ c5, F)
            fine = level >= level.max() - 2; nz = np.mean(np.abs(c5[fine]) > 1e-8)
            res.append((e1, e2, e3, e4, e5, m3, s5, nz))
        r = np.median(np.array(res), 0)
        print(f"{name:12s} B={B:4d}: first-der {r[0]:.1e} | exact cloud {r[1]:.1e} | order m {r[2]:.1e} (m={r[5]:.0f}) | wavelet Sobolev {r[3]:.1e} | wavelet l1 {r[4]:.1e} (s={r[6]:.1f}, fine nonzero {r[7]:.2f})", flush=True)
