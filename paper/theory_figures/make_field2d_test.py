"""
Learning as a field in two components of the context (Section 4.1 of the main text, working).

Contexts uniform on [-1, 1]^2; responses tanh(4(x1+x2)) (a smooth ridge), max(0, x1) (a kink along a line), sqrt(x1^2+x2^2) (a cone, a kink at a point),
sin(2 pi x1) cos(pi x2) (smooth); B = 50, 200, 800 samples, without noise and with noise of standard deviation 0.02; records repeated, medians.
The field lives on a periodic grid of n x n nodes on [-1.25, 1.25]^2 (margins free), interpolated bilinearly to the samples. The field term of order m is
u^T L^m u, L the discrete Laplacian (minus), diagonal in Fourier space; the field is the mean of the Gaussian field of precision (L^m + eps)/tau^2 given the samples
with noise variance s^2, u = tau^2 (L^m+eps)^-1 A^T (tau^2 C0 + s^2)^-1 y, C0 = A (L^m+eps)^-1 A^T.
Rules for the order m in {1, 2, 3} and the strength: leave-one-out on the record, the unbiased estimate of the error (s^2 from pseudo-residuals of the nearest
neighbours), the evidence (maximised over m, tau^2 and s^2), and the best (knowing the response). Baseline: m = 1 with the strength of the clouds, Sigma = A_cell/(4 pi)
per direction, A_cell = 4/B (the cell of a sample taken as a disc), p_bar = 1/4.
Part 1, the condition m > N/2: with N = 2, the field of first derivatives of a point source diverges as a logarithm, so that at a fixed strength the field of order 1
depends on the grid, that of order 2 does not; printed, the error on new contexts for grids of 40, 80 and 160 nodes per side.
Usage: python3 make_field2d_test.py part1 | python3 make_field2d_test.py NOISE FUNC B NREP
"""
import sys, numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
funcs = {"ridge": lambda X: np.tanh(4 * (X[:, 0] + X[:, 1])), "kink": lambda X: np.maximum(0, X[:, 0]),
         "cone": lambda X: np.hypot(X[:, 0], X[:, 1]), "smooth": lambda X: np.sin(2 * np.pi * X[:, 0]) * np.cos(np.pi * X[:, 1])}
g1 = np.linspace(-1, 1, 81); TX = np.array(np.meshgrid(g1, g1)).reshape(2, -1).T
def setup(n):
    g = np.linspace(-1.25, 1.25, n, endpoint=False); h = g[1] - g[0]
    k = np.arange(n); mu1 = 4 / h ** 2 * np.sin(np.pi * k / n) ** 2; MU = mu1[:, None] + mu1[None, :]
    return g, h, MU
def interp(X, g, h, n):
    fx = (X[:, 0] + 1.25) / h; fy = (X[:, 1] + 1.25) / h; i = fx.astype(int); j = fy.astype(int); a = fx - i; b = fy - j
    rows = np.repeat(np.arange(len(X)), 4); cols = np.stack([i * n + j, ((i + 1) % n) * n + j, i * n + (j + 1) % n, ((i + 1) % n) * n + (j + 1) % n], 1).ravel()
    vals = np.stack([(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b], 1).ravel()
    return csr_matrix((vals, (rows, cols)), shape=(len(X), n * n))
def apply_inv(V, MU, m, n, eps=1e-2):                         # (L^m)^-1 applied to columns of V (n*n x k); the constant mode, free, gets the small precision eps
    D = MU ** m; D[0, 0] = eps
    W = V.T.reshape(-1, n, n); F = np.fft.fft2(W) / D[None]; return np.real(np.fft.ifft2(F)).reshape(-1, n * n).T
def noise_est(X, Y):
    _, idx = cKDTree(X).query(X, k=4); P = Y[idx[:, 1:]]                       # residual of each response against the plane through its 3 neighbours
    e = []
    for t in range(len(X)):
        M = np.c_[np.ones(3), X[idx[t, 1:]] - X[t]]
        try: c = np.linalg.solve(M, P[t])
        except np.linalg.LinAlgError: continue
        w = np.linalg.solve(M.T, np.array([1.0, 0, 0])); e.append((Y[t] - c[0]) ** 2 / (1 + w @ w))
    return np.median(e) / 0.455                                                  # median of a chi-square with one degree, robust to the curvature
def field_fns(X, n, m):
    g, h, MU = setup(n); A = interp(X, g, h, n); T = interp(TX, g, h, n)
    Z0 = apply_inv(A.T.toarray(), MU, m, n); C0 = A @ Z0; C0 = 0.5 * (C0 + C0.T); TZ = T @ Z0
    ev, V = np.linalg.eigh(C0); ev = np.maximum(ev, 0)
    return ev, V, TZ
def run_case(noise, name, B, nrep, n=64):
    F = funcs[name]; rng = np.random.default_rng(abs(hash((noise, name, B))) % 2 ** 32); res = []
    ft = F(TX)
    for rep in range(nrep):
        X = rng.uniform(-1, 1, (B, 2)); Y = F(X) + noise * rng.standard_normal(B); s2e = max(noise_est(X, Y), 1e-12)
        best = {k: (np.inf, None, None) for k in ("LOO", "Stein", "evidence", "oracle")}
        for m in (1, 2, 3):
            ev, V, TZ = field_fns(X, n, m); Vy = V.T @ Y
            for r in 10.0 ** np.arange(-12, 2.1, 0.5):            # r = s^2 / tau^2
                d = 1 / (ev + r); Kinv_y = V @ (d * Vy); Kinv_diag = np.einsum('ij,j,ij->i', V, d, V)
                fit = Y - r * Kinv_y; e_new = np.mean((TZ @ Kinv_y - ft) ** 2)
                loo = np.mean((Kinv_y / Kinv_diag) ** 2); trS = np.sum(ev / (ev + r)); stein = np.mean((Y - fit) ** 2) + 2 * s2e * trS / B
                for k, v in (("LOO", loo), ("Stein", stein), ("oracle", e_new)):
                    if v < best[k][0]: best[k] = (v, e_new, m)
                for s2 in 10.0 ** np.arange(-10, -1.9, 1.0):        # evidence: tau^2 = s2 / r
                    tau2 = s2 / r; lam = tau2 * ev + s2 + 1e-12 * tau2 * ev.max()        # jitter at the level of rounding, relative to the largest eigenvalue
                    lev = -0.5 * np.sum(Vy ** 2 / lam) - 0.5 * np.sum(np.log(lam))
                    if -lev < best["evidence"][0]: best["evidence"] = (-lev, e_new, m)
        # baseline: order 1 with the strength of the clouds: (1/2)|y - A u|^2 + (B p_bar Sigma h^2 / 2) u^T L u  ->  r = B p_bar Sigma h^2
        g, h, MU = setup(n); Sig = (4.0 / B) / (4 * np.pi); r = B * 0.25 * Sig * h ** 2
        ev, V, TZ = field_fns(X, n, 1); d = 1 / (ev + r); e_cl = np.mean((TZ @ (V @ (d * (V.T @ Y))) - ft) ** 2)
        res.append([e_cl, best["LOO"][1], best["Stein"][1], best["evidence"][1], best["oracle"][1], best["LOO"][2], best["Stein"][2], best["evidence"][2], best["oracle"][2]])
    r = np.median(np.array(res), 0)
    print(f"noise {noise:.2f} {name:7s} B={B:4d}: clouds {r[0]:.1e} | LOO {r[1]:.1e} (m={r[5]:.0f}) | Stein {r[2]:.1e} (m={r[6]:.0f}) | evidence {r[3]:.1e} (m={r[7]:.0f}) | oracle {r[4]:.1e} (m={r[8]:.0f})", flush=True)
def part1():
    rng = np.random.default_rng(1); X = rng.uniform(-1, 1, (50, 2)); Y = funcs["ridge"](X); ft = funcs["ridge"](TX)
    for m, r0 in ((1, 1e-3), (2, 1e-6)):
        out = []
        for n in (40, 80, 160):
            g, h, MU = setup(n); ev, V, TZ = field_fns(X, n, m)
            r = r0 * (h / (2.5 / 80)) ** 2                                              # the same continuum field term on every grid: h^2 u^T L^m u
            d = 1 / (ev + r); u_t = TZ @ (V @ (d * (V.T @ Y))); out.append(np.mean((u_t - ft) ** 2))
        print(f"part 1, order m = {m}: error on new contexts for 40, 80, 160 nodes per side: " + ", ".join(f"{e:.2e}" for e in out), flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "part1": part1()
    else: run_case(float(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
