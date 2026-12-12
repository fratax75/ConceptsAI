"""
Learning as a field: the field term measured by the clouds together with the Gaussian prior of degree m (Section 4.1 of the main text, Eqs. (16)-(20)).

U = 1/(2B) sum_t (F_t - F(x_t))^2 + 1/2 int p_bar Sigma |grad F|^2 + lambda/2 int |grad^m F|^2, with uniform contexts and the same cloud for every sample
(1 component: Sigma = s_B^2/12, s_B = 2/B the mean spacing; 2 components: Sigma = (4/B)/(4 pi), the cell taken as a disc), p_bar the uniform density.
On a periodic grid (1 component: 512 nodes on [-1.5, 1.5]; 2 components: 64 x 64 nodes on [-1.25, 1.25]^2) the field and prior terms are u^T P u / 2 with
P = h^N (w L + lambda L^m), w = p_bar Sigma, L the discrete Laplacian (minus), diagonal in Fourier space; the level, free, gets a small precision.
Taking the responses as the field plus noise of variance s^2, U times B/s^2 is minus the log-posterior with a Gaussian prior of precision alpha (B/s^2) P:
  as written in the text alpha = 1; the variant lets alpha, a temperature, be chosen with the rest.
The covariance of the responses is C = s^2 (1 + K/(B alpha)), K = A P^-1 A^T, and the best s^2 is F^T (1 + K/(B alpha))^-1 F / B in closed form;
the field, the posterior mean, is u = P^-1 A^T (B alpha + K)^-1 F, independent of s^2.
Printed, error on new contexts against the response without noise (medians over the records), with the degree chosen:
  clouds    the field term alone, lambda = 0, alpha = 1;
  ev        the evidence over m in {1, 2, 3} (m > N/2 enforced: m >= 2 for two components) and lambda, alpha = 1;
  ev+T      the evidence over m, lambda and alpha;
  LOO+T     leave-one-out over m, lambda and alpha;
  best      the best m, lambda, alpha knowing the response.
Usage: python3 make_field_combined_test.py N NOISE FUNC B NREP
"""
import sys, numpy as np
from scipy.sparse import csr_matrix
F1 = {"tanh": lambda x: np.tanh(8 * x[:, 0]), "relu": lambda x: np.maximum(0, x[:, 0]), "abs": lambda x: np.abs(x[:, 0]), "sin": lambda x: np.sin(3 * np.pi * x[:, 0])}
F2 = {"ridge": lambda X: np.tanh(4 * (X[:, 0] + X[:, 1])), "kink": lambda X: np.maximum(0, X[:, 0]), "cone": lambda X: np.hypot(X[:, 0], X[:, 1]),
      "smooth": lambda X: np.sin(2 * np.pi * X[:, 0]) * np.cos(np.pi * X[:, 1])}
def grid(N):
    if N == 1:
        n = 512; L = 1.5; g = np.linspace(-L, L, n, endpoint=False); h = g[1] - g[0]; k = np.arange(n); MU = 4 / h ** 2 * np.sin(np.pi * k / n) ** 2
        TX = np.linspace(-1, 1, 2001)[:, None]
    else:
        n = 64; L = 1.25; g = np.linspace(-L, L, n, endpoint=False); h = g[1] - g[0]; k = np.arange(n); m1 = 4 / h ** 2 * np.sin(np.pi * k / n) ** 2; MU = m1[:, None] + m1[None, :]
        t = np.linspace(-1, 1, 81); TX = np.array(np.meshgrid(t, t)).reshape(2, -1).T
    return n, L, g, h, MU, TX
def interp(X, N, n, L, h):
    if N == 1:
        f = (X[:, 0] + L) / h; i = f.astype(int); a = f - i
        rows = np.repeat(np.arange(len(X)), 2); cols = np.stack([i, (i + 1) % n], 1).ravel(); vals = np.stack([1 - a, a], 1).ravel(); M = n
    else:
        fx = (X[:, 0] + L) / h; fy = (X[:, 1] + L) / h; i = fx.astype(int); j = fy.astype(int); a = fx - i; b = fy - j
        rows = np.repeat(np.arange(len(X)), 4); cols = np.stack([i * n + j, ((i + 1) % n) * n + j, i * n + (j + 1) % n, ((i + 1) % n) * n + (j + 1) % n], 1).ravel()
        vals = np.stack([(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b], 1).ravel(); M = n * n
    return csr_matrix((vals, (rows, cols)), shape=(len(X), M))
def apply_Pinv(V, eig, N, n):                                 # P^-1 on the columns of V, P diagonal in Fourier space with eigenvalues eig
    if N == 1:
        return np.real(np.fft.ifft(np.fft.fft(V, axis=0) / eig[:, None], axis=0))
    W = V.T.reshape(-1, n, n); return np.real(np.fft.ifft2(np.fft.fft2(W) / eig[None])).reshape(-1, n * n).T
def run(N, noise, name, B, nrep):
    n, L, g, h, MU, TX = grid(N); F = (F1 if N == 1 else F2)[name]; ft = F(TX)
    rng = np.random.default_rng(abs(hash((N, noise, name, B))) % 2 ** 32)
    Sig = (2.0 / B) ** 2 / 12 if N == 1 else (4.0 / B) / (4 * np.pi); pbar = 0.5 if N == 1 else 0.25; w = pbar * Sig; hN = h ** N
    ms = (1, 2, 3) if N == 1 else (2, 3)
    lams = [0.0] + list(w * 10.0 ** np.arange(-10, 2.1, 1.0))
    alphas = 10.0 ** np.arange(-8, 4.01, 0.5)
    res = []
    for rep in range(nrep):
        X = rng.uniform(-1, 1, (B, N)); Y = F(X) + noise * rng.standard_normal(B)
        A = interp(X, N, n, L, h); T = interp(TX, N, n, L, h); At = A.T.toarray()
        out = {k: (np.inf, None, None) for k in ("ev", "evT", "looT", "best")}; e_cloud = None
        for m in ms:
            for lam in lams:
                if lam == 0.0 and m != ms[0]: continue
                eig = hN * (w * MU + lam * MU ** m); eig.flat[0] = hN * 1e-2 * w             # the level, free, gets a small precision
                Z = apply_Pinv(At, eig, N, n); K = A @ Z; K = 0.5 * (K + K.T); TZ = T @ Z
                ev, V = np.linalg.eigh(K); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = V.T @ Y
                for al in alphas:
                    d = B * al + ev                                  # eigenvalues of B alpha + K
                    q = V @ (Vy / d); e_new = np.mean((TZ @ q - ft) ** 2)
                    mdiag = 1 + ev / (B * al); quad = np.sum(Vy ** 2 / mdiag); s2 = quad / B
                    lev = -0.5 * B * np.log(s2) - 0.5 * np.sum(np.log(mdiag))
                    Kinv_diag = np.einsum('ij,j,ij->i', V, 1 / d, V); loo = np.mean((q / Kinv_diag) ** 2)
                    if lam == 0.0 and al == 1.0 and m == ms[0]: e_cloud = e_new
                    if al == 1.0 and -lev < out["ev"][0]: out["ev"] = (-lev, e_new, m if lam > 0 else 1)
                    if -lev < out["evT"][0]: out["evT"] = (-lev, e_new, m if lam > 0 else 1)
                    if loo < out["looT"][0]: out["looT"] = (loo, e_new, m if lam > 0 else 1)
                    if e_new < out["best"][0]: out["best"] = (e_new, e_new, m if lam > 0 else 1)
        if e_cloud is None:                                         # two components: the field term alone, for reference
            eig = hN * (w * MU); eig.flat[0] = hN * 1e-2 * w; Z = apply_Pinv(At, eig, N, n); K = A @ Z; K = 0.5 * (K + K.T)
            q = np.linalg.solve(B * np.eye(B) + K, Y); e_cloud = np.mean(((T @ Z) @ q - ft) ** 2)
        res.append([e_cloud, out["ev"][1], out["evT"][1], out["looT"][1], out["best"][1], out["ev"][2], out["evT"][2], out["looT"][2], out["best"][2]])
    r = np.median(np.array(res), 0)
    print(f"N={N} noise {noise:.2f} {name:6s} B={B:4d}: clouds {r[0]:.1e} | ev {r[1]:.1e} (m={r[5]:.0f}) | ev+T {r[2]:.1e} (m={r[6]:.0f}) | LOO+T {r[3]:.1e} (m={r[7]:.0f}) | best {r[4]:.1e} (m={r[8]:.0f})", flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
