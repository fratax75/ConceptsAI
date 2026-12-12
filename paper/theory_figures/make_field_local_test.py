"""
Learning as a field: does the field term measured by the clouds of the record help? (Section 4.1 of the main text, Eqs. (16)-(20))

Contexts not uniform: one component, Gaussian N(0, 0.35^2) or skewed x = -1 + 2 u^2 (dense near -1), both on [-1, 1]; two components, anisotropic Gaussian
(standard deviations 0.5 and 0.15) or skewed in the first component (x1 = -1 + 2 u^2, x2 uniform), on [-1, 1]^2. Responses: one component tanh(8x), |x|,
sin(3 pi x); two components the ridge tanh(4(x1+x2)), the cone |x|, the smooth sin(2 pi x1) cos(pi x2). Without noise and with noise 0.02.
Three fields, each with all its parameters chosen by the evidence (degree m, strengths, temperature alpha, noise s^2 in closed form):
  A  prior alone:              P = lambda L^m                         (Bayesian field theory, isotropic)
  B  uniform field term:       P = w_bar L + lambda L^m               (the clouds averaged into one weight)
  C  measured field term:      P = -d_a (W_ab d_b) + lambda L^m       (W = p_bar Sigma from the local clouds: one component, Voronoi cells;
                                                                        two components, nearest neighbours, the diagonal of the tensor)
on a periodic grid (one component 512 nodes on [-1.5, 1.5], two components 64 x 64 on [-1.25, 1.25]^2), sparse; the level gets a small precision.
The error on new contexts is measured on 4000 contexts drawn from the same distribution, the mean error of Eq. (13).
Usage: python3 make_field_local_test.py N DENSITY NOISE FUNC B NREP
"""
import sys, numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
F1 = {"tanh": lambda x: np.tanh(8 * x[:, 0]), "abs": lambda x: np.abs(x[:, 0]), "sin": lambda x: np.sin(3 * np.pi * x[:, 0])}
F2 = {"ridge": lambda X: np.tanh(4 * (X[:, 0] + X[:, 1])), "cone": lambda X: np.hypot(X[:, 0], X[:, 1]), "smooth": lambda X: np.sin(2 * np.pi * X[:, 0]) * np.cos(np.pi * X[:, 1])}
def draw(N, dens, n, rng):
    if N == 1:
        if dens == "gauss": x = np.clip(0.35 * rng.standard_normal(4 * n), -1, 1); x = x[np.abs(x) < 1][:n]
        else: x = -1 + 2 * rng.uniform(0, 1, n) ** 2
        return x[:, None]
    if dens == "aniso":
        X = np.c_[0.5 * rng.standard_normal(4 * n), 0.15 * rng.standard_normal(4 * n)]; X = X[(np.abs(X) < 1).all(1)][:n]; return X
    return np.c_[-1 + 2 * rng.uniform(0, 1, n) ** 2, rng.uniform(-1, 1, n)]
def setup(N):
    if N == 1: n, L = 512, 1.5
    else: n, L = 64, 1.25
    g = np.linspace(-L, L, n, endpoint=False); h = g[1] - g[0]
    D = (sp.eye(n, k=1, format="csr") - sp.eye(n, format="csr")); D = D.tolil(); D[n - 1, 0] = 1; D = D.tocsr() / h      # periodic forward difference
    if N == 1: Ds = [D]; nodes = g[:, None]
    else:
        I = sp.eye(n, format="csr"); Ds = [sp.kron(D, I, format="csr"), sp.kron(I, D, format="csr")]
        G1, G2 = np.meshgrid(g, g, indexing="ij"); nodes = np.c_[G1.ravel(), G2.ravel()]
    Lap = sum(d.T @ d for d in Ds)
    return n, L, g, h, Ds, Lap, nodes
def interp(X, N, n, L, h):
    if N == 1:
        f = (X[:, 0] + L) / h; i = f.astype(int); a = f - i
        rows = np.repeat(np.arange(len(X)), 2); cols = np.stack([i, (i + 1) % n], 1).ravel(); vals = np.stack([1 - a, a], 1).ravel(); M = n
    else:
        fx = (X[:, 0] + L) / h; fy = (X[:, 1] + L) / h; i = fx.astype(int); j = fy.astype(int); a = fx - i; b = fy - j
        rows = np.repeat(np.arange(len(X)), 4); cols = np.stack([i * n + j, ((i + 1) % n) * n + j, i * n + (j + 1) % n, ((i + 1) % n) * n + (j + 1) % n], 1).ravel()
        vals = np.stack([(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b], 1).ravel(); M = n * n
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(X), M))
def clouds(X, N):
    B = len(X)
    if N == 1:
        o = np.argsort(X[:, 0]); xs = X[o, 0]; gaps = np.diff(xs); a = np.r_[xs[0] + 1, gaps / 2]; b = np.r_[gaps / 2, 1 - xs[-1]]
        S = np.empty(B); S[o] = (a ** 2 - a * b + b ** 2) / 3; return S[:, None]                          # Voronoi cells, edges closed by the support
    d, idx = cKDTree(X).query(X, k=7); disp = X[idx[:, 1:]] - X[:, None, :]
    return 0.125 * np.mean(disp ** 2, axis=1)                                                         # diagonal of the nearest-neighbour tensor, matched to the cell
def weight_field(X, S, nodes, N):
    B = len(X); W = np.zeros((len(nodes), N))
    for t in range(B):
        z = np.prod(np.exp(-(nodes - X[t]) ** 2 / (2 * S[t])) / np.sqrt(2 * np.pi * S[t]), axis=1)
        W += z[:, None] * S[t][None, :]
    return W / B                                                                                     # p_bar Sigma, diagonal, at the nodes
def run(N, dens, noise, name, B, nrep):
    n, L, g, h, Ds, Lap, nodes = setup(N); F = (F1 if N == 1 else F2)[name]; hN = h ** N; M = Lap.shape[0]
    rng = np.random.default_rng(abs(hash((N, dens, noise, name, B))) % 2 ** 32)
    ms = (1, 2, 3) if N == 1 else (2, 3); Lm = {1: Lap}; Lm[2] = (Lap @ Lap).tocsr(); Lm[3] = (Lm[2] @ Lap).tocsr()
    alphas = 10.0 ** np.arange(-8, 4.01, 0.5)
    res = []
    for rep in range(nrep):
        X = draw(N, dens, B, rng); Y = F(X) + noise * rng.standard_normal(B)
        TX = draw(N, dens, 4000, rng); ft = F(TX)
        A = interp(X, N, n, L, h); T = interp(TX, N, n, L, h); At = A.T.toarray()
        S = clouds(X, N); W = weight_field(X, S, nodes, N); wbar = float(np.mean(W[np.all(np.abs(nodes) <= 1, axis=1)]))
        Cmeas = sum(Ds[a].T @ sp.diags(W[:, a]) @ Ds[a] for a in range(N))                          # -d_a (W_aa d_a), measured
        Cunif = wbar * Lap
        out = {}
        for meth in ("A", "B", "C"):
            bestev = (np.inf, None, None)
            for m in ms:
                lams = [1.0] if meth == "A" else [0.0] + list(wbar * 10.0 ** np.arange(-8, 3.1, 1.0))
                for lam in lams:
                    if meth == "A": P = lam * Lm[m]
                    elif meth == "B": P = Cunif + lam * Lm[m]
                    else: P = Cmeas + lam * Lm[m]
                    if lam == 0.0 and m != ms[0]: continue
                    P = hN * (P + 1e-2 * wbar * sp.eye(M)); lu = splu(P.tocsc())
                    Z = lu.solve(At); K = A @ Z; K = 0.5 * (K + K.T); TZ = T @ Z
                    ev, V = np.linalg.eigh(K); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = V.T @ Y
                    for al in alphas:
                        mdiag = 1 + ev / (B * al); s2 = np.sum(Vy ** 2 / mdiag) / B
                        lev = -0.5 * B * np.log(s2) - 0.5 * np.sum(np.log(mdiag))
                        if -lev < bestev[0]:
                            q = V @ (Vy / (B * al + ev)); bestev = (-lev, np.mean((TZ @ q - ft) ** 2), m if (meth == "A" or lam > 0) else 1)
            out[meth] = bestev
        res.append([out["A"][1], out["B"][1], out["C"][1], out["A"][2], out["B"][2], out["C"][2]])
    r = np.median(np.array(res), 0); rr = np.array(res)
    wins = np.mean(rr[:, 2] < rr[:, 0])
    print(f"N={N} {dens:5s} noise {noise:.2f} {name:6s} B={B:4d}: A prior {r[0]:.2e} (m={r[3]:.0f}) | B uniform {r[1]:.2e} (m={r[4]:.0f}) | C measured {r[2]:.2e} (m={r[5]:.0f}) | C/A {np.median(rr[:,2]/rr[:,0]):.2f} | C better than A in {wins*100:.0f}% of records", flush=True)
if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6]))
