"""
Learning as a field, two components: does the measured shape of the clouds help where the response has a steep feature in a dense region? (Section 4.1)

Contexts: isotropic Gaussian (standard deviation 0.35) or anisotropic Gaussian (0.5, 0.15), clipped to [-1, 1]^2: dense at the centre, sparse at the edges.
Responses with their steep part at the centre: tanh(8(x1+x2)), tanh(8 x1), and the cone |x|. B = 100 and 300 samples, without noise and with noise 0.02.
Four fields, each with all its parameters chosen by the evidence (degree m in {2, 3}, strengths, temperature alpha, noise s^2 in closed form):
  A       the prior alone, P = lambda L^m;
  B       a uniform isotropic field term, P = w_bar L + lambda L^m;
  Cdiag   the field term from the nearest neighbours, diagonal tensor;
  Cfull   the field term from the Voronoi cells, full tensor: the moments of each cell about its sample computed by Monte Carlo (400 000 points of the
          box [-1, 1]^2 assigned to their nearest sample), W(x) = 1/B sum_t N(x; x_t, Sigma_t) Sigma_t, and P = D^T W D + lambda L^m with D the gradient.
Grid 80 x 80 periodic on [-1.25, 1.25]^2. Error on 4000 new contexts drawn from the same distribution.
Usage: python3 make_field_local2d_test.py DENSITY NOISE FUNC B NREP
"""
import sys, numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
FUN = {"ridge8": lambda X: np.tanh(8 * (X[:, 0] + X[:, 1])), "axis8": lambda X: np.tanh(8 * X[:, 0]), "cone": lambda X: np.hypot(X[:, 0], X[:, 1])}
def draw(dens, n, rng):
    sd = (0.35, 0.35) if dens == "gauss" else (0.5, 0.15)
    X = np.c_[sd[0] * rng.standard_normal(6 * n), sd[1] * rng.standard_normal(6 * n)]; return X[(np.abs(X) < 1).all(1)][:n]
n, Lb = 80, 1.25
g = np.linspace(-Lb, Lb, n, endpoint=False); h = g[1] - g[0]
D1 = sp.eye(n, k=1, format="lil") - sp.eye(n, format="lil"); D1[n - 1, 0] = 1; D1 = D1.tocsr() / h; I = sp.eye(n, format="csr")
Dx, Dy = sp.kron(D1, I, format="csr"), sp.kron(I, D1, format="csr"); Lap = (Dx.T @ Dx + Dy.T @ Dy).tocsr()
Lm = {2: (Lap @ Lap).tocsr(), 3: (Lap @ Lap @ Lap).tocsr()}
G1, G2 = np.meshgrid(g, g, indexing="ij"); nodes = np.c_[G1.ravel(), G2.ravel()]; inside = (np.abs(nodes) <= 1).all(1); M = n * n
def interp(X):
    fx = (X[:, 0] + Lb) / h; fy = (X[:, 1] + Lb) / h; i = fx.astype(int); j = fy.astype(int); a = fx - i; b = fy - j
    rows = np.repeat(np.arange(len(X)), 4); cols = np.stack([i * n + j, ((i + 1) % n) * n + j, i * n + (j + 1) % n, ((i + 1) % n) * n + (j + 1) % n], 1).ravel()
    vals = np.stack([(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b], 1).ravel(); return sp.csr_matrix((vals, (rows, cols)), shape=(len(X), M))
def voronoi_moments(X, rng):
    P = rng.uniform(-1, 1, (400000, 2)); _, k = cKDTree(X).query(P); S = np.zeros((len(X), 2, 2))
    for t in range(len(X)):
        d = P[k == t] - X[t]
        S[t] = d.T @ d / max(len(d), 1) if len(d) > 2 else np.eye(2) * 1e-4
    return S
def knn_diag(X):
    _, idx = cKDTree(X).query(X, k=7); disp = X[idx[:, 1:]] - X[:, None, :]; v = 0.125 * np.mean(disp ** 2, axis=1)
    S = np.zeros((len(X), 2, 2)); S[:, 0, 0] = v[:, 0]; S[:, 1, 1] = v[:, 1]; return S
def wfield(X, S):
    W = np.zeros((M, 2, 2))
    for t in range(len(X)):
        Si = np.linalg.inv(S[t] + 1e-10 * np.eye(2)); d = nodes - X[t]
        z = np.exp(-0.5 * np.einsum('ni,ij,nj->n', d, Si, d)) / (2 * np.pi * np.sqrt(np.linalg.det(S[t]) + 1e-20))
        W += z[:, None, None] * S[t][None]
    return W / len(X)
def field_op(W):
    blk = [[sp.diags(W[:, 0, 0]), sp.diags(W[:, 0, 1])], [sp.diags(W[:, 1, 0]), sp.diags(W[:, 1, 1])]]
    Dg = sp.vstack([Dx, Dy]).tocsr(); return (Dg.T @ sp.bmat(blk, format="csr") @ Dg).tocsr()
def run(dens, noise, name, B, nrep):
    F = FUN[name]; rng = np.random.default_rng(abs(hash((dens, noise, name, B))) % 2 ** 32); alphas = 10.0 ** np.arange(-8, 4.01, 0.5); hN = h * h
    res = []
    for rep in range(nrep):
        X = draw(dens, B, rng); Y = F(X) + noise * rng.standard_normal(B); TX = draw(dens, 4000, rng); ft = F(TX)
        A = interp(X); T = interp(TX); At = A.T.toarray()
        Wfull = wfield(X, voronoi_moments(X, rng)); Wdiag = wfield(X, knn_diag(X))
        wbar = float(np.mean(0.5 * (Wfull[inside, 0, 0] + Wfull[inside, 1, 1])))
        ops = {"A": None, "B": wbar * Lap, "Cdiag": field_op(Wdiag), "Cfull": field_op(Wfull)}
        out = []
        for meth, C0 in ops.items():
            best = (np.inf, None, None)
            for m in (2, 3):
                lams = [1.0] if C0 is None else [0.0] + list(wbar * 10.0 ** np.arange(-8, 3.1, 1.0))
                for lam in lams:
                    if lam == 0.0 and m == 3: continue
                    P = lam * Lm[m] if C0 is None else C0 + lam * Lm[m]
                    lu = splu((hN * (P + 1e-2 * wbar * sp.eye(M))).tocsc()); Z = lu.solve(At); K = A @ Z; K = 0.5 * (K + K.T); TZ = T @ Z
                    ev, V = np.linalg.eigh(K); ev = np.maximum(ev, 0) + 1e-12 * ev.max(); Vy = V.T @ Y
                    for al in alphas:
                        md = 1 + ev / (B * al); s2 = np.sum(Vy ** 2 / md) / B; lev = -0.5 * B * np.log(s2) - 0.5 * np.sum(np.log(md))
                        if -lev < best[0]:
                            q = V @ (Vy / (B * al + ev)); best = (-lev, np.mean((TZ @ q - ft) ** 2), m if lam > 0 else 1)
            out += [best[1], best[2]]
        res.append(out)
    rr = np.array(res); r = np.median(rr, 0)
    print(f"{dens:5s} noise {noise:.2f} {name:6s} B={B:4d}: A {r[0]:.2e} | B {r[2]:.2e} | Cdiag {r[4]:.2e} | Cfull {r[6]:.2e} (m={r[7]:.0f}) | Cfull/B {np.median(rr[:,6]/rr[:,2]):.2f} | Cfull/A {np.median(rr[:,6]/rr[:,0]):.2f} | Cfull<B in {np.mean(rr[:,6]<rr[:,2])*100:.0f}%", flush=True)
if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
