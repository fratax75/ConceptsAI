"""
Figure: the narrative of Section 4 on a synthetic example of two components.
(a) samples drawn from a non-uniform distribution of the contexts (shaded), their Voronoi cells, and the cloud of each sample, x = x_t + xi, as the ellipse of
    one standard deviation of the Gaussian with the second moment of its cell (cells measured by Monte Carlo, clipped to the square);
(b) the scales of the training set: the samples ordered from coarse to fine, each the farthest from those before it; the rungs of the ladder in colour,
    with circles of the spacing l_k for the first points;
(c) training: the prediction field solved at the samples, pinned to their responses (Matern 3/2 prior, evidence-free illustration with fixed length);
(d) inference: the standard deviation of the prediction over the context, and a new context conditioned on its nearest samples.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle
from scipy.spatial import Voronoi, voronoi_plot_2d, cKDTree
plt.rcParams.update({"font.size": 12, "axes.titlesize": 12})
rng = np.random.default_rng(4)
def density(X): return 0.65 * np.exp(-((X[:, 0] + 0.35) ** 2 + (X[:, 1] - 0.2) ** 2) / (2 * 0.3 ** 2)) + 0.35
B = 45; X = []
while len(X) < B:
    z = rng.uniform(-1, 1, 2)
    if rng.uniform(0, 1) < density(z[None])[0]: X.append(z)
X = np.array(X)
F = lambda Z: np.tanh(3 * (Z[:, 0] + 0.6 * Z[:, 1])) + 0.3 * np.sin(3 * Z[:, 1])
y = F(X) + 0.02 * rng.standard_normal(B)
# cells by Monte Carlo
P = rng.uniform(-1, 1, (200000, 2)); _, owner = cKDTree(X).query(P)
Sig = np.array([np.cov((P[owner == t] - X[t]).T, bias=True) if np.sum(owner == t) > 5 else 1e-4 * np.eye(2) for t in range(B)])
for t in range(B): Sig[t] = (P[owner == t] - X[t]).T @ (P[owner == t] - X[t]) / max(np.sum(owner == t), 1)
# maximin ordering
order = [int(np.argmin(np.linalg.norm(X - X.mean(0), axis=1)))]; dmin = np.linalg.norm(X - X[order[0]], axis=1); ell = [np.nan]
for k in range(1, B):
    dmin[order] = -1; i = int(np.argmax(dmin)); ell.append(dmin[i]); order.append(i); dmin = np.minimum(dmin, np.linalg.norm(X - X[i], axis=1))
rank = np.empty(B, int); rank[order] = np.arange(B); ell = np.array(ell)
# Gaussian field (Matern 3/2) for training and inference
def k32(A, C, l=0.45):
    D = np.linalg.norm(A[:, None] - C[None], axis=2); a = np.sqrt(3) * D / l; return (1 + a) * np.exp(-a)
g = np.linspace(-1, 1, 160); G1, G2 = np.meshgrid(g, g); Q = np.c_[G1.ravel(), G2.ravel()]
K = k32(X, X) + 4e-4 * np.eye(B); Kq = k32(Q, X); alpha = np.linalg.solve(K, y)
mean = (Kq @ alpha).reshape(G1.shape); var = np.clip(1 - np.einsum('ij,ji->i', Kq, np.linalg.solve(K, Kq.T)), 0, None).reshape(G1.shape)
fig, ax = plt.subplots(2, 2, figsize=(11.5, 11))
dens = density(Q).reshape(G1.shape)
# (a)
a = ax[0, 0]; a.imshow(dens, extent=(-1, 1, -1, 1), origin="lower", cmap="Greys", alpha=0.35, vmin=0, vmax=1.3)
vor = Voronoi(np.r_[X, [[-9, -9], [9, -9], [-9, 9], [9, 9]]]); voronoi_plot_2d(vor, ax=a, show_points=False, show_vertices=False, line_colors="0.45", line_width=0.8)
for t in range(B):
    w, V = np.linalg.eigh(Sig[t]); ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
    a.add_patch(Ellipse(X[t], 2 * np.sqrt(w[1]), 2 * np.sqrt(w[0]), angle=ang, fc="tab:blue", ec="tab:blue", alpha=0.35))
a.plot(X[:, 0], X[:, 1], "k.", ms=6); t0 = int(np.argmin(np.linalg.norm(X - [0.55, -0.55], axis=1)))
a.annotate(r"$\tilde{x}=\tilde{x}_t+\xi$", X[t0], xytext=(-0.05, -0.9), arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=12, bbox=dict(fc="white", ec="0.6", alpha=0.95))
a.set_title(r"(a) clouds $p_\xi(\xi\,|\,\tilde{x}_t)$ from the Voronoi cells"); a.set_xlim(-1, 1); a.set_ylim(-1, 1); a.set_aspect("equal")
# (b)
b = ax[0, 1]; b.imshow(dens, extent=(-1, 1, -1, 1), origin="lower", cmap="Greys", alpha=0.25, vmin=0, vmax=1.3)
rungs = [(0, 4, "tab:red", "first rung"), (4, 12, "tab:orange", "second"), (12, B, "tab:green", "finer")]
for lo, hi, c, lab in rungs:
    sel = (rank >= lo) & (rank < hi); b.scatter(X[sel, 0], X[sel, 1], s=70 if lo == 0 else 40, c=c, edgecolor="k", lw=0.5, label=lab, zorder=3)
for k in range(1, 8):
    i = order[k]; b.add_patch(Circle(X[i], ell[k], fill=False, ec=("tab:red" if k < 4 else "tab:orange"), lw=0.8, alpha=0.6))
b.set_title(r"(b) scales: coarse to fine, spacing $\ell_k$"); b.legend(loc="lower left", fontsize=10, frameon=True); b.set_xlim(-1, 1); b.set_ylim(-1, 1); b.set_aspect("equal")
# (c)
c = ax[1, 0]; im = c.imshow(mean, extent=(-1, 1, -1, 1), origin="lower", cmap="RdBu_r", vmin=-1.4, vmax=1.4)
c.scatter(X[:, 0], X[:, 1], c=y, cmap="RdBu_r", vmin=-1.4, vmax=1.4, s=55, edgecolor="k", lw=0.8, zorder=3)
c.set_title(r"(c) training: the field pinned to the responses $F_t$"); fig.colorbar(im, ax=c, fraction=0.046, pad=0.03, label=r"$\hat F$")
c.set_xlim(-1, 1); c.set_ylim(-1, 1); c.set_aspect("equal")
# (d)
d = ax[1, 1]; im2 = d.imshow(np.sqrt(var), extent=(-1, 1, -1, 1), origin="lower", cmap="viridis")
d.plot(X[:, 0], X[:, 1], "w.", ms=6); xs = np.array([0.72, 0.62]); _, nb = cKDTree(X).query(xs, k=5)
for j in nb: d.plot([xs[0], X[j, 0]], [xs[1], X[j, 1]], "w-", lw=1)
d.plot(*xs, marker="*", ms=16, color="gold", mec="k"); kq = k32(xs[None], X)[0]; mu = kq @ alpha; sd = np.sqrt(max(1 - kq @ np.linalg.solve(K, kq), 0))
d.annotate(rf"$\hat F(\tilde{{x}}_*)={mu:.2f}\pm{sd:.2f}$", xs, xytext=(-0.25, 0.85), color="w", fontsize=12, arrowprops=dict(arrowstyle="->", color="w", lw=0.9))
d.set_title(r"(d) inference: a new context and its error $\sigma$"); fig.colorbar(im2, ax=d, fraction=0.046, pad=0.03, label=r"$\sigma$")
d.set_xlim(-1, 1); d.set_ylim(-1, 1); d.set_aspect("equal")
for A in ax.ravel(): A.set_xlabel(r"$\tilde x_1$"); A.set_ylabel(r"$\tilde x_2$")
plt.tight_layout(); plt.savefig("fig_field.pdf"); plt.savefig("fig_field.png", dpi=90)
print("new context prediction", round(mu, 3), "+-", round(sd, 3), "true", round(F(xs[None])[0], 3))
