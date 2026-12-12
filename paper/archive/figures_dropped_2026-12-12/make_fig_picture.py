"""
Fig. picture: the physical picture of learning (Section 4.2 of the main text, working draft).

A context of three equally likely values, so that a prediction is a vector of three values and the average over the contexts is the mean over the three.
  (a) the material that the residual sets, in a plane of predictions: the refractive index n = <r^2>^(1/2), the length of the residual (Eq. (21)), which vanishes where the
      prediction equals the unknown function (r = 0); the wavefronts, the levels of the mean error, are the circles around that point, and the rays the straight lines to it;
  (b), (c) the motion in the learning space, over the two coefficients (beta^1, beta^2) of a prediction whose values at the three contexts are X(beta): the colour is the
      refractive index on the fabric, n = |grad S| measured in the vacuum tilde gamma = < dX dX^T > (Eq. (23)), the white curves are the wavefronts, the levels of the
      phase S = <E> = 1/2 <(F - X)^2>, and the red curves the rays, the descent of S along its gradient raised by tilde gamma, from 12 starts;
  (b) X = (b1, b2, 0.35 (b1^2 - b2^2)), F = (0.4, -0.3, 1.0): a single minimum, where the index vanishes and every ray ends;
  (c) X = (b1, b2, 0.8 b1^2), F = (0, 0, 1.5): two minima and a saddle between them, where the index vanishes, and the rays split between the minima.
Printed: the minima, the index there, the number of starts ending at each, and, for (c), the index at the saddle.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

cases = [("b", lambda u, v: np.array([u, v, 0.35 * (u ** 2 - v ** 2)]), np.array([0.4, -0.3, 1.0])),
         ("c", lambda u, v: np.array([u, v, 0.8 * u ** 2]), np.array([0.0, 0.0, 1.5]))]
def jac(X, u, v, h=1e-6):
    return np.stack([(X(u + h, v) - X(u - h, v)) / (2 * h), (X(u, v + h) - X(u, v - h)) / (2 * h)], 1)
def fields(X, F, u, v):
    J = jac(X, u, v); r = F - X(u, v); g = J.T @ J / 3; dS = -(J.T @ r) / 3
    return 0.5 * np.mean(r ** 2), np.sqrt(dS @ np.linalg.solve(g, dS)), g, dS
def flow(X, F):
    def f(t, p):
        _, _, g, dS = fields(X, F, *p); return -np.linalg.solve(g, dS)
    return f

fig, axs = plt.subplots(1, 3, figsize=(18.5, 5.6)); plt.subplots_adjust(wspace=0.42)
ax = axs[0]; g = np.linspace(-2, 2, 401); Gx, Gy = np.meshgrid(g, g); nF = np.hypot(Gx, Gy) / np.sqrt(3)
im = ax.imshow(nF, origin="lower", extent=[-2, 2, -2, 2], cmap="viridis"); fig.colorbar(im, ax=ax, fraction=0.046, label="refractive index of the material, $n=\\langle r^2\\rangle^{1/2}$")
ax.contour(Gx, Gy, 0.5 * nF ** 2, levels=8, colors="w", linewidths=0.7)
for ang in np.linspace(0, 2 * np.pi, 12, endpoint=False):
    ax.annotate("", xy=(0.12 * np.cos(ang), 0.12 * np.sin(ang)), xytext=(1.9 * np.cos(ang), 1.9 * np.sin(ang)), arrowprops=dict(arrowstyle="->", color="C3", lw=1.2))
ax.plot(0, 0, "ko", ms=8); ax.text(0.1, 0.14, "$r=0$", fontsize=12, color="w")
ax.set_xticks([]); ax.set_yticks([]); ax.set_title("(a) The material set by the residual, in a plane of\npredictions: wavefronts (white) and rays (red)", fontsize=10)

for k, (name, X, F) in enumerate(cases):
    ax = axs[k + 1]; g1 = np.linspace(-1.6, 1.6, 241); U, V = np.meshgrid(g1, g1)
    S = np.zeros_like(U); N = np.zeros_like(U)
    for i in range(U.shape[0]):
        for j in range(U.shape[1]):
            S[i, j], N[i, j], _, _ = fields(X, F, U[i, j], V[i, j])
    im = ax.imshow(N, origin="lower", extent=[-1.6, 1.6, -1.6, 1.6], cmap="viridis", vmin=0)
    fig.colorbar(im, ax=ax, fraction=0.046, label="refractive index on the fabric, $n=|\\nabla S|$")
    ax.contour(U, V, S, levels=14, colors="w", linewidths=0.7)
    ends = []
    for u0 in (-1.5, -0.5, 0.5, 1.5):
        for v0 in (-1.5, 0.0, 1.5):
            sol = solve_ivp(flow(X, F), (0, 60), [u0, v0], rtol=1e-8, atol=1e-10, max_step=0.05)
            ax.plot(sol.y[0], sol.y[1], color="C3", lw=1.2); ax.plot(u0, v0, "o", color="C3", ms=3); ends.append(sol.y[:, -1])
    ends = np.array(ends); report = []
    for m in np.unique(np.round(ends, 3), axis=0):
        ax.plot(*m, "*", color="w", mec="k", ms=15)
        report.append((tuple(float(x) for x in m), round(float(fields(X, F, *m)[1]), 6), int(np.sum(np.all(np.abs(ends - m) < 1e-2, 1)))))
    extra = ""
    if name == "c":
        ax.plot(0, 0, "x", color="w", ms=10, mew=2); extra = f"; index at the saddle (0, 0): {fields(X, F, 0.0, 0.0)[1]:.6f}"
    ax.set_xlabel("coefficient $\\beta^1$"); ax.set_ylabel("coefficient $\\beta^2$")
    ax.set_title(["(b) The learning space of a curved fabric:\nthe rays converge where the index vanishes",
                  "(c) A folded fabric: the index vanishes at two minima\nand at the saddle between them, and the rays split"][k], fontsize=10)
    print(f"case {name}: minima, index there, starts ending there: {report}{extra}")
fig.savefig("fig_picture.pdf", bbox_inches="tight")
