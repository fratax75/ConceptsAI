"""Figure for Part IV: what a frame is.
Left: the fields at fixed physical positions, seen through two grids (the reference frame and another frame).
Middle and right: what the channels read in each frame (first-order map c), and the grid-to-grid map h."""
import os
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.titlesize": 9.5})
HERE = os.path.dirname(os.path.abspath(__file__))
L = 12
fields = np.array([(-0.45, -0.3), (0.35, -0.35), (0.05, 0.4), (0.5, 0.3)])
beta = np.array([1.0, -0.7, 0.6, -0.4])
th, sc, t = np.deg2rad(20), 1.0, np.array([0.15, -0.1])
A = sc * np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
phi_ref = lambda p: p                                   # physical -> reference grid coordinates
phi_new = lambda p: (p - t) @ np.linalg.inv(A).T        # physical -> grid coordinates of the other frame
def grid_lines(inv_map, ax, color, lw):
    s = np.linspace(-1, 1, L + 1)
    for v in s:
        a = inv_map(np.stack([np.full(50, v), np.linspace(-1, 1, 50)], 1)); ax.plot(a[:, 0], a[:, 1], color=color, lw=lw)
        a = inv_map(np.stack([np.linspace(-1, 1, 50), np.full(50, v)], 1)); ax.plot(a[:, 0], a[:, 1], color=color, lw=lw)
def reading(phi):
    c = -1 + (np.arange(L) + 0.5) * 2 / L
    yy, xx = np.meshgrid(c, c, indexing="ij"); v = np.stack([xx.ravel(), yy.ravel()], 1)
    pos = phi(fields)
    return (beta[None] * np.exp(-((v[:, None] - pos[None]) ** 2).sum(-1) / (2 * 0.12 ** 2))).sum(1).reshape(L, L)
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4), gridspec_kw=dict(width_ratios=[1.1, 1, 1]))
a = ax[0]
grid_lines(lambda v: v, a, "#1f5fa8", 0.5)
grid_lines(lambda v: v @ A.T + t, a, "#c0392b", 0.5)
a.scatter(fields[:, 0], fields[:, 1], s=60, c="k", zorder=5)
a.set_aspect("equal"); a.set_xlim(-1.4, 1.4); a.set_ylim(-1.4, 1.4); a.set_xticks([]); a.set_yticks([])
a.set_title("fields at fixed physical positions,\nseen through two grids")
a.text(-1.35, 1.25, "reference frame", color="#1f5fa8", fontsize=8); a.text(-1.35, 1.08, "another frame", color="#c0392b", fontsize=8)
for a, phi, title in [(ax[1], phi_ref, "channel readings in the reference frame\n(first-order map $c$)"),
                      (ax[2], phi_new, "the same fields in the other frame\n($c' = W c$, with $W$ the resampling by $h=\\varphi'\\circ\\varphi^{-1}$)")]:
    a.imshow(reading(phi), cmap="RdBu_r", vmin=-1, vmax=1, origin="lower", extent=(-1, 1, -1, 1))
    a.set_xticks([]); a.set_yticks([]); a.set_title(title)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_frame.pdf"))
