"""
Fig. 1: the problem, following Section 1 of the main text, on a 32 x 32 grid of records.

The context is a single vector in the context space, with N = 3 components. The embedding gives each component a footprint, the pattern one unit of it
draws on the records: components 1 and 3 draw one blob each, component 2 draws two separated blobs, one overlapping the footprint of component 1
and one overlapping that of component 3. The background is white noise of the detector on every record.
(a) the context in the context space: a single vector, drawn as a column of its three components
(b) the footprints w_i^a, the columns of the embedding
(c) the context embedded, w_i^a tx_a: the footprints weighted by the components and summed
(d) the background on the records, e_i
(e) the records z_i = w_i^a tx_a + e_i
(f) the metric G^ab = h^ij w_i^a w_j^b, the overlap of the footprints: 1-2 and 2-3 coupled, 1-3 not
(g)-(j) a reversible frame T: the grid rotated by 90 degrees and shifted (an exact relabelling of the records), followed by a gain that varies smoothly
    over the records, g_i > 0, as the sensitivity of a detector. T is invertible but not an isometry.
(g) the gain of the frame, g_i
(h) the records in the new frame, T z: context and background transformed together
(i) the metric of the embedding space in the new frame, h'^ii = 1/(g_i^2 sigma^2): the background is no longer uniform, so the frame is visible in it
(j) the metric of the context space recomputed in the new frame, G' = (T w)^T h' (T w): identical to (f)
Output: fig_problem.pdf
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(7)
n = 32; M = n * n; N = 3; sigma = 0.15; ell = 2.2
c0 = (n - 1) / 2
yy, xx = np.mgrid[0:n, 0:n]; chi = np.stack([xx - c0, yy - c0], -1).reshape(-1, 2)
def blob(c): return np.exp(-((chi - np.asarray(c)) ** 2).sum(-1) / (2 * ell ** 2))
lobes = [[(-8.0, 6.0)], [(-3.5, 8.0), (6.0, -3.0)], [(9.0, -7.5)]]       # component 2 has two lobes
w = np.stack([sum(blob(c) for c in L) for L in lobes], 1)                # (M, N): the footprints
tx = np.array([1.0, -0.8, 0.9])
e = sigma * rng.standard_normal(M)
ctx = (w @ tx).reshape(n, n); bg = e.reshape(n, n); z = ctx + bg
h = 1 / sigma ** 2
G = h * w.T @ w
def relabel(img): return np.roll(np.rot90(img), shift=(5, -7), axis=(0, 1))               # rotation by 90 degrees and shift: a permutation
gain = 1.0 + 0.6 * np.tanh((xx - c0) / 8.0) * np.cos((yy - c0) / 9.0)                    # smooth positive gain over the records
def frame(img): return gain * relabel(img)                                              # the reversible frame T = diag(g) Pi
wT = np.stack([frame(w[:, a].reshape(n, n)).ravel() for a in range(N)], 1)
hT = 1.0 / (gain.ravel() ** 2 * sigma ** 2)                                             # metric of the embedding space in the new frame
G_T = wT.T @ (hT[:, None] * wT)
print("metric G:\n", np.round(G, 1)); print("gain range", round(gain.min(), 2), round(gain.max(), 2))
print("max |G' - G| =", np.abs(G_T - G).max())
print("is T an isometry? max |h' - h| =", np.abs(hT - h).max())

vmax = np.abs(z).max()
fig = plt.figure(figsize=(16, 12.9))
gs = fig.add_gridspec(3, 8, hspace=0.42, wspace=0.6)
# (a) the context space: the context as a column vector of three components
ax = fig.add_subplot(gs[0, 0:1])
vcol = 1.0
for k, val in enumerate(tx):
    col = plt.cm.RdBu_r(0.5 + 0.5 * val / vcol)
    ax.add_patch(plt.Rectangle((0, 2 - k), 1, 1, facecolor=col, edgecolor="k", lw=1.0))
    ax.text(0.5, 2.5 - k, f"{val:+.1f}", ha="center", va="center", fontsize=11, color="white" if abs(val) > 0.6 else "black")
    ax.text(-0.15, 2.5 - k, rf"$\tilde x_{k+1}$", ha="right", va="center", fontsize=12)
ax.set_xlim(-0.9, 1.1); ax.set_ylim(-0.2, 3.2); ax.set_aspect("equal"); ax.axis("off")
ax.set_title("(a) The context:\na vector in\nthe context space", fontsize=11)
# (b) the footprints, side by side
sub = gs[0, 1:6].subgridspec(1, 3, wspace=0.06)
for a in range(N):
    axb = fig.add_subplot(sub[0, a])
    axb.imshow(w[:, a].reshape(n, n), cmap="Reds", vmin=0, vmax=1, origin="lower")
    axb.set_xticks([]); axb.set_yticks([]); axb.set_title(rf"$w_i{{}}^{a+1}$", fontsize=11)
    if a == 1: axb.text(0.5, 1.16, "(b) The footprints, the columns of the embedding: one pattern per component", transform=axb.transAxes, ha="center", fontsize=11)
# (c), (d)
for ax, img, title in [(fig.add_subplot(gs[0, 6:8]), ctx, r"(c) The context embedded, $w_i{}^a\tilde x_a$" + "\n(the patterns, weighted and summed)"),
                       (fig.add_subplot(gs[1, 0:2]), bg, r"(d) The background, $e_i$" + "\n(noise of the detector)")]:
    ax.imshow(img, cmap="RdBu_r", vmin=-vmax, vmax=vmax, origin="lower"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=11)
# (e) records
ax = fig.add_subplot(gs[1, 2:4])
ax.imshow(z, cmap="RdBu_r", vmin=-vmax, vmax=vmax, origin="lower"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title(r"(e) The records, $z_i=w_i{}^a\tilde x_a+e_i$" + "\n(the embedded context and the background)", fontsize=11)
# (f) metric
ax = fig.add_subplot(gs[1, 4:6])
ax.imshow(G, cmap="Reds")
for a in range(N):
    for b in range(N):
        ax.text(b, a, f"{G[a, b]:.0f}", ha="center", va="center", fontsize=12, color="white" if G[a, b] > G.max() / 2 else "black")
ax.set_xticks(range(N)); ax.set_yticks(range(N)); ax.set_xticklabels(["1", "2", "3"]); ax.set_yticklabels(["1", "2", "3"])
ax.set_xlabel("component $b$"); ax.set_ylabel("component $a$")
ax.set_title(r"(f) The metric $G^{ab}=h^{ij}w_i{}^aw_j{}^b$" + "\n(the overlap of the footprints)", fontsize=11)
# (g)-(j) a reversible frame
ax = fig.add_subplot(gs[2, 0:2])
im = ax.imshow(gain, cmap="Greens", vmin=0, vmax=gain.max(), origin="lower"); ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
ax.set_title("(g) A reversible frame $T$: the grid rotated,\nshifted and multiplied by a gain $g_i$", fontsize=11)
ax = fig.add_subplot(gs[2, 2:4])
zT = frame(z); vT = np.abs(zT).max()
ax.imshow(zT, cmap="RdBu_r", vmin=-vT, vmax=vT, origin="lower"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title("(h) The records in the new frame, $Tz$\n(context and background transformed together)", fontsize=11)
ax = fig.add_subplot(gs[2, 4:6])
im = ax.imshow(hT.reshape(n, n) / h, cmap="Purples", origin="lower"); ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
ax.set_title("(i) The metric of the embedding space, $h'^{ii}/h$\n(the background is no longer uniform)", fontsize=11)
ax = fig.add_subplot(gs[2, 6:8])
ax.imshow(G_T, cmap="Reds")
for a in range(N):
    for b in range(N):
        ax.text(b, a, f"{G_T[a, b]:.0f}", ha="center", va="center", fontsize=12, color="white" if G_T[a, b] > G_T.max() / 2 else "black")
ax.set_xticks(range(N)); ax.set_yticks(range(N)); ax.set_xticklabels(["1", "2", "3"]); ax.set_yticklabels(["1", "2", "3"])
ax.set_xlabel("component $b$"); ax.set_ylabel("component $a$")
ax.set_title("(j) The metric of the context space in the\nnew frame, $G'=(Tw)^{\\mathsf{T}} h'(Tw)$: the same as (f)", fontsize=11)
fig.savefig("fig_problem.pdf", bbox_inches="tight"); fig.savefig("fig_problem.png", dpi=100, bbox_inches="tight")
print("figure written")
