"""Fig. 2 of the new Section 3: the hidden concepts of a record, on the video of the hand-held camera.

Data: fig_data_video_rot21.npz, written by check_loop_video_rot.py (the scene S, the mean frame of each record:
shift along the rows, shift along the columns, angle in degrees; and the records 0, 17, 35).
A record turned by minus its angle is the window of the scene at (R + shift_rows, R + shift_columns), R = 32.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
from scipy.ndimage import rotate

BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#555555"
d = np.load("fig_data_video_rot21.npz")
S, fr = d["S"], d["mean_fr"]
Z = {0: d["Z0"], 17: d["Z17"], 35: d["Z35"]}
h, w = Z[0].shape; R = 32
ts = [0, 17, 35]; cols = [BLUE, ORANGE, AQUA]

def turned(t):
    return rotate(Z[t], -fr[t, 2], reshape=False, order=1, mode="constant", cval=np.nan)
def placed(t):
    C = np.full(S.shape, np.nan); i, j = int(round(R + fr[t, 0])), int(round(R + fr[t, 1]))
    C[i:i + h, j:j + w] = turned(t); return C
# check of the convention: the placed record against the scene
out = []
for t in ts:
    P = placed(t); m = np.isfinite(P)
    c = np.corrcoef(P[m], S[m])[0, 1]; res = np.sqrt(np.mean((P[m] - S[m]) ** 2)) / np.std(S[m])
    c0 = np.corrcoef(Z[t].ravel(), S[R:R + h, R:R + w].ravel())[0, 1]
    out.append("record %2d: correlation with the scene %.3f once turned and shifted (%.3f as it is); what is left: %.2f of the spread of the scene" % (t + 1, c, c0, res))
open("make_fig_concepts_tree_results.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))

fig = plt.figure(figsize=(8.8, 6.88))
def im(ax, A, col=None, lw=2.0):
    ax.imshow(A, cmap="gray", vmin=0, vmax=1); ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_edgecolor(col or "#999999"); s_.set_linewidth(lw if col else 0.8)
x0, wd, gap, hh = 0.030, 0.165, 0.012, 0.165
rows = {"rec": 0.805, "rot": 0.575, "sh": 0.330}
for k, t in enumerate(ts):
    x = x0 + k * (wd + gap)
    a = fig.add_axes([x, rows["rec"], wd, hh]); im(a, Z[t], cols[k]); a.set_title("record %d" % (t + 1), fontsize=10, color=cols[k], pad=3)
    a = fig.add_axes([x, rows["rot"], wd, hh]); im(a, np.nan_to_num(turned(t), nan=1.0), cols[k])
    a = fig.add_axes([x, rows["sh"], wd, hh * 1.12]); im(a, np.nan_to_num(placed(t), nan=1.0), cols[k])
xm = 0.085
def arrow(y1, y2, text, sub):
    fig.patches.append(FancyArrowPatch((xm, y1), (xm, y2), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=15, lw=1.6, color=GREY))
    yt = (y1 + y2) / 2 + (0.011 if sub else 0.0)
    fig.text(xm + 0.016, yt, text, fontsize=10, weight="bold", va="center", color="black")
    if sub: fig.text(xm + 0.016, yt - 0.024, sub, fontsize=8.8, va="center", color=GREY)
arrow(rows["rec"] - 0.006, rows["rot"] + hh + 0.008, "unitary concept: the rotation, undone", r"$e^{-s_\theta Q^\theta}$ on each record")
arrow(rows["rot"] - 0.006, rows["sh"] + hh * 1.12 + 0.008, "unitary concepts: the two shifts, undone", r"$e^{-s_1Q^1-s_2Q^2}$: each record a window of one scene")
arrow(rows["sh"] - 0.006, 0.272, "invertible concepts (gain, dilation): in the same way", "")
# the held record and the background
a = fig.add_axes([x0 + 0.015, 0.020, 0.235, 0.205]); im(a, S)
a.set_title(r"the record that is held, $\bar{\mathbf{z}}^0$", fontsize=9.5, pad=3)
for k, t in enumerate(ts):
    a.contour(np.isfinite(placed(t)).astype(float), levels=[0.5], colors=[cols[k]], linewidths=1.5)   # the window of each record on the scene
a2 = fig.add_axes([x0 + 0.290, 0.020, 0.235, 0.205])
P = placed(35); bg = P - S; a2.imshow(np.where(np.isfinite(bg), bg, 0.0), cmap="gray", vmin=-0.35, vmax=0.35); a2.set_xticks([]); a2.set_yticks([])
for s_ in a2.spines.values(): s_.set_edgecolor("#999999")
a2.set_title(r"the background of record 36, $\mathbf{e}$", fontsize=9.5, pad=3)
fig.text(x0 + 0.270, 0.122, "+", fontsize=16, ha="center", va="center")
# right column: concept, implementation, description
xr = 0.605
def head(y, title, body):
    fig.text(xr, y, title, fontsize=10.5, weight="bold", color="black", va="top")
    fig.text(xr, y - 0.030, body, fontsize=9, va="top", color=GREY, linespacing=1.25)
head(0.985, "concept", "the operator: the same for all the records,\nwhatever the pixels it is written on")
head(0.890, "implementation", r"the matrix $e^{s_kQ^k}$ that turns and shifts" + "\nthe values of a record (left)")
head(0.795, "description", r"the frame $s_k(t)$ of each record: three numbers")
tt = np.arange(1, len(fr) + 1)
ax = fig.add_axes([xr + 0.050, 0.455, 0.335, 0.265])
ax.plot(tt, fr[:, 2], color="black", lw=1.8, label="rotation (degrees)")
ax.plot(tt, fr[:, 1], color=GREY, lw=1.4, ls="--", label="shift along the width (pixels)")
ax.plot(tt, fr[:, 0], color=GREY, lw=1.4, ls=":", label="shift along the height (pixels)")
for k, t in enumerate(ts): ax.axvline(t + 1, color=cols[k], lw=1.5, alpha=0.9)
ax.set_xlabel("record $t$", fontsize=9, labelpad=1); ax.set_ylabel(r"$s_k(t)$", fontsize=9.5, labelpad=1); ax.tick_params(labelsize=8)
ax.set_ylim(-18, 38); ax.legend(fontsize=7.8, frameon=False, loc="upper left", borderaxespad=0.2); ax.spines[["top", "right"]].set_visible(False)
fig.text(xr, 0.385, "in words: the camera turns by %.1f degrees\nand moves up over the scene" % (fr[-1, 2] - fr[0, 2]), fontsize=9, va="top", color=GREY, style="italic", linespacing=1.25)
# selections and leaves
fig.text(xr, 0.300, "selection concepts: a branching,\nby labels that are told", fontsize=10.5, weight="bold", va="top", linespacing=1.2)
def box(x, y, text, col):
    fig.text(x, y, text, fontsize=9, ha="center", va="center", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=col, lw=1.3))
xs = [xr + 0.055, xr + 0.190, xr + 0.325]; names = ["the tree", "the vase", "the plant"]
yb = 0.190
for x, nme in zip(xs, names):
    box(x, yb, nme, "black")
    fig.patches.append(FancyArrowPatch((x, yb - 0.022), (x, yb - 0.052), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=GREY))
    box(x, yb - 0.075, r"its frame $s_k$", GREY)
    fig.patches.append(FancyArrowPatch((x, yb - 0.097), (x, yb - 0.127), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=GREY))
fig.text(xs[0], yb - 0.152, "in the middle,\nupright", fontsize=8.6, ha="center", va="center", color=GREY, style="italic")
fig.text(xs[1], yb - 0.152, "below the tree,\nround", fontsize=8.6, ha="center", va="center", color=GREY, style="italic")
fig.text(xs[2], yb - 0.152, "to the left,\nsmaller", fontsize=8.6, ha="center", va="center", color=GREY, style="italic")
fig.savefig("../fig_concepts_tree.pdf", bbox_inches="tight", pad_inches=0.05)
fig.savefig("/tmp/fig_concepts_tree.png", dpi=95, bbox_inches="tight", pad_inches=0.05)
