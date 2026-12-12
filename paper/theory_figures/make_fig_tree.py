"""
make_fig_tree.py -- the tree of concepts of a record (Section 3.2 of the main text). A schematic, no data. Writes ../fig_tree.pdf.
Usage: python3 make_fig_tree.py
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
BLUE, ORANGE, AQUA, INK, GREY = "#257de0", "#f47230", "#00b894", "#1c1c1c", "#6b6b6b"
plt.rcParams.update({"font.size": 8.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(7.2, 5.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 116); ax.axis("off")
def box(x, y, text, w=20, h=7, ec=INK, lw=0.9, fs=8.5, weight="normal"):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.3,rounding_size=1.6", fc="white", ec=ec, lw=lw, zorder=3))
    ax.text(x, y, text, ha="center", va="center", color=INK, fontsize=fs, zorder=4, fontweight=weight, linespacing=1.25)
def line(x0, y0, x1, y1, c, lw=2.6): ax.plot([x0, x1], [y0, y1], color=c, lw=lw, solid_capstyle="round", zorder=1)
def tag(x, y, text, fs=7.8):
    ax.text(x, y, text, ha="center", va="center", color=INK, fontsize=fs, linespacing=1.15, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=ORANGE, lw=1.0), zorder=4)
def leaf(x, y, text):
    ax.plot([x], [y], "o", ms=9, color=AQUA, mec="white", mew=1.2, zorder=5); ax.text(x, y - 4.2, text, ha="center", va="top", color=INK, fontsize=8, linespacing=1.2)
xc = 50
# the trunk
box(xc, 111, "record  $\\mathbf{z}(t)$", w=22, weight="bold")
line(xc, 107, xc, 73, BLUE, 4.2)
box(xc, 99.5, "symmetries (unitary)\nshifts, rotation", w=30, h=9, ec=BLUE, lw=1.3)
box(xc, 86.5, "with an inverse (invertible)\ngain, dilation", w=30, h=9, ec=BLUE, lw=1.3)
box(xc, 74, "held record  $\\bar{\\mathbf{z}}^0$   +   background", w=40, h=7, weight="bold")
ax.text(68.5, 93, "the trunk: undone on the\nrecords alone; each\nleaves a frame $s_k(t)$", ha="left", va="center", color=GREY, fontsize=8, linespacing=1.3)
# the key
kx, ky = 1.5, 108
ax.plot([kx, kx + 4], [ky, ky], color=BLUE, lw=4, solid_capstyle="round"); ax.text(kx + 5.5, ky, "reversible concept", va="center", color=INK, fontsize=8)
ax.plot([kx, kx + 4], [ky - 5.5, ky - 5.5], color=ORANGE, lw=2.6, solid_capstyle="round"); ax.text(kx + 5.5, ky - 5.5, "selection: a branching", va="center", color=INK, fontsize=8)
ax.plot([kx + 2], [ky - 11], "o", ms=9, color=AQUA, mec="white", mew=1.2); ax.text(kx + 5.5, ky - 11, "leaf: a response", va="center", color=INK, fontsize=8)
# the first branching
xs = (24, 76)
for x in xs: line(xc, 70, x, 54.5, ORANGE)
tag(xc, 61, "selection (measurement):\nwhich thing", fs=8)
for x, name in zip(xs, ("the cat", "the car")):
    box(x, 51, name, w=16, h=6.5, weight="bold")
    line(x, 47.5, x, 36, BLUE, 3.2)
    box(x, 41, "its own frame: place, size", w=34, h=6, ec=BLUE, lw=1.3, fs=8)
# the second branchings and the leaves
for x, sel in ((24, ("which\nbreed", "which\ncolour")), (76, ("which\nmodel", "which way\nit moves"))):
    for dx, s_, l_ in zip((-14, 14), sel, ("label", "a few numbers")):
        line(x, 36.5, x + dx, 14, ORANGE)
        tag(x + dx * 0.52, 25, s_)
        leaf(x + dx, 12.5, l_)
ax.text(xc, 27, "label told (training):\none branch, a pure state", ha="center", va="center", color=GREY, fontsize=8, linespacing=1.3)
ax.text(xc, 15.5, "label not told:\nsummed over,\na mixed state", ha="center", va="center", color=GREY, fontsize=8, linespacing=1.3)
fig.savefig("../fig_tree.pdf", bbox_inches="tight", pad_inches=0.05); fig.savefig("../work/fig_tree.png", dpi=110, bbox_inches="tight", pad_inches=0.05)
