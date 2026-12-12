"""
make_fig_first_step.py -- the three figures of the first step and of the new concept for the main text, 2026-12-03.
Data: fig_data_video_rot21.npz, fig_data_video_shift.npz (check_loop_video_rot.py 21, check_loop_video.py), fig_data_second_step.pkl (check_second_step_image.py),
fig_data_solitons.pkl (check_soliton_template.py). Output: ../fig_video.pdf, ../fig_one_maximisation.pdf, ../fig_solitons.pdf (and PNG copies here).
Usage: python3 make_fig_first_step.py
"""
import numpy as np, pickle, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "font.family": "serif", "mathtext.fontset": "cm",
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.titlesize": 8, "axes.labelsize": 8, "legend.frameon": False})
BLUE, ORANGE, AQUA, INK, GREY = "#257de0", "#f47230", "#00b894", "#222222", "#8a8a8a"
def img(ax, a, title=None, vmin=0, vmax=1):
    ax.imshow(a, cmap="gray", vmin=vmin, vmax=vmax, interpolation="nearest"); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    if title: ax.set_title(title, pad=3)
# ---------------- the video ----------------
V = np.load("fig_data_video_rot21.npz"); Ssh = np.load("fig_data_video_shift.npz")["S"]
fig = plt.figure(figsize=(7.0, 5.3)); gs = fig.add_gridspec(3, 6, height_ratios=[1.0, 1.35, 1.0], hspace=0.42, wspace=1.1)
for i, (k, t) in enumerate((("Z0", 1), ("Z17", 18), ("Z35", 36))):
    img(fig.add_subplot(gs[0, 2 * i:2 * i + 2]), V[k], f"record {t} of 36")
rows = np.where(Ssh.max(1) > 0)[0]; cols = np.where(Ssh.max(0) > 0)[0]; Ssh = Ssh[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
St = V["S"][rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
img(fig.add_subplot(gs[1, 0:3]), Ssh, "scene learned, frame = two shifts\n" + r"$\sigma=0.086$,  $\ln p=1.33\times10^{6}$")
img(fig.add_subplot(gs[1, 3:6]), St, "scene learned, frame = two shifts and a turn\n" + rf"$\sigma={float(V['sig']):.3f}$,  $\ln p=2.29\times10^{{6}}$")
mf = V["mean_fr"]; t = np.arange(1, len(mf) + 1)
ax = fig.add_subplot(gs[2, 0:3]); ax.plot(t, mf[:, 2], color=BLUE, lw=1.6, marker="o", ms=2.5); ax.set_xlabel("record"); ax.set_ylabel("turn of the frame (degrees)")
ax.set_title("the turn found for each record", pad=3); ax.grid(axis="y", color="#e6e6e6", lw=0.5)
ax = fig.add_subplot(gs[2, 3:6]); ax.plot(mf[:, 1] - mf[0, 1], mf[:, 0] - mf[0, 0], color=BLUE, lw=1.2, marker="o", ms=2.5)
ax.annotate("1", (0, 0), textcoords="offset points", xytext=(5, -3), color=INK); ax.annotate("36", (mf[-1, 1] - mf[0, 1], mf[-1, 0] - mf[0, 0]), textcoords="offset points", xytext=(4, 4), color=INK)
ax.set_xlabel("shift across (pixels)"); ax.set_ylabel("shift down (pixels)"); ax.set_aspect("equal", adjustable="datalim"); ax.invert_yaxis(); ax.set_title("the path of the frame", pad=3); ax.grid(color="#e6e6e6", lw=0.5)
fig.savefig("../fig_video.pdf", bbox_inches="tight"); fig.savefig("fig_video.png", dpi=170, bbox_inches="tight"); plt.close(fig)
# ---------------- two steps and one maximisation ----------------
P = pickle.load(open("fig_data_second_step.pkl", "rb")); SV = P["SAVE"]; keys = list(SV.keys())
names = ["two steps\nin order", "one maximisation,\nfrom the two steps", "one maximisation,\nfrom nothing"]
fig, axs = plt.subplots(2, 5, figsize=(7.0, 3.5), gridspec_kw=dict(wspace=0.1, hspace=0.5))
lo, hi = P["A_true"].min(), P["A_true"].max()
img(axs[0, 0], P["Z0"], "one record", vmin=P["Z0"].min(), vmax=P["Z0"].max()); img(axs[0, 1], P["A_true"], "the truth", vmin=lo, vmax=hi); lob, hib = P["B_true"].min(), P["B_true"].max()
img(axs[1, 0], P["F0"], "its response", vmin=P["F0"].min(), vmax=P["F0"].max()); img(axs[1, 1], P["B_true"], "the truth", vmin=lob, vmax=hib)
for j, k in enumerate(keys):
    r = SV[k]; img(axs[0, j + 2], r["A"], names[j], vmin=lo, vmax=hi); axs[0, j + 2].set_xlabel(f"error {r['eA']:.3f}", labelpad=2)
    img(axs[1, j + 2], r["B"], vmin=lob, vmax=hib); axs[1, j + 2].set_xlabel(f"error {r['eB']:.3f}\n" + rf"$\ln p={r['ev'] / 1e3:.1f}\times10^3$", labelpad=2)
axs[0, 0].set_ylabel("record in the\nreference frame"); axs[1, 0].set_ylabel("response in the\nreference frame")
fig.savefig("../fig_one_maximisation.pdf", bbox_inches="tight"); fig.savefig("fig_one_maximisation.png", dpi=170, bbox_inches="tight"); plt.close(fig)
# ---------------- solitons ----------------
FIG = pickle.load(open("fig_data_solitons.pkl", "rb"))
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.3), sharey=True, gridspec_kw=dict(wspace=0.08))
titles = {"(a) skewed": "skewed", "(b) flat top": "flat top", "(c) two peaks": "two peaks"}
for ax, (sname, d) in zip(axs, FIG.items()):
    N = len(d["true"]); x = (np.arange(N) + N // 2) % N - N // 2; o = np.argsort(x); sel = np.abs(x[o]) <= 22
    free = d["rows"]["free (128 values)"]; best = d["rows"][d["best"]]
    ax.plot(x[o][sel], free[0][o][sel], color=ORANGE, lw=1.0, label="free, 128 numbers")
    ax.plot(x[o][sel], best[0][o][sel], color=BLUE, lw=1.8, label="solitons")
    ax.plot(x[o][sel], d["true"][o][sel], color=INK, lw=0.8, ls=(0, (4, 2)), label="the structure")
    Ns = (len(best[3]) - 2) // 2; beta = np.exp(best[3][0]); ks = np.sort(np.exp(best[3][1:1 + Ns]))[::-1]
    ax.set_title(f"{titles[sname]}:  " + r"$\beta^2\kappa_n^2=$" + ", ".join(f"{v:.2f}" for v in (beta * ks) ** 2 if v > 0.02), pad=4)
    ax.grid(axis="y", color="#e6e6e6", lw=0.5); ax.set_ylim(-0.12, 1.42)
    ax.text(0.97, 0.95, f"error: free {free[2]:.3f}\nsolitons, {2 * Ns + 2} numbers: {best[2]:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=6.5, color=INK)
axs[0].set_ylabel("record in the reference frame"); axs[1].set_xlabel("place in the reference frame (pixels)")
h_, l_ = axs[0].get_legend_handles_labels(); fig.legend(h_, l_, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.14), fontsize=7)
fig.savefig("../fig_solitons.pdf", bbox_inches="tight"); fig.savefig("fig_solitons.png", dpi=170, bbox_inches="tight"); plt.close(fig)
print("figures written")
