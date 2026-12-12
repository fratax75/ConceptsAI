"""
Fig. 2 of the main text: the complexity (Section 4), from the learning curves of complexity_curves_results.txt through make_complexity_collapse.py (which this script imports).
(a) The collapse: log2 of the samples at which each learning curve reaches an accuracy eps, against Sigma(eps) N; a line fitted per family of smoothness, whose intercept is the family's constant;
    colour nu, marker eps; open markers B < (L/l)^N.
(b) The universal line: the measured ratios log2 B(N)/B(N0) at the same accuracy and smoothness against Sigma(eps) (N - N0), on which the family's constant cancels (both families, slope
    0.80 through the origin); the ceiling of 5e9 labelled samples with the measured anchor B0 = 30 (one component at 1%); three rulers for the accuracy chosen, eps = 10%, 5%, 1%
    (L/l = 2, nu = 2: 1.83, 2.08, 2.66 bits per component) with N = 6, 12, 20, 30, open above the ceiling: the N that labels reach at each accuracy.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import make_complexity_collapse as cc
fig, ax = plt.subplots(1, 2, figsize=(12, 5.3))
col = {1.5: "C1", 2.5: "C2"}; mk = {0.5: "v", 0.3: "o", 0.2: "<", 0.1: "s", 0.05: ">", 0.03: "^", 0.02: "p", 0.01: "D", 0.005: "h", 0.002: "*", 0.001: "X"}
for N, nu, eps, b, x, y, ok in cc.points: ax[0].plot(x, y, mk[eps], color=col[nu], ms=6, mfc=col[nu] if ok else "none")
for nu in (1.5, 2.5):
    a, b0 = cc.fam[nu]; xs = np.array([p[4] for p in cc.points if p[1] == nu]); t = np.linspace(xs.min() - 0.5, xs.max() + 0.5, 5)
    ax[0].plot(t, a * t + b0, "-", color=col[nu], lw=0.9, label=f"$\\nu={nu:g}$: slope {a:.2f}, $C_\\nu={2 ** b0:.1f}$")
for eps in (0.3, 0.1, 0.03, 0.01, 0.001): ax[0].plot([], [], mk[eps], color="0.4", label=f"$\\varepsilon={100 * eps:g}\\%$")
ax[0].plot([], [], "o", mfc="none", color="0.4", label="open: $B<(L/\\ell)^N$")
ax[0].set_xlabel("$\\Sigma(\\varepsilon)\\,N$ (bits)"); ax[0].set_ylabel("$\\log_2 B$ at the accuracy $\\varepsilon$"); ax[0].set_title("(a) the complexity sets the samples; $L/\\ell=4$", fontsize=14)
ax[0].legend(fontsize=9, frameon=False, ncol=2, loc="upper left")
s_u, B0 = cc.slope, cc.anchor; xx = np.linspace(0, 80, 5); ax[1].plot(xx, s_u * xx, "k-", lw=1.4, label=f"universal line, slope {s_u:.2f} (measured)")
for nu, eps, N0, N, x, y, ok in cc.ratios: ax[1].plot(x, y, "o", color=col[nu], ms=4, alpha=0.8)
for nu in (1.5, 2.5): ax[1].plot([], [], "o", color=col[nu], ms=4, label=f"measured ratios, $\\nu={nu:g}$")
ceil = np.log2(5e9 / B0); ax[1].axhline(ceil, color="k", ls=":", lw=1); ax[1].text(0.8, ceil + 1.0, f"$5\\times10^9$ labelled samples ($B_0={B0:.0f}$)", fontsize=11)
xc = ceil / s_u; ax[1].plot([xc, xc], [0, ceil], color="0.5", ls="--", lw=1)
rul = {0.10: ("o", "C0", "10"), 0.05: ("s", "C4", "5"), 0.01: ("^", "C3", "1")}
for eps, (m, c, lab) in rul.items():
    Sg = 1 + np.log2(1 / eps) / 4; Nmax = 1 + xc / Sg
    for N in (6, 12, 20, 30): x = Sg * (N - 1); ax[1].plot(x, s_u * x, m, color=c, ms=8, mfc=c if s_u * x <= ceil else "none", zorder=5)
    ax[1].plot([], [], m, color=c, ms=8, label=f"$\\varepsilon={lab}\\%$: {Sg:.2f} bits/comp., labels reach $N\\simeq{Nmax:.0f}$")
for N in (6, 12, 20, 30): ax[1].text(2.66 * (N - 1) + 0.8, s_u * 2.66 * (N - 1) - 2.8, f"$N={N}$", fontsize=10, color="0.3")
ax[1].set_xlim(0, 80); ax[1].set_ylim(0, 70); ax[1].set_xlabel("complexity $\\Sigma(\\varepsilon)\\,(N-N_0)$ (bits)"); ax[1].set_ylabel("$\\log_2 B/B_0$, samples needed")
ax[1].set_title("(b) the samples that labels can buy", fontsize=14); ax[1].legend(fontsize=9, frameon=False, loc="upper left")
fig.tight_layout(); fig.savefig("fig_scaling.pdf"); fig.savefig("fig_scaling.png", dpi=110)
