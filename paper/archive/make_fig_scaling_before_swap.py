"""Figure: the law of learning with the number of samples (Section 4.1). Data: learning_curve_results.txt (make_learning_curve_test.py).
(a) error on new contexts against B for the response of smoothness nu = 3/2, N = 1, 2, 3, 4, 6, with the slopes -2 nu/N of the law;
(b) the measured slope (last three record sizes) against the predicted -2 nu/N, for nu = 1/2, 3/2, 5/2 and N = 1..6;
(c) the samples needed, Eq. (22), B = (L/l)^N (sigma^2/eps)^(N/2nu), with L/l = 2, for sigma^2/eps = 10, 100, 1000 at nu = 2 and 100 at nu = 1;
    shaded, the dimensions N = 2 nu/alpha from the published exponents alpha = 0.07 to 0.35 (nu = 1 to 2); dotted, 5e9 samples (LAION-5B);
(d) the complexity: log2 of the B at which each learning curve crosses an accuracy eps (0.3, 0.1, 0.03, 0.01 of the variance, where the curve covers it) against Sigma N,
    Sigma = log2(L/l) + log2(sigma_F^2/eps)/(2 nu) with L/l = 4 of the simulations; a line fitted per smoothness (the family's prefactor); open markers: B < (L/l)^N (make_complexity_collapse.py)."""
import re, numpy as np, matplotlib, matplotlib.ticker
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 15, "axes.titlesize": 14, "legend.fontsize": 11})
Bs = np.array([125, 250, 500, 1000, 2000, 4000]); L = open("learning_curve_results.txt").read().strip().split("\n")
data = {}
for l in L:
    N = int(re.search(r"N=(\d)", l).group(1))
    for nu_s, nu in (("1/2", 0.5), ("3/2", 1.5), ("5/2", 2.5)):
        m = re.search(rf"nu={nu_s}: slope (-?[\d.]+) \(last three (-?[\d.]+)\), predicted (-?[\d.]+), errors ([\d.e+\- ]+?)(?: \||$)", l)
        data[(N, nu)] = (float(m.group(2)), float(m.group(3)), np.array([float(x) for x in m.group(4).split()]))
fig, axs = plt.subplots(2, 2, figsize=(12, 10.5)); ax = [axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]]
cols = plt.cm.viridis(np.linspace(0, 0.9, 5))
for c, N in zip(cols, (1, 2, 3, 4, 6)):
    e = data[(N, 1.5)][2]; ax[0].loglog(Bs, e, "o-", color=c, label=f"$N={N}$")
    ref = e[-1] * (Bs / Bs[-1]) ** (-3.0 / N); ax[0].loglog(Bs, ref, "--", color=c, lw=0.8)
ax[0].set_xlabel("samples $B$"); ax[0].set_ylabel("error on new contexts (relative)"); ax[0].set_title("(a) smoothness $\\nu=3/2$; dashed: slope $-2\\nu/N$", fontsize=14)
ax[0].legend(fontsize=11, frameon=False)
ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax[0].set_xticks([125, 250, 500, 1000, 2000, 4000]); ax[0].set_xticklabels(["125", "250", "500", "1000", "2000", "4000"])
mk = {0.5: "o", 1.5: "s", 2.5: "^"}
for (N, nu), (sl, pr, e) in sorted(data.items()):
    if N == 1 and nu == 2.5: continue                                   # floor of the generator
    ax[1].plot(-pr, -sl, mk[nu], color=plt.cm.plasma(N / 7), ms=7)
    ax[1].annotate(str(N), (-pr, -sl), textcoords="offset points", xytext=(5, -4), fontsize=11)
t = np.linspace(0, 3.2, 10); ax[1].plot(t, t, "k-", lw=0.8)
ax[1].set_xlabel("predicted $2\\nu/N$"); ax[1].set_ylabel("measured slope (last three records)"); ax[1].set_title("(b) the law; labels: $N$", fontsize=14)
for nu in (0.5, 1.5, 2.5): ax[1].plot([], [], mk[nu], color="0.3", label=f"$\\nu={nu:g}$")
ax[1].legend(fontsize=11, frameon=False, loc="upper left")
Nn = np.arange(1, 61)
ax[2].axvspan(2 * 1 / 0.35, 2 * 2 / 0.07, color="0.9", zorder=0)
for r, nu, st in ((10, 2, "-"), (100, 2, "-"), (1000, 2, "-"), (100, 1, "--")):
    Bn = 2.0 ** Nn * r ** (Nn / (2 * nu)); ax[2].semilogy(Nn, Bn, st, lw=1.4, label=f"$\\sigma_F^2/\\varepsilon={r}$, $\\nu={nu}$")
ax[2].axhline(5e9, color="k", ls=":", lw=1); ax[2].text(1.5, 9e9, "$5\\times10^9$ samples", fontsize=11)
ax[2].set_ylim(1, 1e40); ax[2].set_xlim(1, 60); ax[2].set_xlabel("components of the context $N$"); ax[2].set_ylabel("samples needed $B$")
ax[2].set_title("(c) the law, $L/\\ell=2$; shaded: $N=2\\nu/\\alpha$ published", fontsize=14); ax[2].legend(fontsize=10, frameon=False, loc="upper left")
Ll = 4.0; rows = []
for (N, nu), (sl, pr, e) in sorted(data.items()):
    if N == 1 and nu == 2.5: continue
    for eps in (0.3, 0.1, 0.03, 0.01):
        if eps < e.min() or eps > e.max(): continue
        lB = np.interp(np.log(eps), np.log(e[::-1]), np.log(Bs[::-1])); Sg = np.log2(Ll) + np.log2(1 / eps) / (2 * nu)
        rows.append((N, nu, eps, Sg * N, np.log2(np.exp(lB)), np.exp(lB) > Ll ** N))
mk4 = {0.3: "o", 0.1: "s", 0.03: "^", 0.01: "D"}; col4 = {0.5: "C0", 1.5: "C1", 2.5: "C2"}
for r in rows: ax[3].plot(r[3], r[4], mk4[r[2]], color=col4[r[1]], ms=7, mfc=col4[r[1]] if r[5] else "none")
for nu in (1.5, 2.5):
    xs = np.array([r[3] for r in rows if r[1] == nu]); ys = np.array([r[4] for r in rows if r[1] == nu]); a, b = np.polyfit(xs, ys, 1)
    t = np.linspace(xs.min() - 0.5, xs.max() + 0.5, 5); ax[3].plot(t, a * t + b, "-", color=col4[nu], lw=0.9, label=f"$\\nu={nu:g}$: slope {a:.2f}")
ax[3].plot([], [], "o", color=col4[0.5], label="$\\nu=1/2$")
for eps in mk4: ax[3].plot([], [], mk4[eps], color="0.4", label=f"$\\varepsilon/\\sigma_F^2={eps:g}$")
ax[3].plot([], [], "o", mfc="none", color="0.4", label="open: $B<(L/\\ell)^N$")
ax[3].set_xlabel("$\\Sigma N$ (bits)"); ax[3].set_ylabel("$\\log_2 B$ at the accuracy $\\varepsilon$"); ax[3].set_title("(d) the complexity sets the samples; $L/\\ell=4$", fontsize=14)
ax[3].legend(fontsize=9, frameon=False, ncol=2, loc="upper left")
plt.tight_layout(); plt.savefig("fig_scaling.pdf"); plt.savefig("fig_scaling.png", dpi=110)
