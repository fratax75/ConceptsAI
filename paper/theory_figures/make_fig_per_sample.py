"""Figure for Part II, one transformation per sample (from global_test/per_sample_shift.py and per_sample_em.py)."""
import os, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False})
HERE = os.path.dirname(os.path.abspath(__file__)); GT = os.path.join(os.path.dirname(HERE), "global_test")
E = np.load(os.path.join(GT, "per_sample_shift_energy.npy"))          # energy, correct, fields, noise
R = {nz: json.load(open(os.path.join(GT, f"per_sample_em_n{nz}.json"))) for nz in ["1", "0.3"]}
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6), gridspec_kw=dict(width_ratios=[1.1, 1]))
a = ax[0]
edges = np.array([0, 3, 6, 11, 16, 24, 35, 55, 90, 150, 400, 1e5])
for N, col, mk in [(1, "#c0392b", "o"), (3, "#1f5fa8", "s"), (6, "#2e8b57", "^")]:
    k = E[:, 2] == N; xs, ys = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        q = k & (E[:, 0] >= lo) & (E[:, 0] < hi)
        if q.sum() >= 12: xs.append(np.median(E[q, 0])); ys.append(E[q, 1].mean())
    a.semilogx(xs, ys, mk + "-", color=col, label=f"{N} field" + ("s" if N > 1 else ""))
a.axvline(2 * np.log(256), color="0.5", ls=":", lw=1); a.text(2 * np.log(256) * 1.05, 0.30, r"$2\ln L^2$", color="0.4", fontsize=8)
a.set(xlabel=r"per-sample signal energy $\varepsilon_b$", ylabel="fraction of shifts found exactly",
      title="(a) one sample, one shift: success is set by its own energy", ylim=(-0.02, 1.02))
a.legend(frameon=False, loc="upper left")
b = ax[1]
keys = [("G", "likelihood $G$"), ("G_plus_F", "+ response $F$"), ("G_plus_F_plus_prior", "+ prior (deconvolved)"), ("EM", "EM"),
        ("with_true_prior", "true prior (bound)")]
x = np.arange(len(keys)); wdt = 0.38
for j, (nz, col) in enumerate([("1", "#1f5fa8"), ("0.3", "#c0392b")]):
    vals = [R[nz]["EM"]["per_sample_correct"] if k == "EM" else R[nz]["per_sample_correct"][k] for k, _ in keys]
    b.bar(x + (j - 0.5) * wdt, vals, wdt, color=col, label=f"noise {float(nz):g}")
    for xi, v in zip(x + (j - 0.5) * wdt, vals): b.text(xi, v + 0.015, f"{v:.2f}", ha="center", fontsize=6.8)
b.set_xticks(x); b.set_xticklabels([l for _, l in keys], rotation=20, ha="right", fontsize=7.5)
b.set(ylabel="fraction of shifts found exactly", ylim=(0, 1.05), title="(b) adding the response, the population prior, EM")
b.legend(frameon=False, loc="center left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_per_sample.pdf"))
