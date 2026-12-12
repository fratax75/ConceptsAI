"""Figure for Part II, training mode (from global_test/training_mode.py)."""
import os, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False})
HERE = os.path.dirname(os.path.abspath(__file__)); GT = os.path.join(os.path.dirname(HERE), "global_test")
J = lambda f: json.load(open(os.path.join(GT, f)))["results"]
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6))
for a, N, extra in [(ax[0], 6, "training_mode_N6_n1_K16-32-64.json"), (ax[1], 3, None)]:
    R = J(f"training_mode_N{N}_n1.json")
    Ks = sorted(int(k) for k in R)
    rows = [(K, R[str(K)]) for K in Ks]
    if extra:
        R2 = J(extra); rows += [(int(k), v) for k, v in R2.items() if int(k) > 16]
    Ks = [k for k, _ in rows]
    for key, lab, sty in [("oracle_known_amplitudes", "oracle: known amplitudes (ceiling)", "k--"),
                          ("identical_X_group", "case A: batches of one physical state", "o-"),
                          ("baseline", "baseline: covariance likelihood", "s:"),
                          ("F_group", "case B: batches of one output value", "^-")]:
        col = {"oracle_known_amplitudes": "0.3", "identical_X_group": "#1f5fa8", "baseline": "0.55", "F_group": "#c0392b"}[key]
        a.plot(Ks, [v[key] for _, v in rows], sty, color=col, label=lab, ms=4)
    a.set_xscale("log", base=2); a.set_xticks(Ks); a.set_xticklabels(Ks)
    a.set(xlabel="samples per batch $K$", ylabel="fraction of shifts found exactly", ylim=(0, 0.85),
          title=f"({'a' if N == 6 else 'b'}) {N} fields, noise 1.0")
    if N == 6: a.legend(frameon=False, loc="upper left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_training_mode.pdf"))
