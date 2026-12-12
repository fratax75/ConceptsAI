"""What a run reports, and the four measures that say whether the pipeline is right on a controlled stream:
 1. the path:        the frame found for each record against the true one;
 2. the held record: the scene found against the true one;
 3. the evidence:    its value at each turn (no turn lowers it), and what each added concept gains;
 4. the closure:     the background and the step returned by the loop against the true ones."""
import numpy as np


def measures(result, truth):
    out = {}
    diff = result["path"] - truth["path"]; gauge = np.median(diff, axis=0)                                # the frame of the scene is free: a common offset
    out["path_rms"] = np.sqrt(np.mean((diff - gauge) ** 2, axis=0)); out["path_gauge"] = gauge; out["path_worst"] = np.abs(diff - gauge).max(0)
    gy, gx = int(round(gauge[0])), int(round(gauge[1]))
    found = np.roll(result["scene"], (-gy, -gx), axis=(0, 1)); cover = np.roll(result["cover"], (-gy, -gx), axis=(0, 1))
    well = cover > 0.5 * cover.max()
    out["scene_rms"] = float(np.sqrt(np.mean((found - truth["scene"])[well] ** 2))); out["scene_contrast"] = float(truth["scene"][well].std())
    out["scene_part_seen"] = float(well.mean())
    ev = result["evidence"][result["first_turns"]:]; out["evidence"] = float(ev[-1]); out["evidence_smallest_rise"] = float(np.diff(ev).min()) if len(ev) > 1 else 0.0
    out["v"] = (result["v"], truth["v"]); out["D"] = (result["D"], truth["D_of_path"], truth["D_generating"]); out["drift"] = (result["drift"], truth["drift_of_path"])
    return out


def write(result, cfg, outdir, truth=None, extra_lines=(), say=print):
    import os; os.makedirs(outdir, exist_ok=True)
    lines = ["configuration: %s" % cfg, "records: %d, values of each record explained: %d" % (len(result["path"]), result["n"]),
             "turns: %d, of which the first %d with the potential divided ; ln p at the last: %.2f ; for each value: %.4f" % (len(result["evidence"]), result["first_turns"], result["evidence"][-1], result["evidence"][-1] / (len(result["path"]) * result["n"])),
             "background: variance %.4e (standard deviation %.4f)" % (result["v"], np.sqrt(result["v"])),
             "step: D = %s ; drift = %s  (s_y and s_x in pixels, the turn in degrees)" % (np.round(result["D"], 4), np.round(result["drift"], 4)),
             "path from the first record to the last: %s ; widths of the posteriors, mean: %s" % (np.round(result["path"][-1] - result["path"][0], 3), np.round(result["width"].mean(0), 3))]
    if truth is not None:
        m = measures(result, truth)
        lines += ["--- the four measures, against the truth of the controlled stream ---",
                  "1. path: rms error %s (pixels, pixels, degrees) ; worst %s ; common offset removed %s" % (np.round(m["path_rms"], 4), np.round(m["path_worst"], 3), np.round(m["path_gauge"], 3)),
                  "2. held record: rms error %.4f against a contrast of the scene of %.4f (ratio %.3f), on the %.0f%% of the scene that is well seen" % (m["scene_rms"], m["scene_contrast"], m["scene_rms"] / m["scene_contrast"], 100 * m["scene_part_seen"]),
                  "3. evidence: ln p = %.2f ; smallest change in one turn of the plain loop %.3e" % (m["evidence"], m["evidence_smallest_rise"]),
                  "4. closure: background variance %.4e against %.4e true ; D %s against %s of the true path (generated with %s) ; drift %s against %s" % (m["v"][0], m["v"][1], np.round(m["D"][0], 3), np.round(m["D"][1], 3), m["D"][2], np.round(m["drift"][0], 3), np.round(m["drift"][1], 3))]
    lines += list(extra_lines)
    open(os.path.join(outdir, "results.txt"), "w").write("\n".join(lines) + "\n")
    np.savez_compressed(os.path.join(outdir, "result.npz"), path=result["path"], width=result["width"], scene=result["scene"], cover=result["cover"], evidence=result["evidence"],
                        v=result["v"], D=result["D"], drift=result["drift"], **({"true_path": truth["path"], "true_scene": truth["scene"]} if truth is not None else {}))
    figure(result, truth, os.path.join(outdir, "figure.png"))
    for l in lines[1:]: say(l)


def figure(result, truth, filename):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    ink, found_colour = "#222222", "#1b6fb5"; names = ["shift $s_y$ (pixels)", "shift $s_x$ (pixels)", "turn (degrees)"]
    fig = plt.figure(figsize=(11, 6.2)); gs = fig.add_gridspec(3, 4, width_ratios=[1.25, 1.25, 1.5, 1.2], hspace=0.45, wspace=0.35)
    show = lambda ax, im, title: (ax.imshow(np.clip(im, 0, 1) if im.shape[-1] == 3 else np.clip(im[..., 0], 0, 1), cmap="gray"), ax.set_title(title, fontsize=9, color=ink), ax.axis("off"))
    if truth is not None: show(fig.add_subplot(gs[:, 0]), truth["scene"], "the scene (true)")
    found = np.where((result["cover"] > 1e-3)[:, :, None], result["scene"], 1.0)                            # white where no record reaches
    show(fig.add_subplot(gs[:, 1]), found, "the held record found")
    t = np.arange(1, len(result["path"]) + 1)
    for k in range(3):
        ax = fig.add_subplot(gs[k, 2])
        if truth is not None: ax.plot(t, truth["path"][:, k], color=ink, lw=1.2, label="true")
        ax.errorbar(t, result["path"][:, k], yerr=result["width"][:, k], fmt="o", ms=3, lw=0.8, color=found_colour, label="found (posterior)")
        ax.set_ylabel(names[k], fontsize=8, color=ink); ax.tick_params(labelsize=7); ax.grid(alpha=0.25, lw=0.5)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        if k == 0: ax.legend(fontsize=7, frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0, 1.35))
        if k == 2: ax.set_xlabel("record", fontsize=8, color=ink)
    ax = fig.add_subplot(gs[:, 3]); ev = result["evidence"]
    k0 = result["first_turns"]; x = np.arange(1, len(ev) + 1)
    ax.plot(x, ev, "-", lw=1, color=found_colour); ax.plot(x[:k0], ev[:k0], "o", ms=4, mfc="white", color=found_colour, label="first turns (potential divided)")
    ax.plot(x[k0:], ev[k0:], "o", ms=4, color=found_colour, label="plain loop"); ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.set_xlabel("turn", fontsize=8, color=ink); ax.set_ylabel("ln p", fontsize=8, color=ink)
    ax.set_title("the evidence", fontsize=9, color=ink); ax.tick_params(labelsize=7); ax.grid(alpha=0.25, lw=0.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.savefig(filename, dpi=140, bbox_inches="tight"); plt.close(fig)
