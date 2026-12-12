"""A controlled stream: a scene in colour, held, seen by a window that shifts and turns along a known path, with a Gaussian background.
Every quantity of Section 3.5 then has its true value: the path of the frame, the held record, the background, the step.
The path starts at the frame zero, so that the first record fixes the frame of the scene as the game does."""
import numpy as np
from concepts import turn


def coarsen(picture, c):
    """Average over blocks of c x c pixels."""
    h, w = (picture.shape[0] // c) * c, (picture.shape[1] // c) * c
    return picture[:h, :w].reshape(h // c, c, w // c, c, -1).mean((1, 3))


def default_scene():
    from sklearn.datasets import load_sample_image
    return load_sample_image("china.jpg").astype(float) / 255.0


def make_stream(cfg, T=36, D_true=(1.0, 1.0, 2.0), noise=0.02, path_range=(6, 9.0), seed=0, scene=None, on_grid=True):
    """Returns the records (T, h, w, 3) and the truth: the path (T, 3) in pixels, pixels and degrees; the scene on the canvas of
    the game; the variance of the background; the step that generated the path and the one the path actually has."""
    rng = np.random.default_rng(seed); h, w = cfg.record; R = cfg.max_shift
    import concepts; concepts.INTERPOLATION = cfg.interpolation
    S = coarsen(default_scene() if scene is None else scene, cfg.coarse)
    margin = int(0.11 * max(h, w)) + 2                                                                    # room for the corners of a turned window
    cy, cx = S.shape[0] // 2, S.shape[1] // 2
    assert cy - h // 2 - R - margin >= 0 and cx - w // 2 - R - margin >= 0, "the scene is too small for this record and this frame"
    path = np.zeros((T, 3))
    for t in range(1, T):                                                                                 # a walk, kept inside path_range
        step = rng.normal(0, np.sqrt(2 * np.array(D_true, dtype=float)))
        if on_grid: step[:2] = np.round(step[:2]); step[2] = np.round(step[2] / cfg.angle_step) * cfg.angle_step
        new = path[t - 1] + step; lim = np.array([path_range[0], path_range[0], path_range[1]])
        path[t] = np.where(np.abs(new) <= lim, new, path[t - 1] - step)
    records = np.empty((T, h, w, 3))
    for t in range(T):
        y, x = cy + int(round(path[t, 0])), cx + int(round(path[t, 1]))
        patch = S[y - h // 2 - margin: y - h // 2 + h + margin, x - w // 2 - margin: x - w // 2 + w + margin]
        records[t] = turn(patch, path[t, 2])[margin: margin + h, margin: margin + w]                        # exp(s_k Q^k) zbar
    records += rng.normal(0, noise, records.shape)                                                        # + e
    canvas = S[cy - h // 2 - R: cy - h // 2 + h + R, cx - w // 2 - R: cx - w // 2 + w + R]
    steps = np.diff(path, axis=0)
    truth = dict(path=path, scene=canvas, v=noise ** 2, D_generating=np.array(D_true), D_of_path=steps.var(0) / 2, drift_of_path=steps.mean(0))
    return records, truth
