"""
check_context_as_frames.py -- is what is left after the known concepts the frame of the concepts not yet known? Equation check section 19, 2026-12-04.

The real video (realshort.mp4, 36 records, the central 160 x 224). If a record is z_{t+1} = e^{a_mu R^mu} z_t + background with small amounts a_mu, then to the first order
z_{t+1} - z_t = sum_mu a_mu (R^mu z_t): the change of the record is a sum of GENERATORS ACTING ON THE RECORD, the amounts being the steps of the frames. For an image the
generators are fields of velocity on the plane: R z = -v(x) . grad z. Tried, in this order: the two shifts; the turn about the centre; the dilation about the centre; the two shears;
a gain and an offset of the values (generators that act on the values, not on the plane).
For each set: the part of the change between consecutive records that is left (mean square, relative to the change itself), and the amounts found; the turn so found, summed along
the video, against the turn found by the loop of the first step with the turn among its frame parameters (check_loop_video_rot.py, 0 to 19.5 degrees).
The records are smoothed (Gaussian, 3 pixels) so that a step of a pixel is small; a border of 24 pixels is left out; three passes, the record carried by the amounts found so far.
Usage: python3 check_context_as_frames.py
"""
import numpy as np, imageio.v3 as iio
from scipy.ndimage import gaussian_filter, affine_transform
out = []
def P(s):
    out.append(s); print(s, flush=True)
V = iio.imread("data/realshort.mp4").astype(float).mean(-1) / 255.0; T, H, W = V.shape
h, w = 160, 224; y0, x0 = (H - h) // 2, (W - w) // 2; pad = 40
Zb = np.stack([gaussian_filter(V[t], 3.0) for t in range(T)])[:, y0 - pad:y0 + h + pad, x0 - pad:x0 + w + pad]        # with a margin, for the carrying
hh, ww = Zb.shape[1:]; Y, X = np.meshgrid(np.arange(hh) - (hh - 1) / 2, np.arange(ww) - (ww - 1) / 2, indexing="ij"); m = (np.abs(Y) < h / 2 - 24) & (np.abs(X) < w / 2 - 24)
def tangents(z):
    gy, gx = np.gradient(z)
    return dict(sy=-gy, sx=-gx, turn=-(X * gy - Y * gx), dil=-(X * gx + Y * gy), sh1=-(X * gx - Y * gy), sh2=-(X * gy + Y * gx), gain=z, off=np.ones_like(z))
def carry(z, a):
    """z carried by the amounts a (dict): x -> x + v(x), to the first order in a composed as an affine map"""
    A = np.eye(2) + np.array([[a.get("dil", 0) - a.get("sh1", 0), a.get("turn", 0) + a.get("sh2", 0)], [-a.get("turn", 0) + a.get("sh2", 0), a.get("dil", 0) + a.get("sh1", 0)]])   # rows (y, x)
    b = np.array([a.get("sy", 0), a.get("sx", 0)]); c = np.array([(hh - 1) / 2, (ww - 1) / 2]); Ai = np.linalg.inv(A)
    zc = affine_transform(z, Ai, offset=c - Ai @ (c + b), order=1, mode="nearest")
    return zc * (1 + a.get("gain", 0)) + a.get("off", 0)
sets = (("the two shifts", ["sy", "sx"]), ("and the turn", ["sy", "sx", "turn"]), ("and the dilation", ["sy", "sx", "turn", "dil"]), ("and the two shears", ["sy", "sx", "turn", "dil", "sh1", "sh2"]),
        ("and a gain and an offset of the values", ["sy", "sx", "turn", "dil", "sh1", "sh2", "gain", "off"]))
d = np.load("fig_data_video_rot21.npz"); ang_loop = d["mean_fr"][:, 2]; sh_loop = d["mean_fr"][:, :2]
change = np.mean([((Zb[t + 1] - Zb[t])[m] ** 2).mean() for t in range(T - 1)]); P(f"realshort.mp4, {T} records: mean square change between consecutive records (smoothed) {change:.3e}")
res_all = {}
for name, keys in sets:
    left = []; amounts = []
    for t in range(T - 1):
        a = {k: 0.0 for k in keys}
        for it in range(3):
            zc = carry(Zb[t], a); tg = tangents(zc); B = np.stack([tg[k][m] for k in keys], 1); r = (Zb[t + 1] - zc)[m]
            da, *_ = np.linalg.lstsq(B, r, rcond=None)
            for k, x in zip(keys, da): a[k] += x
        zc = carry(Zb[t], a); left.append(((Zb[t + 1] - zc)[m] ** 2).mean()); amounts.append([a[k] for k in keys])
    amounts = np.array(amounts); res_all[name] = (np.mean(left), amounts, keys)
    P(f"  {name}: left {100 * np.mean(left) / change:.2f}% of the change" + (f"; turn summed along the video {np.degrees(amounts[:, keys.index('turn')].sum()):+.1f} deg" if "turn" in keys else "")
      + (f"; dilation summed {100 * amounts[:, keys.index('dil')].sum():+.2f}%" if "dil" in keys else ""))
am = res_all["and the turn"][1]; th = np.degrees(np.cumsum(am[:, 2])); sgn = np.sign(np.sum(th * ang_loop[1:]))
P(f"  the turn against the loop of the first step (which found 0 to {ang_loop.max():.1f} deg on a grid of 1.5 deg): correlation along the video {np.corrcoef(sgn * th, ang_loop[1:])[0, 1]:.4f}; "
  f"at the last record {sgn * th[-1]:.1f} deg against {ang_loop[-1]:.1f}; root mean square difference {np.sqrt(np.mean((sgn * th - ang_loop[1:]) ** 2)):.2f} deg")
# the footprint: the principal direction of what the shifts leave, against the generator of the turn acting on the record
amS = res_all["the two shifts"][1]; cosines = []; coef = []
for t in range(T - 1):
    zc = carry(Zb[t], dict(sy=amS[t, 0], sx=amS[t, 1])); r = (Zb[t + 1] - zc)[m]; tg = tangents(zc)["turn"][m]
    cosines.append(abs(r @ tg) / np.sqrt((r @ r) * (tg @ tg))); coef.append((r @ tg) / (tg @ tg))
P(f"  what the shifts leave of each change, against the generator of the turn acting on the record: cosine {np.mean(cosines):.3f} on average (largest {np.max(cosines):.3f}); "
  f"its amount along the video against the step of the turn above: correlation {np.corrcoef(coef, am[:, 2])[0, 1]:.4f}")
open("check_context_as_frames_results.txt", "w").write("\n".join(out) + "\n")
