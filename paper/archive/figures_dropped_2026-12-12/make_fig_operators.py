"""Figure for Part II: an exactly reversible rotation as three shears (Fourier shifts), against bilinear resampling."""
import os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "global_test"))
import jax.numpy as jnp
from unitary_ops import _shear_x, _shear_y, rigid, bilinear_rigid
plt.rcParams.update({"font.family": "serif", "font.size": 8.5, "axes.titlesize": 8.8})
L = 17; c = (L - 1) / 2; th = np.deg2rad(30.0)
yy, xx = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
blob = lambda p, w=1.3: np.exp(-((xx - c - p[0]) ** 2 + (yy - c - p[1]) ** 2) / (2 * w ** 2))
P = [np.array([3.5, 1.0]), np.array([-2.0, 3.0]), np.array([0.5, -3.5])]
img = sum(blob(p) * a for p, a in zip(P, [1.0, -0.8, 0.6]))
R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
target = sum(blob(R @ p) * a for p, a in zip(P, [1.0, -0.8, 0.6]))
a_, b_ = -np.tan(th / 2), np.sin(th)
s1 = np.asarray(_shear_x(jnp.asarray(img), a_)); s2 = np.asarray(_shear_y(jnp.asarray(s1), b_)); s3 = np.asarray(_shear_x(jnp.asarray(s2), a_))
bil = np.asarray(bilinear_rigid(jnp.asarray(img), th, 0.0, 0.0))
fig, ax = plt.subplots(2, 4, figsize=(11, 5.4))
vm = 1.0
for a, im, t in [(ax[0, 0], img, "(a) footprints"), (ax[0, 1], s1, "(b) shear along $x$ by $-\\tan(\\theta/2)$"),
                 (ax[0, 2], s2, "(c) shear along $y$ by $\\sin\\theta$"), (ax[0, 3], s3, "(d) shear along $x$ again:\nrotation by $\\theta=30^\\circ$")]:
    a.imshow(im, cmap="RdBu_r", vmin=-vm, vmax=vm, origin="lower"); a.set_title(t); a.set_xticks([]); a.set_yticks([])
e_rev, e_bil = s3 - target, bil - target
em = np.abs(e_bil).max()
for a, im, t in [(ax[1, 0], target, "(e) footprints rotated exactly"),
                 (ax[1, 1], e_rev, f"(f) error, three shears\nrelative {np.linalg.norm(e_rev) / np.linalg.norm(target):.4f}"),
                 (ax[1, 2], e_bil, f"(g) error, bilinear resampling\nrelative {np.linalg.norm(e_bil) / np.linalg.norm(target):.3f}")]:
    a.imshow(im, cmap="RdBu_r", vmin=-(vm if a is ax[1, 0] else em), vmax=(vm if a is ax[1, 0] else em), origin="lower")
    a.set_title(t); a.set_xticks([]); a.set_yticks([])
# singular values of the two operators
E = jnp.eye(L * L).reshape(L * L, L, L)
Wr = np.asarray(rigid(E, th, 0.3, -0.2)).reshape(L * L, -1).T; Wb = np.asarray(bilinear_rigid(E, th, 0.3, -0.2)).reshape(L * L, -1).T
a = ax[1, 3]
a.plot(np.sort(np.linalg.svd(Wr, compute_uv=False))[::-1], color="#1f5fa8", lw=1.6, label="three shears + Fourier shift")
a.plot(np.sort(np.linalg.svd(Wb, compute_uv=False))[::-1], color="#c0392b", lw=1.6, label="bilinear resampling")
a.set(xlabel="index", ylabel="singular value of $W$", title="(h) singular values of the operator\n($30^\\circ$, shift (0.3, $-$0.2) px)", ylim=(-0.05, 1.25))
a.legend(frameon=False, fontsize=7, loc="lower left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_operators.pdf"))
