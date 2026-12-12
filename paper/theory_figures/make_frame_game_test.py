"""
The pretext games with a frame for each sample (Section 5, working draft): what is found when the samples are transformed.

Records on a ring of M = 200 pixels; a context of N = 3 components, each imprinting a Gaussian bump of width 4 pixels at its own place (pixels 40, 100, 160), footprint energy 2 against a white
background of unit variance. The frame of a sample is a cyclic shift s(t) of the whole pattern: z(t) = T_s(t) w x(t) + e(t).
Cases: fixed (s = 0); jitter (s uniform in [-2, 2] pixels, independent per sample); jitter6 (in [-6, 6]); large (s uniform over the ring); drift (for the next-step game:
s(t+1) = 0.98 s(t) + 0.8 n(t), rounded, a frame that wanders slowly about 4 pixels around its centre). Context: Gaussian, unit variance; for the next-step game x_a(t+1) = 0.95 x_a(t) + u_a(t).
Masked game: the cross-covariance of the two interleaved halves of the ring (even and odd pixels), its singular values above the largest of the same with no context (noise edge),
B = 4000 samples. Next-step game: the predictor C(t+1,t) C(t,t)^-1 from T = 4000 steps, its eigenvalues above the edge of the same with no context.
Measured: the number found (the effective rank); the part of the footprints in the subspace found (1 if contained); the part of the subspace found that lies in the span of the footprints
and of their first and second derivatives along the ring, the tangent of the orbit of the shifts.
Usage: python3 make_frame_game_test.py
"""
import numpy as np
M, N = 200, 3; pix = np.arange(M); centres = [40, 100, 160]; width = 4.0; energy = 2.0
def bump(c, order=0):
    d = (pix - c + M / 2) % M - M / 2; g = np.exp(-0.5 * d ** 2 / width ** 2)
    if order == 1: g = -d / width ** 2 * g
    if order == 2: g = (d ** 2 / width ** 4 - 1 / width ** 2) * np.exp(-0.5 * d ** 2 / width ** 2)
    return g
W = np.stack([bump(c) for c in centres], 1); W = W / np.linalg.norm(W, axis=0) * np.sqrt(energy)
Qw = np.linalg.qr(W)[0]
Tang = np.linalg.qr(np.stack([bump(c, o) for c in centres for o in (0, 1, 2)], 1))[0]
def shift(v, s): return np.roll(v, int(s))
def records(T, case, rng, ar=None):
    x = np.zeros((T + 1, N)); x[0] = rng.standard_normal(N)
    for t in range(T): x[t + 1] = (0.95 * x[t] + np.sqrt(1 - 0.95 ** 2) * rng.standard_normal(N)) if ar else rng.standard_normal(N)
    if case == "fixed": s = np.zeros(T + 1)
    elif case == "jitter": s = rng.integers(-2, 3, T + 1)
    elif case == "jitter6": s = rng.integers(-6, 7, T + 1)
    elif case == "large": s = rng.integers(0, M, T + 1)
    else:
        s = np.zeros(T + 1)
        for t in range(T): s[t + 1] = 0.98 * s[t] + 0.8 * rng.standard_normal()          # a frame that wanders slowly, about 4 pixels around its centre
        s = np.round(s)
    Z = np.stack([shift(W @ x[t], s[t]) for t in range(T + 1)]) + rng.standard_normal((T + 1, M))
    return Z - Z.mean(0)
def basis(A, tol=1e-8):
    u, sv, _ = np.linalg.svd(A, full_matrices=False); return u[:, sv > tol * sv.max()] if sv.size and sv.max() > 0 else u[:, :0]
def analyse(U, k, Qw, Tang):
    if k == 0: return 0.0, 0.0
    Q = basis(U[:, :k]); k = Q.shape[1]
    part_w = np.linalg.norm(Q.T @ Qw) ** 2 / Qw.shape[1]                                   # fraction of the footprints inside the subspace found
    part_tan = np.linalg.norm(Tang.T @ Q) ** 2 / k                                 # fraction of the subspace found inside the tangent of the orbit
    return part_w, part_tan
rng = np.random.default_rng(7); B = 4000
Zn = rng.standard_normal((B, M)); Zn -= Zn.mean(0); edge_m = np.linalg.svd(Zn[:, ::2].T @ Zn[:, 1::2] / B, compute_uv=False).max()
Zn = rng.standard_normal((B + 1, M)); Zn -= Zn.mean(0); edge_n = np.abs(np.linalg.eigvals((Zn[1:].T @ Zn[:-1] / B) @ np.linalg.inv(Zn[:-1].T @ Zn[:-1] / B))).max()
print(f"noise edges: masked {edge_m:.3f}, next-step {edge_n:.3f}")
Qw_e = basis(W[::2]); Tang_e = basis(np.stack([bump(c, o)[::2] for c in centres for o in (0, 1, 2)], 1))
for case in ("fixed", "jitter", "jitter6", "large"):
    Z = records(B, case, rng); C = Z[:, ::2].T @ Z[:, 1::2] / B
    U, sv, Vt = np.linalg.svd(C); k = int(np.sum(sv > 1.1 * edge_m))
    pw, pt = analyse(U, min(k, 40), Qw_e, Tang_e)                                  # directions on the even pixels, against the footprints there
    print(f"masked game, {case:6s}: found {k:3d} (N = {N}); leading singular values {np.round(sv[:8], 3)}; footprints inside {pw:.2f}; found inside the tangent of the orbit {pt:.2f}", flush=True)
for case in ("fixed", "jitter6", "drift"):
    Z = records(B, case, rng, ar=True); P = (Z[1:].T @ Z[:-1] / B) @ np.linalg.inv(Z[:-1].T @ Z[:-1] / B)
    ev, V = np.linalg.eig(P); o = np.argsort(-np.abs(ev)); ev = ev[o]; V = V[:, o]; k = int(np.sum(np.abs(ev) > 1.1 * edge_n))
    Vr = basis(np.c_[V[:, :k].real, V[:, :k].imag]) if k else np.zeros((M, 0)); pw, pt = analyse(Vr, Vr.shape[1], Qw, Tang)
    print(f"next-step game, {case:6s}: found {k:3d}; leading |eig| {np.round(np.abs(ev[:8]), 3)}; footprints inside {pw:.2f}; found inside the tangent of the orbit {pt:.2f}", flush=True)
