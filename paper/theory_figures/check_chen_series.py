"""The description of a path of frames that does not depend on the implementation: the iterated integrals of Chen (1957).

Checks, for generators that do not commute:
 1. the ordered product of the steps of a path equals the sum over the words of (iterated integral) x (product of the generators in the order of the word);
 2. the same integrals give the ordered product in another implementation of the same generators (the adjoint one): an implementation is a linear function of them;
 3. the series of a path followed by another is the product of the two series (Chen, Theorem 2.1);
 4. the integrals do not depend on the pace at which the path is run;
 5. the logarithm of the ordered product is a Lie element (Chen, Theorem 4.2): its coordinates on the generators are the sums of the steps to the first order,
    and the areas times the structure constants to the second.
Paths: (a) the frames found on the video of Fig. 2 (two shifts in pixels and a rotation, 36 records; fig_data_video_rot21.npz); (b) a path of three rotations, of larger size.
Convention of Chen: theta = 1 + sum_p sum_w S_w X_w1...X_wp with the earliest letter on the left, d theta/dt = theta sum_k (ds_k/dt) X_k.
"""
import numpy as np
from scipy.linalg import expm, logm
rng = np.random.default_rng(0); out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def seg(dx, p):                                   # series of a straight step: exp(sum_k dx_k X_k), levels 0..p
    S = [np.array(1.0)]
    for n in range(1, p + 1): S.append(np.multiply.outer(S[-1], dx) / n)
    return S
def mul(A, B, p):                                 # product of two series, cut at level p
    return [sum(np.multiply.outer(A[i], B[n - i]) for i in range(n + 1)) for n in range(p + 1)]
def series(path, p):
    S = seg(np.zeros(path.shape[1]), p)
    for dx in np.diff(path, axis=0): S = mul(S, seg(dx, p), p)
    return S
def evaluate(S, Q, upto):                         # sum over the words of S_w Q_w1 ... Q_wp
    def f(T):
        return T * np.eye(Q[0].shape[0]) if T.ndim == 0 else sum(Q[i] @ f(T[i]) for i in range(len(Q)))
    return sum(f(S[n]) for n in range(upto + 1))
def ordered(path, Q):
    g = np.eye(Q[0].shape[0])
    for dx in np.diff(path, axis=0): g = g @ expm(sum(d * q for d, q in zip(dx, Q)))
    return g
def structure(Q):                                 # [Q_l, Q_m] = f[k,l,m] Q_k
    B = np.array([q.ravel() for q in Q]).T; d = len(Q); f = np.zeros((d, d, d))
    for l in range(d):
        for m in range(d): f[:, l, m] = np.linalg.lstsq(B, (Q[l] @ Q[m] - Q[m] @ Q[l]).ravel(), rcond=None)[0]
    return f, B
def adjoint(f): return [f[:, l, :].copy() for l in range(f.shape[1])]     # (ad_l)_{k m} = f[k,l,m]

def run(name, path, Q, pmax):
    P("\n" + name); d = len(Q); f, B = structure(Q); A = adjoint(f)
    S = series(path, pmax); g = ordered(path, Q); gA = ordered(path, A)
    P("  1. |ordered product - sum over the words up to level p| / |ordered product - 1|, p = 1..%d:" % pmax,
      " ".join("%.1e" % (np.linalg.norm(g - evaluate(S, Q, p)) / np.linalg.norm(g - np.eye(len(g)))) for p in range(1, pmax + 1)))
    P("  2. the same integrals in the adjoint implementation, p = %d: %.1e" % (pmax, np.linalg.norm(gA - evaluate(S, A, pmax)) / np.linalg.norm(gA - np.eye(len(gA)))))
    h = len(path) // 2; S1, S2 = series(path[:h + 1], pmax), series(path[h:], pmax); S12 = mul(S1, S2, pmax)
    P("  3. series of the two halves multiplied against the series of the whole, largest difference over all words: %.1e" % max(np.abs(a - b).max() for a, b in zip(S12, S)))
    fine = np.concatenate([path[i] + np.outer(np.sort(np.r_[0, rng.uniform(0, 1, rng.integers(1, 5))]), path[i + 1] - path[i]) for i in range(len(path) - 1)] + [path[-1:]])
    Sf = series(fine, pmax)
    P("  4. the same path run at another pace (%d points in the place of %d): largest difference %.1e" % (len(fine), len(path), max(np.abs(a - b).max() for a, b in zip(Sf, S))))
    c = np.linalg.lstsq(B, np.real(logm(g)).ravel(), rcond=None); c1 = S[1]; area = 0.5 * (S[2] - S[2].T); c2 = c1 + 0.5 * np.einsum("klm,lm->k", f, area) * 1.0
    res = np.linalg.norm(B @ c[0] - np.real(logm(g)).ravel())
    P("  5. logarithm of the ordered product: off the span of the generators by %.1e; coordinates" % res, np.round(c[0], 5))
    P("     first order (sums of the steps)", np.round(c1, 5), " error %.1e" % np.linalg.norm(c[0] - c1))
    P("     with the areas and the commutators", np.round(c2, 5), " error %.1e" % np.linalg.norm(c[0] - c2))
    return S

# (a) the video: two shifts and a rotation, in homogeneous coordinates of the plane
E = lambda i, j: np.eye(3)[:, [i]] @ np.eye(3)[[j], :]
Qv = [E(0, 2), E(1, 2), E(1, 0) - E(0, 1)]
fr = np.load("fig_data_video_rot21.npz")["mean_fr"].astype(float); fr[:, 2] *= np.pi / 180
S = run("(a) the frames of the video: shift along the height and along the width (pixels), rotation (radians); 36 records", fr, Qv, 7)
P("     level 1 (the frame of the last record):", np.round(S[1], 4), "  that is %.1f, %.1f pixels and %.1f degrees" % (S[1][0], S[1][1], S[1][2] * 180 / np.pi))
P("     level 2, the areas (S_kl - S_lk)/2: height-width %.2f pixels^2, height-rotation %.3f, width-rotation %.3f pixel radians" % (0.5 * (S[2][0, 1] - S[2][1, 0]), 0.5 * (S[2][0, 2] - S[2][2, 0]), 0.5 * (S[2][1, 2] - S[2][2, 1])))
# (b) three rotations, a larger path
L = [E(2, 1) - E(1, 2), E(0, 2) - E(2, 0), E(1, 0) - E(0, 1)]
t = np.linspace(0, 1, 41)[:, None]; pb = np.hstack([0.9 * np.sin(2.1 * t), 0.7 * t ** 2, 0.8 * (1 - np.cos(1.7 * t))])
run("(b) three rotations: s(t) = (0.9 sin 2.1t, 0.7 t^2, 0.8 (1 - cos 1.7t)), 0 <= t <= 1, 41 points", pb, L, 8)
open("check_chen_series_results.txt", "w").write("\n".join(out) + "\n")
