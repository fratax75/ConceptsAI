"""
Weak, spread-out signals: locating a component whose footprint is wide and faint (Section 5 of the main text).

A 16 x 16 grid (M = 256 records), white Gaussian background of unit variance, B = 5000 samples. Component A has a wide footprint (Gaussian of width 4 grid units,
reaching most of the grid) with amplitude a, varied; component B has a compact footprint (width 1.5) of amplitude 1. The response depends on both:
    F = x_A^2 - 1 + x_B   (component A enters evenly).
For each amplitude:
  record by record: the significance of the mutual information of each record with the response (bins of equal probability, 20 permutations), the threshold
      from the permuted data, and the number of records of footprint A (where it exceeds half its peak) in the mask;
  pooled: the eigenvalues of the covariance of the records, whitened by the background (here of unit variance), against the edge of the Marchenko-Pastur
      band, (1 + sqrt(M/B))^2; for each eigenvector above the edge, the projection of the records on it, the significance of its mutual information with the
      response (the same test), and its correlation with component A.
  pooled by the response: the covariance of the whitened records weighted by the response, Q = <F u u^T> with u = C^(-1/2) z and F centred (principal Hessian
      directions), so that the strong components do not dominate its noise; for a response even
      in A it is a^2 <F x_A^2> w_A w_A^T plus noise, and its largest eigenvalue is tested against the largest eigenvalues of Q with the response permuted (20 times);
      the projection of the records on its leading eigenvector is then tested like a record, and compared with component A.
Footprint A is measured on its records that footprint B does not reach (w_A > 0.5 and w_B < 0.01).
Predicted: the correlation of record i with component A, rho_i = a w_i / sqrt(a^2 w_i^2 + 1), and the signal-to-noise ratio of A over all records,
lambda_A = a^2 sum_i w_i^2, which is detectable by the eigenvalues when lambda_A > sqrt(M/B).
"""
import numpy as np
rng = np.random.default_rng(4)
n, B, nb, R = 16, 5000, 12, 20; M = n * n
yy, xx = np.mgrid[0:n, 0:n]; P = np.stack([xx.ravel(), yy.ravel()], 1).astype(float)
wA = np.exp(-((P - [7.5, 7.5]) ** 2).sum(1) / (2 * 4.0 ** 2)); wB = np.exp(-((P - [3.0, 12.0]) ** 2).sum(1) / (2 * 1.5 ** 2))
regA = (wA > 0.5) & (wB < 0.01)

def binsof(V): return np.minimum((np.argsort(np.argsort(V, 0), 0) * nb) // V.shape[0], nb - 1)
def mi_all(Vb, f):
    fb = binsof(f[:, None])[:, 0]; I = np.zeros(Vb.shape[1])
    for i in range(Vb.shape[1]):
        j = np.bincount(Vb[:, i] * nb + fb, minlength=nb * nb).reshape(nb, nb) / len(f); m = j > 0
        I[i] = np.sum(j[m] * np.log(j[m] * nb * nb))
    return I
def significance(V, f):
    Vb = binsof(V); I = mi_all(Vb, f); perm = np.array([mi_all(Vb, rng.permutation(f)) for _ in range(R)])
    s = (I - perm.mean(0)) / perm.std(0)
    nm = max(np.max((perm[r] - np.delete(perm, r, 0).mean(0)) / np.delete(perm, r, 0).std(0)) for r in range(R))
    return s, nm

edge = (1 + np.sqrt(M / B)) ** 2
print(f"footprint A covers {regA.sum()} records above half its peak; Marchenko-Pastur edge {edge:.3f}, detectability of lambda_A by the eigenvalues: sqrt(M/B) = {np.sqrt(M / B):.3f}")
for a in (0.03, 0.05, 0.08, 0.12, 0.2):
    X = rng.standard_normal((B, 2)); Z = np.outer(X[:, 0], a * wA) + np.outer(X[:, 1], wB) + rng.standard_normal((B, M))
    F = X[:, 0] ** 2 - 1 + X[:, 1]
    lamA = a ** 2 * np.sum(wA ** 2); rho_max = a / np.sqrt(a ** 2 + 1)
    s, kM = significance(Z, F); mask = s > kM
    # pooled: eigenvectors of the covariance above the edge
    Zc = Z - Z.mean(0); ev, V = np.linalg.eigh(Zc.T @ Zc / B); order = np.argsort(ev)[::-1]; ev, V = ev[order], V[:, order]
    above = np.where(ev > edge)[0]
    if len(above):
        Y = Zc @ V[:, above]; sp, kp = significance(Y, F)
        corrA = [abs(np.corrcoef(Y[:, k], X[:, 0])[0, 1]) for k in range(len(above))]
        kbest = int(np.argmax(corrA))
        found = corrA[kbest] > 0.5 and sp[kbest] > kp
        pooled = (f"{len(above)} above the edge ({', '.join(f'{e:.2f}' for e in ev[above])}); best match to A: correlation {corrA[kbest]:.2f}, "
                  f"significance {sp[kbest]:.1f} (threshold {kp:.1f}): A {'found' if found else 'not found'}")
    else:
        pooled = "no eigenvalue above the edge"
    Fc = F - F.mean()
    ew, Ew = np.linalg.eigh(Zc.T @ Zc / B); Wh = Ew @ np.diag(ew ** -0.5) @ Ew.T; Uw = Zc @ Wh               # whitened records
    Q = (Uw * Fc[:, None]).T @ Uw / B; eq, U = np.linalg.eigh(Q); top = np.argmax(np.abs(eq))
    nullq = [np.max(np.abs(np.linalg.eigvalsh((Uw * rng.permutation(Fc)[:, None]).T @ Uw / B))) for _ in range(R)]
    yq = Uw @ U[:, top]; sq, kq = significance(yq[:, None], F); cq = abs(np.corrcoef(yq, X[:, 0])[0, 1])
    byresp = (f"largest |eigenvalue| {abs(eq[top]):.3f} against at most {max(nullq):.3f} permuted; projection: correlation with A {cq:.2f}, significance {sq[0]:.1f} "
              f"(threshold {kq:.1f}): A {'found' if (abs(eq[top]) > max(nullq) and cq > 0.5 and sq[0] > kq) else 'not found'}")
    print(f"a = {a:.2f}: rho_i at most {rho_max:.3f}, lambda_A = {lamA:.2f};  record by record: largest significance on footprint A {s[regA].max():5.1f}, "
          f"threshold {kM:.1f}, {np.sum(mask & regA)} of its {regA.sum()} records in the mask")
    print(f"           pooled by the covariance: {pooled}")
    print(f"           pooled by the response:   {byresp}")
