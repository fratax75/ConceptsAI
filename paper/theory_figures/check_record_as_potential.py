"""
check_record_as_potential.py -- the bulk knowledge alone, with the record as its potential: invariants and frames without a footprint (Section 3.5; exact operator, 2026-12-01).

The operator of one sample is S_z = e^{g z / 2} e^{D p^2} e^{g z / 2} on a ring of M = 200 pixels: the Gaussian step of the frame (variance 2 D) and the record itself as the logarithm of the
probability of each frame, for a structure taken as a point (g = c / sigma^2). Its eigenvalues do not change when the record is shifted, and its leading eigenfunctions sit on the structures.
Records: one or two Gaussian bumps of width 4, positive, of energy E (units of the variance of the background), at random positions, plus a white background of unit variance; 1000 records.
  (1) one bump, E = 50, (D, g) = (2, 0.1): the rms error of the position from the centre of psi_0^2, against a filter matched to the TRUE bump (on whole pixels) and against the centre of z^2.
  (2) two bumps, E = 100 and 50, at independent positions on the two halves of the ring, (D, g) = (5, 0.1): how often the two leading eigenfunctions sit one on each bump (within 10
      pixels), the rms error of their centres in those records, and the spread of the two values of lambda.
  (3) one bump, E = 50, with g = 1 at the same ratio D/g = 20: a record taken to say much.
Usage: python3 check_record_as_potential.py
"""
import numpy as np
M = 200; pix = np.arange(M); k = 2 * np.pi * np.fft.fftfreq(M); Fm = np.fft.fft(np.eye(M), axis=0); out = []
def bump(c0, E):
    d = (pix - c0 + M / 2) % M - M / 2; w = np.exp(-0.5 * d ** 2 / 16.0); return w * np.sqrt(E) / np.linalg.norm(w)
def S_of(z, D, g):
    K = np.real(np.fft.ifft(np.exp(-D * k[:, None] ** 2) * Fm, axis=0)); A = np.exp(g * z / 2); S = A[:, None] * K * A[None, :]; return (S + S.T) / 2
centre = lambda dens: (np.angle((dens * np.exp(2j * np.pi * pix / M)).sum()) * M / (2 * np.pi)) % M
circ = lambda x: (x + M / 2) % M - M / 2
rng = np.random.default_rng(3); rms = lambda x: np.sqrt(np.mean(np.square(x)))
for D, g, tag in ((2.0, 0.1, "(1)"), (20.0, 1.0, "(3)")):
    e_op = []; e_mf = []; e_z2 = []
    for t in range(1000):
        c0 = rng.uniform(0, M); z = bump(c0, 50.0) + rng.standard_normal(M); v, w = np.linalg.eigh(S_of(z, D, g)); e_op.append(circ(centre(w[:, -1] ** 2) - c0))
        cc = np.array([np.roll(bump(0.0, 50.0), j) @ z for j in range(M)]); e_mf.append(circ(np.argmax(cc) - c0)); e_z2.append(circ(centre(z ** 2) - c0))
    out.append(f"{tag} one bump, D = {D:g}, g = {g:g}: rms error of the position (pixels): centre of psi_0^2 {rms(e_op):.2f}; matched filter with the true bump {rms(e_mf):.2f}; centre of z^2 {rms(e_z2):.1f}; "
               f"share of records with an error above 5 pixels {np.mean(np.abs(e_op) > 5):.3f}")
    print(out[-1], flush=True)
D, g = 5.0, 0.1; l0 = []; l1 = []; e0 = []; e1 = []
for t in range(1000):
    c1 = rng.uniform(20, 80); c2 = rng.uniform(120, 180); z = bump(c1, 100.0) + bump(c2, 50.0) + rng.standard_normal(M)
    v, w = np.linalg.eigh(S_of(z, D, g)); l0.append(np.log(v[-1])); l1.append(np.log(v[-2])); e0.append(circ(centre(w[:, -1] ** 2) - c1)); e1.append(circ(centre(w[:, -2] ** 2) - c2))
e0, e1, l0, l1 = map(np.array, (e0, e1, l0, l1)); in0 = np.abs(e0) < 10; in1 = np.abs(e1) < 10
out.append(f"(2) two bumps (E = 100, 50), D = {D:g}, g = {g:g}: lambda = {l0.mean():.3f} and {l1.mean():.3f}, spreads {l0.std():.3f} and {l1.std():.3f}; the leading eigenfunction is on the stronger bump in "
           f"{in0.mean():.3f} of the records and the second on the weaker in {in1.mean():.3f}; in those, rms error of the two positions {rms(e0[in0]):.2f} and {rms(e1[in1]):.2f} pixels")
print(out[-1]); open("check_record_as_potential_results.txt", "w").write("\n".join(out))
