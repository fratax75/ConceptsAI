"""
check_equivariance.py -- what the reading of a record does when the record is transformed (for the discussion at the end of Section 4).

One component on the ring (concepts_game.py), footprint of energy 100, every record holding the component, the frame a shift, Q = -3 D, the footprint and the generator taken as known.
The response is a rotation, R = [[0, -om], [om, 0]] with om = 1.2, c = (0.64, 0.77); the answer is kept as the vector of its two channels, Y = sum_g post_g exp(s_g R) c.
Each of 2000 records z is transformed by a further frame, z' = exp(d Q) z with d = 0.5, and both are read. Measured over the records:
  the frame read (the mean of the posterior over s):          s' - s          should be d            (the reading of the frame is equivariant)
  the context read (averaged over the posterior):              x' against x    should be the same     (the reading of the context is invariant)
  the answer:                                                  Y' against exp(d R) Y   should agree   (the answer is equivariant, with the generator R of the response)
  (With R = 0 the response of this version of the code, which follows the frame alone, is a constant: the invariant output is the context read.)
The prior on the frame, of unit variance, is the one thing that is not symmetric under the transformation, and it sets the size of the departures.
Usage: python3 check_equivariance.py
"""
import numpy as np, concepts_game as cg
M = 96; pix = np.arange(M); w = np.exp(-0.5 * (pix - M / 2) ** 2 / 16.0)[:, None]; w *= np.sqrt(100.0) / np.linalg.norm(w)
Q = [cg.transport(M, 3.0)]; grid = cg.grid_1d(4.0, 65); bank = cg.frame_bank(Q, grid); d = 0.5; om = 1.2; c = np.array([0.64, 0.77]); R = lambda o: [np.array([[0.0, -o], [o, 0.0]])]
data = cg.simulate(2000, w, Q, context="present", seed=5); Z = data["Z"]; Zt = Z @ cg.frame(Q, [d]).T                      # each record carried by a further frame d
out = []
def read(Zs, o):
    post, xhat, _, _ = cg.e_step(Zs, w, bank, grid); s_read = post @ grid[:, 0]; x_read = (post * xhat[:, :, 0]).sum(1)
    Y = post @ np.stack([cg.frame(R(o), s) @ c for s in grid])                                                              # the answer on both channels
    return s_read, x_read, Y
s0, x0, Y0 = read(Z, om); s1, x1, Y1 = read(Zt, om); Yrot = Y0 @ cg.frame(R(om), [d]).T
out.append(f"frame read: s' - s = {np.mean(s1 - s0):.3f} +- {np.std(s1 - s0):.3f} (the transformation is d = {d})")
out.append(f"context read: relative difference |x' - x| / |x| = {np.linalg.norm(x1 - x0) / np.linalg.norm(x0):.4f}")
out.append(f"answer, R a rotation: |Y' - exp(dR) Y| / |Y| = {np.linalg.norm(Y1 - Yrot) / np.linalg.norm(Y0):.4f}   (without the rotation, |Y' - Y| / |Y| = {np.linalg.norm(Y1 - Y0) / np.linalg.norm(Y0):.4f})")
open("check_equivariance_results.txt", "w").write("\n".join(out)); print("\n".join(out))
