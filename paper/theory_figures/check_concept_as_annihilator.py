"""
check_concept_as_annihilator.py -- a concept learned as the combination of known operators that the data obey (first look, for the draft subsection "Learning a concept").

The data are n consecutive values of F(y) = a cos(om y) + b sin(om y) on a step h = 1, om = 0.7, a = 0.64, b = 0.77, with an error of standard deviation 0.05 (a tenth of that in a second run).
The known concept is the shift by one step, S F(y) = F(y + h) = e^{h p} F(y). The new concept is sought as a combination of 1, S and S^2, theta_0 F(y - h) + theta_1 F(y) + theta_2 F(y + h) = 0
on every triple of consecutive values: theta is the direction least present in the triples, the singular vector of least singular value of the matrix whose rows are the triples.
For the sine the answer is theta proportional to (1, -2 cos(om h), 1), the operator S^2 - 2 cos(om h) S + 1, which is p^2 + om^2 written with the shift (Eq. 7 of the main text).
Measured, median of 200 draws: om recovered from -theta_1 / (theta_0 + theta_2) = cos(om h), and the ratio theta_0 / theta_2 (1 for the true concept), for n = 5, 8, 16, 64.
Usage: python3 check_concept_as_annihilator.py
"""
import numpy as np
om, a, b = 0.7, 0.64, 0.77; out = []
for noise in (0.05, 0.005):
    for n in (5, 8, 16, 64):
        oms = []; ratios = []
        for draw in range(200):
            rng = np.random.default_rng(1000 * n + draw); y = np.arange(n) + 10 * rng.random(); F = a * np.cos(om * y) + b * np.sin(om * y) + noise * rng.standard_normal(n)
            T = np.stack([F[:-2], F[1:-1], F[2:]], 1); th = np.linalg.svd(T)[2][-1]                     # the direction least present in the triples
            c = np.clip(-th[1] / (th[0] + th[2]), -1, 1); oms.append(np.arccos(c)); ratios.append(th[0] / th[2])
        out.append(f"error {noise}: n = {n:2d} values: om found {np.median(oms):.3f} (true {om}), spread over the draws {np.std(oms):.3f}; theta_0/theta_2 = {np.median(ratios):.3f}")
open("check_concept_as_annihilator_results.txt", "w").write("\n".join(out)); print("\n".join(out))
