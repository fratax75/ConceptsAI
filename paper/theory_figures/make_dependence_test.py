"""
Locating the context with one test of dependence, then describing it with the hierarchy (Section 5 of the main text).

The setting of make_understanding_test.py: a 16 x 16 grid, three independent standard Gaussian components with separate footprints of width 1.5, white Gaussian
background of standard deviation 0.3, B = 10000 samples. Two responses, each with one component hidden at a high order and one linear component:
    (i)  F = He_3(x1)/sqrt(3!) + x2,     (ii) F = He_5(x1)/sqrt(5!) + x2,
with He_k the Hermite polynomials; component 3 never enters.
Locate: for every record, the mutual information between the standardised record and the response, estimated on 12 x 12 bins of equal probability, and its
significance against 20 permutations of the response (the excess over their mean in units of their spread): a test of dependence at every order at once.
Describe: on the records of the mask (significance above 4), the covariant integrals against the Hermite polynomials of orders 1 to 5, each with the spread of its
walk measured from its kicks; the lowest order at which a footprint is significant is the lowest degree at which its component enters the response.
The threshold from the data: the same permutations are applied to all the records at once; for each permutation the significances of all the records are computed
against the other permutations (leaving that one out), and their largest value is recorded; the threshold is the largest of these maxima.
The same, with the estimate by the Lancaster sum truncated at orders K = L = 5, on the normal scores of the record and of the response.
Printed: the largest significance on each footprint and away from them, for the test of dependence and for each order of the hierarchy on all records, and the threshold.
"""
import numpy as np
from math import factorial
rng = np.random.default_rng(2)
n, N, B, sig, nb = 16, 3, 10000, 0.3, 12
yy, xx = np.mgrid[0:n, 0:n]; P = np.stack([xx.ravel(), yy.ravel()], 1).astype(float)
centres = np.array([[4.0, 4.0], [11.0, 5.0], [7.5, 12.0]])
w = np.exp(-((P[:, None, :] - centres[None]) ** 2).sum(-1) / (2 * 1.5 ** 2))
X = rng.standard_normal((B, N)); Z = X @ w.T + sig * rng.standard_normal((B, n * n)); Zs = (Z - Z.mean(0)) / Z.std(0)
regions = [w[:, a] > 0.5 for a in range(N)]; away = w.max(1) < 1e-3
He = {0: lambda u: np.ones_like(u), 1: lambda u: u}
for k in range(2, 6): He[k] = (lambda k: lambda u: u * He[k - 1](u) - (k - 1) * He[k - 2](u))(k)

def ranks_to_bins(v): return np.minimum((np.argsort(np.argsort(v)) * nb) // len(v), nb - 1)
Zb = np.stack([ranks_to_bins(Zs[:, i]) for i in range(n * n)], 1)
def mutual_info(F):
    fb = ranks_to_bins(F); I = np.zeros(n * n)
    for i in range(n * n):
        joint = np.bincount(Zb[:, i] * nb + fb, minlength=nb * nb).reshape(nb, nb) / len(F)
        pz, pf = joint.sum(1), joint.sum(0); m = joint > 0
        I[i] = np.sum(joint[m] * np.log(joint[m] / np.outer(pz, pf)[m]))
    return I
from scipy.stats import norm
U = norm.ppf((np.argsort(np.argsort(Zs, 0), 0) + 0.5) / B)                                # normal scores of the records
HU = np.stack([He[k](U) / np.sqrt(factorial(k)) for k in range(1, 6)])                  # K = 5 orders, (5, B, M)
def lancaster(F, L=5):
    v = norm.ppf((np.argsort(np.argsort(F)) + 0.5) / len(F))
    HV = np.stack([He[l](v) / np.sqrt(factorial(l)) for l in range(1, L + 1)])          # (L, B)
    rho = np.einsum('kbm,lb->klm', HU, HV) / len(F)
    return 0.5 * np.sum(rho ** 2, (0, 1))

def dependence(F, R=20, est=None):
    est = est or mutual_info
    I = est(F); perm = np.array([est(rng.permutation(F)) for _ in range(R)])
    s = (I - perm.mean(0)) / perm.std(0)
    null_max = []
    for r in range(R):                                              # each permutation tested against the others
        rest = np.delete(perm, r, 0); null_max.append(np.max((perm[r] - rest.mean(0)) / rest.std(0)))
    return s, np.array(null_max)
def hierarchy(k, F):
    K = He[k](Zs) / np.sqrt(factorial(k)) * F[:, None]; return K.sum(0) / (np.sqrt(len(F)) * K.std(0))
def line(name, zsc):
    zsc = np.abs(zsc); return (f"{name:22s} footprint 1 {zsc[regions[0]].max():6.1f}, footprint 2 {zsc[regions[1]].max():6.1f}, "
                               f"footprint 3 {zsc[regions[2]].max():5.1f}, away {zsc[away].max():5.1f}")
for label, F in (("(i)  He_3(x1) + x2", He[3](X[:, 0]) / np.sqrt(6) + X[:, 1]), ("(ii) He_5(x1) + x2", He[5](X[:, 0]) / np.sqrt(120) + X[:, 1])):
    print(label)
    d, null_max = dependence(F); print("   " + line("dependence, all orders", d))
    print(f"   threshold from the permuted data: largest significance over the records, per permutation: median {np.median(null_max):.1f}, largest {null_max.max():.1f}")
    for k in range(1, 6): print("   " + line(f"hierarchy, order {k}", hierarchy(k, F)))
    kM = null_max.max(); mask = d > kM
    print(f"   threshold k_M = {kM:.1f}")
    dl, null_l = dependence(F, est=lancaster)
    print("   " + line("Lancaster, K = L = 5", dl) + f";  threshold {null_l.max():.1f}, mask {np.sum(dl > null_l.max())} records, {np.sum((dl > null_l.max()) & away)} away")
    lowest = {}
    for a in range(N):
        sel = mask & regions[a]
        if sel.any():
            lowest[a + 1] = next((k for k in range(1, 6) if np.abs(hierarchy(k, F))[sel].max() > 4), None)
    print(f"   mask: {mask.sum()} records, {sum((mask & away))} of them away from the footprints; lowest order on each footprint found: {lowest}")
