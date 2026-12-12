"""A record without reflection in several frame parameters (equation check, section 26).

Claim.  Let theta(s) > 0 be a mixture of exponentials on the shell  D^{kl} k_k k_l = lam,
    theta(s) = sum_j c_j exp(k_j . s),        (so that  D^{kl} d_k d_l theta = lam theta),
and let the record be   ell(s) = 2 D^{kl} d_k d_l ln theta .
Then  psi_0 = 1/theta  obeys  (D^{kl} p_k p_l + ell) psi_0 = lam psi_0  exactly: it is positive, so it
is the leading eigenfunction, and the evidence per sample is lam.  With one frame parameter and two
exponentials this is the soliton (Eq. G-reflectionless); with the 2^d corners (+-kappa_1, ..., +-kappa_d)
it is the product of solitons (the Hartree product).  Along a stream the same holds with
f(s, tau) = sum_j c_j exp(k_j . s + D k_j k_j tau)  and  beta = 1/f  (Eq. G-kp in any number of parameters).

Check: two frame parameters, on a grid; the leading eigenvalue of D p p + ell against lam, and the
leading eigenfunction against 1/theta.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

n, half = 241, 14.0
x = np.linspace(-half, half, n); h = x[1] - x[0]
X, Y = np.meshgrid(x, x, indexing="ij")
I = sp.identity(n, format="csr")
d2 = sp.diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(n, n), format="csr") / h**2
d1 = sp.diags([-1.0, 1.0], [-1, 1], shape=(n, n), format="csr") / (2 * h)


def run(name, Dm, ks, cs):
    Dm = np.asarray(Dm, float)
    lam_shell = [k @ Dm @ k for k in ks]
    lam = lam_shell[0]
    assert np.allclose(lam_shell, lam), lam_shell
    arg = np.array([k[0] * X + k[1] * Y + np.log(c) for k, c in zip(ks, cs)])
    m = arg.max(0)
    w = np.exp(arg - m); Z = w.sum(0)
    lnth = m + np.log(Z)
    g = np.array([(w * np.array([k[i] for k in ks])[:, None, None]).sum(0) / Z for i in range(2)])  # grad ln theta
    ell = 2 * lam - 2 * (Dm[0, 0] * g[0] ** 2 + 2 * Dm[0, 1] * g[0] * g[1] + Dm[1, 1] * g[1] ** 2)     # = 2 D dd ln theta
    L = (Dm[0, 0] * sp.kron(d2, I) + Dm[1, 1] * sp.kron(I, d2) + 2 * Dm[0, 1] * sp.kron(d1, d1)
         + sp.diags(ell.ravel()))
    psi = np.exp(-(lnth - lnth.min())); psi /= np.sqrt((psi**2).sum())
    val, vec = spl.eigsh(L.tocsc(), k=2, which="LA", v0=psi.ravel())
    v = vec[:, -1] * np.sign(vec[:, -1].sum())
    r = (L @ psi.ravel() - lam * psi.ravel()).reshape(n, n)[2:-2, 2:-2]          # away from the walls of the box
    res = np.abs(r).max() / np.abs(psi).max()
    print("%-34s lam = %.5f   leading eigenvalue = %.5f (next %.5f)   overlap with 1/theta = %.6f   |L psi - lam psi| = %.1e   ell: max %.3f, at the edge %.3f"
          % (name, lam, val[-1], val[-2], abs(v @ psi.ravel()), res, ell.max(), np.abs(ell[0, :]).max()))


D0 = 0.5 * np.eye(2); kap = 1.0
c = [np.array([sx * 0.8, sy * 0.6]) for sx in (1, -1) for sy in (1, -1)]
run("four corners (product of solitons)", D0, c, [1, 1, 1, 1])
ang = np.deg2rad([90, 210, 330])
run("three directions at 120 degrees", D0, [kap * np.array([np.cos(a), np.sin(a)]) for a in ang], [1.0, 0.6, 1.7])
ang = np.linspace(0, 2 * np.pi, 48, endpoint=False)
run("48 directions, equal weights (round)", D0, [kap * np.array([np.cos(a), np.sin(a)]) for a in ang], np.ones(48))
rng = np.random.default_rng(3)
Dm = np.array([[0.7, 0.2], [0.2, 0.4]]); Lc = np.linalg.cholesky(np.linalg.inv(Dm) * 0.5)
ang = np.sort(rng.uniform(0, 2 * np.pi, 7))
ks = [Lc @ np.array([np.cos(a), np.sin(a)]) for a in ang]
run("7 directions, a general D, weights", Dm, ks, rng.uniform(0.3, 2.0, 7))
