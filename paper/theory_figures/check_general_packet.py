"""
check_general_packet.py -- a packet with a general profile: a product of one-coordinate functions seen through a point map of the frame. Equation check section 18, 2026-12-03.

Leading term L = D p^2 + ell, two frame parameters, a record that is held. For ANY generator M, the exact leading eigenfunction obeys <psi_0|[M, L]|psi_0> = 0 (the hypervirial
theorem), and a trial function that is a profile carried by exp(a M) obeys the same when it is the best in a. For the point maps M = v_k(s) p_k:
   M = p_k               (shift)      <d_k ell> = 0                                         the force of the record on the packet
   M = s_1 p_2 - s_2 p_1 (rotation)   <s_1 d_2 ell - s_2 d_1 ell> = 0                       its torque
   M = s_k p_l           (linear map) 2 D int d_k psi d_l psi + <(s - m)_k d_l ell> = 0     the virial, as a tensor
   M = s_1^2 p_2         (bend)       -D <[s_1^2 p_2, p^2]> + <s_1^2 d_2 ell> = 0
(1) These on the exact psi_0, on the product of Hartree in the axes of the frame, on the Gaussian packet.
(2) The packet with a general profile: Psi = f(u_1) g(u_2), u the frame turned by an angle (an isometry: the step is unchanged), f and g the leading functions of each coordinate
    (no Gaussian anywhere); the angle by the largest evidence; the torque there.
(3) The same with a bend, u_2 -> u_2 - c u_1^2 (not an isometry: the step changes, D p^2 -> D [(p_1 - 2 c u_1 p_2)^2 + p_2^2]); c by the largest evidence.
(4) The best products there are: the functions of Schmidt of the exact psi_0 (the natural orbitals of its reduced density operators), psi_0 = sum_k sqrt(w_k) f_k(s_1) g_k(s_2).
Usage: python3 check_general_packet.py
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar, minimize
out = []
def P(s):
    out.append(s); print(s, flush=True)
n, Lb, D = 161, 20.0, 0.5; h = Lb / (n - 1); g = (np.arange(n) - n // 2) * h; U, V = np.meshgrid(g, g, indexing="ij")
L1 = (sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1]) / h ** 2).toarray()
Lap2 = sp.kron(sp.csr_matrix(L1), sp.identity(n)) + sp.kron(sp.identity(n), sp.csr_matrix(L1))
def top1(op):
    v, w = eigh(op); f = w[:, -1] / np.sqrt(h); return v[-1], f * np.sign(f.sum())
def full(ell2):
    L = (D * Lap2 + sp.diags(ell2.ravel())).tocsc(); v, w = eigsh(L, k=1, sigma=ell2.max() + 0.5, which="LM"); psi = w[:, 0].reshape(n, n) / h; return v[0], psi * np.sign(psi.sum()), L
def rq(Psi, L): x = Psi.ravel(); return x @ (L @ x) / (x @ x)
d1 = lambda F: np.gradient(F, h, axis=0); d2 = lambda F: np.gradient(F, h, axis=1)
def conditions(psi, ell):
    p = psi ** 2; p = p / (p.sum() * h * h); w = p * h * h; m = np.array([(w * U).sum(), (w * V).sum()]); a = [U - m[0], V - m[1]]; dl = [d1(ell), d2(ell)]; dp = [d1(psi), d2(psi)]
    nrm = (psi ** 2).sum() * h * h; force = [(w * dl[k]).sum() for k in range(2)]
    vir = np.array([[2 * D * (dp[k] * dp[l]).sum() * h * h / nrm + (w * a[k] * dl[l]).sum() for l in range(2)] for k in range(2)])
    return force, vir[0, 1] - vir[1, 0], vir
def hartree_general(ell2, Dx=None, Dy=None, extra_x=None, its=150):
    """the best product f(x) g(y) for D_x p_x^2 + D_y p_y^2 + ell + extra_x(x); D_y and extra_x may depend on the other factor (callables of f, g)"""
    f = np.exp(-g ** 2 / 4); f /= np.sqrt((f ** 2).sum() * h); gy = f.copy()
    for _ in range(its):
        ex = extra_x(gy) if extra_x else 0.0
        _, f = top1(D * L1 + np.diag((ell2 * gy[None, :] ** 2).sum(1) * h + ex))
        dy = Dy(f) if Dy else D
        _, gy = top1(dy * L1 + np.diag((ell2 * f[:, None] ** 2).sum(0) * h))
    return f, gy
kin = lambda f: (np.diff(f) ** 2).sum() / h + (f[0] ** 2 + f[-1] ** 2) / h          # int f'^2 = -<f|Lap|f>, with the ends of the grid
cases = (("curved structure", lambda x, y: 2.0 * np.exp(-0.5 * ((y - 0.35 * x ** 2) ** 2 / 0.6 ** 2 + x ** 2 / 2.5 ** 2))),
         ("ellipse turned by 0.6", lambda x, y: 2.0 * np.exp(-0.5 * ((np.cos(0.6) * x + np.sin(0.6) * y) ** 2 / 1.0 + (-np.sin(0.6) * x + np.cos(0.6) * y) ** 2 / 2.5 ** 2))),
         ("curved and turned by 0.6", lambda x, y: 2.0 * np.exp(-0.5 * (((-np.sin(0.6) * x + np.cos(0.6) * y) - 0.35 * (np.cos(0.6) * x + np.sin(0.6) * y) ** 2) ** 2 / 0.6 ** 2
                                                                      + (np.cos(0.6) * x + np.sin(0.6) * y) ** 2 / 2.5 ** 2))))
def turned(fun, th, c=0.0):
    """the record in the coordinates u: s = R(th) (u_1, u_2 + c u_1^2)"""
    X = np.cos(th) * U - np.sin(th) * (V + c * U ** 2); Y = np.sin(th) * U + np.cos(th) * (V + c * U ** 2); return fun(X, Y)
def lam_product(fun, th, c=0.0, ret=False):
    ell = turned(fun, th, c)
    if c == 0.0:
        f, gy = hartree_general(ell)
        lam = (ell * np.outer(f ** 2, gy ** 2)).sum() * h * h - D * (kin(f) + kin(gy))
    else:
        x2 = lambda f: (g ** 2 * f ** 2).sum() * h
        f, gy = hartree_general(ell, Dy=lambda f: D * (1 + 4 * c ** 2 * x2(f)), extra_x=lambda gy: -4 * c ** 2 * D * kin(gy) * g ** 2)
        lam = (ell * np.outer(f ** 2, gy ** 2)).sum() * h * h - D * (kin(f) + kin(gy) * (1 + 4 * c ** 2 * x2(f)))
    return (lam, f, gy, ell) if ret else lam
for name, fun in cases:
    ell = fun(U, V); lam0, psi0, L = full(ell)
    P(f"{name}: exact lambda_0 = {lam0:.5f}")
    # (1) the conditions
    f, gy = hartree_general(ell); PH = np.outer(f, gy); lamH = rq(PH, L)
    for nm, psi in (("exact psi_0", psi0), ("product in the axes of the frame", PH)):
        fo, tq, vir = conditions(psi, ell)
        P(f"  (1) {nm}: force ({fo[0]:+.4f}, {fo[1]:+.4f}); torque {tq:+.4f}; virial (11, 12, 21, 22) = ({vir[0,0]:+.4f}, {vir[0,1]:+.4f}, {vir[1,0]:+.4f}, {vir[1,1]:+.4f})")
    # (2) a general profile, turned
    r = minimize_scalar(lambda th: -lam_product(fun, th), bounds=(-0.9, 0.9), method="bounded", options=dict(xatol=1e-4)); th = r.x
    lamT, fT, gT, ellT = lam_product(fun, th, ret=True); foT, tqT, virT = conditions(np.outer(fT, gT), ellT)
    P(f"  (2) product of general profiles in turned axes: angle {th:+.4f}, lambda {lamT:.5f} (misses {100 * (lam0 - lamT) / lam0:.2f}%; in the axes of the frame {lamH:.5f}, "
      f"misses {100 * (lam0 - lamH) / lam0:.2f}%); torque there {tqT:+.5f}; virial 12, 21 = {virT[0,1]:+.4f}, {virT[1,0]:+.4f}")
    # (3) turned and bent
    r = minimize(lambda x: -lam_product(fun, x[0], x[1]), [th, 0.1], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-8)); thB, cB = r.x
    lamB, fB, gB, ellB = lam_product(fun, thB, cB, ret=True)
    # the same function on the grid of the frame, as a check of the algebra: Psi(s) = f(u_1) g(u_2 - c u_1^2), u = R^T s
    U1 = np.cos(thB) * U + np.sin(thB) * V; U2 = -np.sin(thB) * U + np.cos(thB) * V
    Psi = np.interp(U1, g, fB, left=0, right=0) * np.interp(U2 - cB * U1 ** 2, g, gB, left=0, right=0)
    sk = lambda f: (np.sum((g - (g * f ** 2).sum() * h) ** 3 * f ** 2) * h) / ((np.sum((g - (g * f ** 2).sum() * h) ** 2 * f ** 2) * h) ** 1.5)
    ku = lambda f: (np.sum((g - (g * f ** 2).sum() * h) ** 4 * f ** 2) * h) / ((np.sum((g - (g * f ** 2).sum() * h) ** 2 * f ** 2) * h) ** 2) - 3
    P(f"  (3) turned and bent, u_2 -> u_2 - c u_1^2: angle {thB:+.4f}, c {cB:+.4f}, lambda {lamB:.5f} (misses {100 * (lam0 - lamB) / lam0:.2f}%); the same function on the grid of the "
      f"frame {rq(Psi, L):.5f}; overlap^2 with psi_0 {((Psi * psi0).sum()) ** 2 / ((Psi ** 2).sum() * (psi0 ** 2).sum()):.4f}; "
      f"excess kurtosis of f^2, g^2: {ku(fB):+.3f}, {ku(gB):+.3f} (0 for a Gaussian)")
    # (4) the functions of Schmidt of the exact psi_0
    A = psi0 * h; u_, s_, vt = np.linalg.svd(A); w = s_ ** 2 / (s_ ** 2).sum(); ent = -(w[w > 1e-300] * np.log(w[w > 1e-300])).sum()
    rk = []
    for K in (1, 2, 3, 5):
        B = (u_[:, :K] * s_[:K]) @ vt[:K]; rk.append(rq(B, L))
    P(f"  (4) Schmidt weights of psi_0 in the axes of the frame: {', '.join(f'{x:.4f}' for x in w[:5])}; entropy {ent:.4f}; lambda of the sum of the first 1, 2, 3, 5 products: "
      f"{', '.join(f'{x:.5f}' for x in rk)}")
    # in the coordinates of (3): psi_0 as a function of u, by interpolation of the record there
    lam0B, psi0B, LB = full(ellB) if cB == 0 else (None, None, None)
open("check_general_packet_results.txt", "w").write("\n".join(out) + "\n")
