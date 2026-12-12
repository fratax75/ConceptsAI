"""Zero-fill incomplete Cholesky of a sparse symmetric positive matrix on its own lower-triangular pattern (numba), with triangular solves.
Used as the preconditioner of the meshless ladder: the matrix is first permuted to the reverse maximin ordering (fine to coarse)."""
import numpy as np, scipy.sparse as sp
from numba import njit
@njit(cache=True)
def _ic0(indptr, indices, data, n):
    L = data.copy(); diagpos = np.empty(n, np.int64)
    for i in range(n):
        a, b = indptr[i], indptr[i + 1]
        for p in range(a, b):
            k = indices[p]
            if k == i:
                s = L[p]
                for q in range(a, p): s -= L[q] * L[q]
                if s <= 0.0: return L, diagpos, False
                L[p] = np.sqrt(s); diagpos[i] = p; break
            # L_ik = (A_ik - sum_{j<k} L_ij L_kj) / L_kk : merge rows i and k over columns j < k
            s = L[p]; ka, kb = indptr[k], indptr[k + 1]; q1 = a; q2 = ka
            while q1 < p and q2 < kb:
                j1 = indices[q1]; j2 = indices[q2]
                if j2 >= k: break
                if j1 == j2: s -= L[q1] * L[q2]; q1 += 1; q2 += 1
                elif j1 < j2: q1 += 1
                else: q2 += 1
            L[p] = s / L[diagpos[k]]
    return L, diagpos, True
@njit(cache=True)
def _lsolve(indptr, indices, L, diagpos, b):
    n = len(b); x = b.copy()
    for i in range(n):
        s = x[i]
        for p in range(indptr[i], diagpos[i]): s -= L[p] * x[indices[p]]
        x[i] = s / L[diagpos[i]]
    return x
@njit(cache=True)
def _ltsolve(indptr, indices, L, diagpos, b):
    n = len(b); x = b.copy()
    for i in range(n - 1, -1, -1):
        x[i] = x[i] / L[diagpos[i]]
        for p in range(indptr[i], diagpos[i]): x[indices[p]] -= L[p] * x[i]
    return x
def ichol0(A):
    """A symmetric positive (scipy sparse). Returns a function applying (L L^T)^-1 and the shift used (0 if none)."""
    T = sp.tril(A, format="csr"); T.sort_indices(); n = A.shape[0]; d = A.diagonal(); shift = 0.0
    for attempt in range(30):
        Ts = (T + shift * sp.diags(d)).tocsr(); Ts.sort_indices()
        L, dp, ok = _ic0(Ts.indptr.astype(np.int64), Ts.indices.astype(np.int64), Ts.data.astype(np.float64), n)
        if ok: break
        shift = 1e-4 if shift == 0.0 else 2 * shift
    ip, ix = Ts.indptr.astype(np.int64), Ts.indices.astype(np.int64)
    return (lambda v: _ltsolve(ip, ix, L, dp, _lsolve(ip, ix, L, dp, np.asarray(v, dtype=np.float64)))), shift
