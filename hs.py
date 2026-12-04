"""Independent check of SciNet finding 700954c7 (hard-square entropy constant), written without its code.

Width-m strip transfer matrix: states = independent sets of the path P_m (bitmasks with no two adjacent 1s);
T[s, s'] = 1 iff s & s' == 0. Matvec via the subset-sum (zeta) transform over 2^m: (T x)[s] = Z[~s], Z = zeta(x).

lambda_m is bracketed rigorously by Collatz-Wielandt: for any positive vector x on the (irreducible) state set,
min_i (Tx)_i / x_i <= lambda_m <= max_i (Tx)_i / x_i. x is started from the float64 Perron vector and refined by exact
integer power iteration (Python ints; x is rescaled by a right shift, which keeps it positive and changes nothing in
the validity of the bound, since the bound holds for ANY positive x).
"""
import json, sys, time
from fractions import Fraction
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

BITS = 260          # working size of the integer iterate (~78 digits)


def states(m):
    s = np.arange(1 << m)
    return s[(s & (s >> 1)) == 0]


def tmul_float(x_full, m):
    z = x_full.copy().reshape([2] * m) if m else x_full.copy()
    for ax in range(m):
        idx0 = [slice(None)] * m; idx1 = list(idx0); idx0[ax] = 0; idx1[ax] = 1
        z[tuple(idx1)] += z[tuple(idx0)]
    z = z.reshape(-1)
    full = (1 << m) - 1
    return z[full ^ np.arange(1 << m)]


def tmul_int(x_full, m):
    z = x_full.copy()
    for i in range(m):
        v = z.reshape(-1, 2, 1 << i)
        v[:, 1, :] += v[:, 0, :]
    full = (1 << m) - 1
    return z[full ^ np.arange(1 << m)]


def perron_float(m, S):
    n = 1 << m
    def mv(v):
        x = np.zeros(n); x[S] = v
        return tmul_float(x, m)[S]
    if len(S) <= 3:
        T = np.array([[1.0 if (a & b) == 0 else 0.0 for b in S] for a in S])
        w, V = np.linalg.eigh(T); return w[-1], np.abs(V[:, -1])
    op = LinearOperator((len(S), len(S)), matvec=mv, dtype=float)
    w, V = eigsh(op, k=1, which="LA", tol=1e-15, v0=np.ones(len(S)))
    return w[0], np.abs(V[:, 0])


def cw_bracket(m, digits=40, max_iter=400):
    S = states(m); n = 1 << m
    lam_f, v = perron_float(m, S)
    x = [int(round(float(t) / v.max() * 2.0 ** 60)) << (BITS - 60) for t in v]
    x = np.array([max(t, 1) for t in x], dtype=object)
    tol = Fraction(1, 10 ** digits)
    for it in range(max_iter):
        full = np.zeros(n, dtype=object); full[:] = 0; full[S] = x
        y = tmul_int(full, m)[S]
        lo = min(Fraction(int(a), int(b)) for a, b in zip(y, x))
        hi = max(Fraction(int(a), int(b)) for a, b in zip(y, x))
        if hi - lo < tol * lo:
            return dict(m=m, n_states=len(S), lam_float=lam_f, lo=lo, hi=hi, iters=it + 1)
        sh = max(int(t).bit_length() for t in y) - BITS
        x = np.array([max(int(t) >> sh, 1) if sh > 0 else int(t) for t in y], dtype=object)
    raise RuntimeError(f"m={m}: not converged")


def grid_count(m, n):
    """exact number of independent sets of the m x n grid, = 1^T T^(n-1) 1 over states of P_m (n >= 1)."""
    if n == 0 or m == 0:
        return 1
    S = states(m)
    x = np.zeros(1 << m, dtype=object); x[:] = 0; x[S] = 1
    for _ in range(n - 1):
        y = tmul_int(x, m); x = np.zeros(1 << m, dtype=object); x[:] = 0; x[S] = y[S]
    return int(sum(x[S]))


if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    out = []
    for m in range(1, M + 1):
        t = time.time(); r = cw_bracket(m)
        out.append(dict(m=m, n_states=r["n_states"], iters=r["iters"], lam_float=r["lam_float"],
                        lo=f"{r['lo'].numerator}/{r['lo'].denominator}", hi=f"{r['hi'].numerator}/{r['hi'].denominator}"))
        print(m, r["n_states"], r["iters"], f"{float(r['lo']):.16f}", f"{float((r['hi']-r['lo'])/r['lo']):.1e}", f"{time.time()-t:.1f}s", flush=True)
        json.dump(out, open("lambda_cw.json", "w"), indent=0)
