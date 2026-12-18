"""Reference values for test/test_clarabel.f90: problems solved with Python clarabel.

The problem data are written to the reference file too, so that the Fortran test solves exactly
the same problems.  For each problem <p>:
    <p>_dims        n m
    <p>_P, <p>_A    sparse matrices as triplets: rows, cols (1-based), vals (P: upper triangle)
    <p>_q, <p>_b    vectors
    <p>_cones       (kind, dim, alpha) per cone; kinds 1 zero, 2 nonneg, 3 soc, 4 exp, 5 pow,
                    6 genpow (dim = dim2, alphas in <p>_alphas), 7 psd_triangle (dim = order)
    <p>_x, <p>_z, <p>_s, <p>_obj (primal, dual), <p>_status (Clarabel code), <p>_iter, <p>_time
Clarabel is called directly with scipy CSC matrices, with chordal decomposition disabled.
"""
import time

import clarabel
import numpy as np
import scipy.sparse as sp

from ref_common import Ref, sp500_returns

STATUS = {
    "Unsolved": 0, "Solved": 1, "PrimalInfeasible": 2, "DualInfeasible": 3,
    "AlmostSolved": 4, "AlmostPrimalInfeasible": 5, "AlmostDualInfeasible": 6,
    "MaxIterations": 7, "MaxTime": 8, "NumericalError": 9, "InsufficientProgress": 10,
}

r = Ref("reference_clarabel.txt")


def put_sparse(name, M):
    M = sp.coo_matrix(M)
    r.put(name + "_rows", M.row + 1)
    r.put(name + "_cols", M.col + 1)
    r.put(name + "_vals", M.data)


def cone_objects(cones):
    out = []
    for c in cones:
        kind = c[0]
        if kind == 1:
            out.append(clarabel.ZeroConeT(c[1]))
        elif kind == 2:
            out.append(clarabel.NonnegativeConeT(c[1]))
        elif kind == 3:
            out.append(clarabel.SecondOrderConeT(c[1]))
        elif kind == 4:
            out.append(clarabel.ExponentialConeT())
        elif kind == 5:
            out.append(clarabel.PowerConeT(c[2]))
        elif kind == 6:
            out.append(clarabel.GenPowerConeT(list(c[3]), c[1]))
        elif kind == 7:
            out.append(clarabel.PSDTriangleConeT(c[1]))
    return out


def solve(name, P, q, A, b, cones):
    P = sp.csc_matrix(P)
    A = sp.csc_matrix(A)
    q = np.asarray(q, dtype=float)
    b = np.asarray(b, dtype=float)
    Pu = sp.triu(P).tocsc()
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.chordal_decomposition_enable = False
    t0 = time.perf_counter()
    sol = clarabel.DefaultSolver(Pu, q, A, b, cone_objects(cones), settings).solve()
    elapsed = time.perf_counter() - t0
    r.put(name + "_dims", [A.shape[1], A.shape[0]])
    put_sparse(name + "_P", Pu)
    r.put(name + "_q", q)
    put_sparse(name + "_A", A)
    r.put(name + "_b", b)
    flat = []
    for c in cones:
        flat += [c[0], c[1], c[2] if len(c) > 2 else 0.0]
        if c[0] == 6:
            r.put(name + "_alphas", c[3])
    r.put(name + "_cones", flat)
    r.put(name + "_x", sol.x)
    r.put(name + "_z", sol.z)
    r.put(name + "_s", sol.s)
    r.put(name + "_obj", [sol.obj_val, sol.obj_val_dual])
    r.put(name + "_status", STATUS[str(sol.status)])
    r.put(name + "_iter", sol.iterations)
    r.put(name + "_time", elapsed)
    print(f"{name:10s} n={A.shape[1]:5d} m={A.shape[0]:5d} {str(sol.status):18s} "
          f"iter={sol.iterations:3d} obj={sol.obj_val: .8e} time={elapsed:.4f}s")


rng = np.random.default_rng(12345)

# LP: min c'x s.t. Gx <= h, x >= 0, sum(x) = 1, one row with infinite b (presolve)
n = 6
G = rng.standard_normal((4, n))
h = G @ np.full(n, 1.0 / n) + 0.5
c = rng.standard_normal(n)
A = np.vstack([np.ones((1, n)), G, np.ones((1, n)), -np.eye(n)])
b = np.concatenate([[1.0], h, [1e20], np.zeros(n)])
solve("lp", np.zeros((n, n)), c, A, b, [(1, 1), (2, 4), (2, 1 + n)])

# QP: min 0.5 x'Px + q'x s.t. Ax = b, -1 <= x <= 1 (P given as a full symmetric matrix)
n = 8
M = rng.standard_normal((n, n))
P = M @ M.T / n + 0.1 * np.eye(n)
q = rng.standard_normal(n)
Aeq = rng.standard_normal((2, n))
A = np.vstack([Aeq, np.eye(n), -np.eye(n)])
b = np.concatenate([Aeq @ (0.1 * rng.standard_normal(n)), np.ones(2 * n)])
solve("qp", P, q, A, b, [(1, 2), (2, 2 * n)])

# SOCP: min c'x s.t. ||F x + g|| <= d'x + e (dim 7, sparse expansion), ||x[:2]|| <= 1 (dim 3)
n = 5
F = rng.standard_normal((6, n))
g = rng.standard_normal(6)
x0 = 0.1 * rng.standard_normal(n)
d = rng.standard_normal(n)
e = np.linalg.norm(F @ x0 + g) - d @ x0 + 1.0
c = rng.standard_normal(n)
A = np.vstack([-d[None, :], -F, np.zeros((1, n)), -np.eye(n)[:2]])
b = np.concatenate([[e], g, [1.0], np.zeros(2)])
solve("socp", np.zeros((n, n)), c, A, b, [(3, 7), (3, 3)])

# exponential cone: max entropy sum(-x log x) s.t. sum(x) = 1, Fx <= g
n = 5
F = rng.standard_normal((2, n))
g = F @ np.full(n, 1.0 / n) + 0.1
nv = 2 * n  # (x, t)
rows = [np.concatenate([np.ones(n), np.zeros(n)])[None, :],
        np.hstack([F, np.zeros((2, n))])]
bb = [np.array([1.0]), g]
cones = [(1, 1), (2, 2)]
for i in range(n):
    blk = np.zeros((3, nv))
    blk[0, n + i] = -1.0  # t_i
    blk[1, i] = -1.0      # x_i
    rows.append(blk)
    bb.append(np.array([0.0, 0.0, 1.0]))
    cones.append((4, 3))
A = np.vstack(rows)
b = np.concatenate(bb)
q = np.concatenate([np.zeros(n), -np.ones(n)])
solve("expc", np.zeros((nv, nv)), q, A, b, cones)

# power cones: max z1 + z2 with (x1, y1, z1) in K_pow(0.6), (x2, y2, z2) in K_pow(0.3),
# x1 + 2 y1 + x2 + y2 = 4, and 0.1 z1 - z2 <= 0.5 (nonneg)
A = np.zeros((8, 6))
b = np.zeros(8)
A[0, [0, 1, 3, 4]] = [1.0, 2.0, 1.0, 1.0]
b[0] = 4.0
A[1, 2] = 0.1
A[1, 5] = -1.0
b[1] = 0.5
A[2:5, 0:3] = -np.eye(3)
A[5:8, 3:6] = -np.eye(3)
q = np.array([0, 0, -1.0, 0, 0, -1.0])
solve("powc", np.zeros((6, 6)), q, A, b, [(1, 1), (2, 1), (5, 3, 0.6), (5, 3, 0.3)])

# generalized power cone: max w1 + w2 s.t. (u, w) in K_genpow([0.2, 0.3, 0.5], 2), u = (1, 2, 3)
alphas = [0.2, 0.3, 0.5]
A = np.vstack([np.hstack([np.eye(3), np.zeros((3, 2))]), -np.eye(5)])
b = np.concatenate([[1.0, 2.0, 3.0], np.zeros(5)])
q = np.array([0, 0, 0, -1.0, -1.0])
solve("genpow", np.zeros((5, 5)), q, A, b, [(1, 3), (6, 2, 0.0, alphas)])

# PSD: nearest correlation matrix min ||X - C||_F^2 / 2, diag(X) = 1, X PSD (order 5)
k = 5
C = rng.uniform(-1, 1, (k, k))
C = (C + C.T) / 2
np.fill_diagonal(C, 1.0)
nv = k * (k + 1) // 2
svec = []
diag_idx = []
idx = 0
for col in range(k):
    for row in range(col + 1):
        svec.append(C[row, col] if row == col else np.sqrt(2) * C[row, col])
        if row == col:
            diag_idx.append(idx)
        idx += 1
svec = np.array(svec)
Aeq = np.zeros((k, nv))
for i, j in enumerate(diag_idx):
    Aeq[i, j] = 1.0
A = np.vstack([Aeq, -np.eye(nv)])
b = np.concatenate([np.ones(k), np.zeros(nv)])
solve("psd", np.eye(nv), -svec, A, b, [(1, k), (7, k)])

# PSD with an LMI: minimize the largest eigenvalue t of a symmetric matrix M(y) = M0 + y1 M1
k = 4
M0 = rng.standard_normal((k, k))
M0 = (M0 + M0.T) / 2
M1 = rng.standard_normal((k, k))
M1 = (M1 + M1.T) / 2
nv = k * (k + 1) // 2


def sv(Mm):
    out = []
    for col in range(k):
        for row in range(col + 1):
            out.append(Mm[row, col] if row == col else np.sqrt(2) * Mm[row, col])
    return np.array(out)


# t I - M0 - y M1 PSD:  s = b - A[t, y] with b = -svec(M0), A = [-svec(I), svec(M1)]
A = np.column_stack([-sv(np.eye(k)), sv(M1)])
A = np.vstack([A, [0.0, 1.0], [0.0, -1.0]])
b = np.concatenate([-sv(M0), [2.0, 2.0]])
solve("maxeig", np.zeros((2, 2)), np.array([1.0, 0.0]), A, b, [(7, k), (2, 2)])

# primal infeasible LP: x1 + x2 >= 3, x1 <= 1, x2 <= 1
A = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
b = np.array([-3.0, 1.0, 1.0])
solve("pinf", np.zeros((2, 2)), np.array([1.0, 1.0]), A, b, [(2, 3)])

# dual infeasible LP: min -x1 - x2 s.t. x >= 0, x1 - x2 <= 1
A = np.array([[-1.0, 0.0], [0.0, -1.0], [1.0, -1.0]])
b = np.array([0.0, 0.0, 1.0])
solve("dinf", np.zeros((2, 2)), np.array([-1.0, -1.0]), A, b, [(2, 3)])

# portfolio data: last 1500 daily returns of the 20 S&P 500 stocks
X = sp500_returns().values[-1500:, :]
T, N = X.shape
mu = X.mean(axis=0)

# mean-CVaR LP (beta = 0.95): min a + sum(u) / ((1 - beta) T)
#   s.t. u_t >= -x_t'w - a, u >= 0, w >= 0, sum(w) = 1, mu'w >= target
beta = 0.95
target = np.quantile(mu, 0.7)
nv = N + 1 + T
qv = np.concatenate([np.zeros(N), [1.0], np.full(T, 1.0 / ((1 - beta) * T))])
A_eq = sp.hstack([sp.csr_matrix(np.ones((1, N))), sp.csr_matrix((1, 1 + T))])
A_cvar = sp.hstack([sp.csr_matrix(-X), sp.csr_matrix(-np.ones((T, 1))), -sp.eye(T)])
A_u = sp.hstack([sp.csr_matrix((T, N + 1)), -sp.eye(T)])
A_w = sp.hstack([-sp.eye(N), sp.csr_matrix((N, 1 + T))])
A_mu = sp.hstack([sp.csr_matrix(-mu[None, :]), sp.csr_matrix((1, 1 + T))])
A = sp.vstack([A_eq, A_cvar, A_u, A_w, A_mu]).tocsc()
b = np.concatenate([[1.0], np.zeros(T), np.zeros(T), np.zeros(N), [-target]])
solve("cvar", sp.csc_matrix((nv, nv)), qv, A, b, [(1, 1), (2, 2 * T + N + 1)])

# mean-variance SOCP: max mu'w s.t. ||Xc w|| <= sigma sqrt(T - 1), sum(w) = 1, w >= 0
Xc = X - mu
sigma = 1.1 * np.sqrt(np.min(np.var(X, axis=0, ddof=1))) * 0.8
A_eq = np.ones((1, N))
A = sp.vstack([sp.csr_matrix(A_eq), -sp.eye(N), sp.csr_matrix((1, N)), sp.csr_matrix(-Xc)]).tocsc()
b = np.concatenate([[1.0], np.zeros(N), [sigma * np.sqrt(T - 1)], np.zeros(T)])
solve("mvsocp", sp.csc_matrix((N, N)), -mu, A, b, [(1, 1), (2, N), (3, T + 1)])

# mean-variance QP with the covariance as P: min w'Sw/2 - lambda mu'w, sum(w) = 1, w >= 0
S = np.cov(X, rowvar=False)
A = np.vstack([np.ones((1, N)), -np.eye(N)])
b = np.concatenate([[1.0], np.zeros(N)])
solve("mvqp", S, -0.05 * mu, A, b, [(1, 1), (2, N)])

r.save()
