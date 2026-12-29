"""Probability of the boundary B_1 for the 3x3 Ising code (see boundary.py) in the original frame and
after the exact rotation that maps the ground space of H_0 to that of H (direct rotation).
Output: dressed.json"""
import json
import numpy as np
from boundary import bonds, energy, flips, reach, barrier

n, q, r = 9, 1, 1
N, full = 1 << n, (1 << n) - 1
e = energy(n, bonds(3, 3)).astype(float)
m = barrier(e, n, 3 * q)
A = reach(e, n, 3 * q, m)
idx = np.arange(N)
near = A.copy()
for f in flips(n, q):
    near |= A[idx ^ f]
theta = near | near[full ^ idx]
B = np.zeros(N, bool)
for f in flips(n, r):
    B |= theta != theta[idx ^ f]
X = np.zeros((N, N))
for i in range(n):
    X[idx ^ (1 << i), idx] += 1
P0 = np.zeros((N, N))
P0[0, 0] = P0[full, full] = 1
out = []
for h in (0.0, 0.1, 0.2, 0.3, 0.4):
    E, U = np.linalg.eigh(np.diag(e) - h * X)
    P = U[:, :2] @ U[:, :2].T
    Q = P @ P0 + (np.eye(N) - P) @ (np.eye(N) - P0)      # H-space <- H_0-space
    a, s, b = np.linalg.svd(Q)
    R = a @ b                                            # direct rotation
    V = R.T @ U                                          # eigenvectors of R^T H R
    w0, w1 = (U[B] ** 2).sum(0), (V[B] ** 2).sum(0)
    assert np.abs(V[1:full, :2]).max() < 1e-10           # the vacuum is decoupled
    for beta in np.arange(0.5, 6.01, 0.25):
        p = np.exp(-beta * (E - E[0]))
        out.append([h, float(beta), float(p @ w0 / p.sum()), float(p @ w1 / p.sum())])
    print("h", h, "lowest excited energies", np.round(E[2:5] - E[0], 4), "beta=6:", out[-1][2:], "m", m, flush=True)
json.dump(out, open("dressed.json", "w"), indent=0)
