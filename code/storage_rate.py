"""Slowest decay rate of a logical operator for a generator that preserves the
Gibbs state of a perturbed code (exact, small systems).

H = sum_s n_s - h sum_i X_i in two examples with sigma^x as the only perturbation
and the only jump operators:
  toric  3x3 torus, 18 qubits, checks = plaquettes, states without violated stars
  ising  3x3 torus, 9 qubits, checks = 18 bonds (a classical code for bit flips)
In both cases the logical operator maps one sector of 256 states to another one.
Generator (KMS detailed balance, construction of Chen-Kastoryano-Gilyen and
Ding-Li-Lin): L_a = sum_ij q(E_i-E_j) exp(-beta(E_i-E_j)/4) (X_a)_ij |i><j| with
q(v) = exp(-sqrt(1+(beta v)^2)/4), and the coherent part that makes it self-adjoint.
The results are printed, one line for each h and beta; they are collected in rates.txt.
"""
import sys, time
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh


def toric(n=3):
    """energies of the 2^(n^2-1) plaquette configurations and the action of the sigma^x_e"""
    P = n * n
    e0 = np.array([bin(s).count("1") + bin(s).count("1") % 2 for s in range(1 << (P - 1))], float)
    ops = []
    for x in range(n):
        for y in range(n):
            here = x * n + y
            for d, other, w in ((0, x * n + (y - 1) % n, y == 0), (1, ((x - 1) % n) * n + y, x == 0)):
                m = (1 << here) ^ (1 << other)
                ops.append((m & ((1 << (P - 1)) - 1), (int(w), 0) if d == 0 else (0, int(w))))
    return e0, ops


def ising(n=3):
    """spin configurations modulo the global flip"""
    P = n * n
    e0 = np.zeros(1 << (P - 1))
    for s in range(1 << (P - 1)):
        for x in range(n):
            for y in range(n):
                a = s >> (x * n + y) & 1
                e0[s] += (a != (s >> (((x + 1) % n) * n + y) & 1)) + (a != (s >> (x * n + (y + 1) % n) & 1))
    full = (1 << (P - 1)) - 1
    ops = [(1 << i, (0, 0)) for i in range(P - 1)] + [(full, (1, 0))]
    return e0, ops


def sector(e0, ops, h, chi):
    N = len(e0)
    idx = np.arange(N)
    X = []
    for m, w in ops:
        A = np.zeros((N, N))
        A[idx ^ m, idx] = (-1) ** (chi[0] * w[0] + chi[1] * w[1])
        X.append(A)
    H = np.diag(e0) - h * sum(X)
    E, U = np.linalg.eigh(H)
    return E, U, [U.T @ A @ U for A in X]


def rate(s1, s2, beta, want=1):
    E1, _, X1 = s1
    E2, _, X2 = s2

    def jumps(E, X):
        v = E[:, None] - E[None, :]
        q = np.exp(-(np.sqrt(1 + (beta * v) ** 2) + beta * v) / 4)
        L = [q * A for A in X]
        M = sum(A.T @ A for A in L)
        K = -np.tanh(beta * v / 4) * M / 2
        return L, M, K
    L1, M1, K1 = jumps(E1, X1)
    L2, M2, K2 = jumps(E2, X2)
    e = min(E1[0], E2[0])
    r1 = np.exp(-beta * (E1 - e) / 4)
    r2 = np.exp(-beta * (E2 - e) / 4)
    left = K1 - M1 / 2
    right = -K2 - M2 / 2
    # similarity transformation by rho^(1/4) from both sides, done on the factors
    s = lambda A, r: (r[:, None] / r[None, :]) * A
    LL = [s(A.T, r1) for A in L1]
    LR = [s(A, 1 / r2) for A in L2]
    left, right = s(left, r1), s(right, 1 / r2)
    N1, N2 = len(E1), len(E2)

    def ap(x):
        Y = x.reshape(N1, N2)
        Z = left @ Y + Y @ right
        for a, b in zip(LL, LR):
            Z += a @ Y @ b
        return Z.ravel()
    rng = np.random.default_rng(1)
    x, y = rng.normal(size=N1 * N2), rng.normal(size=N1 * N2)
    asym = abs(x @ ap(y) - y @ ap(x)) / (np.linalg.norm(x) * np.linalg.norm(ap(y)))
    start = np.outer(r1 ** 2, r2 ** 2).ravel()
    val, vec = eigsh(LinearOperator((N1 * N2,) * 2, matvec=ap, dtype=float), k=want, which="LA",
                     v0=start + 1e-3 * np.linalg.norm(start) * x / np.linalg.norm(x), tol=1e-4, ncv=30)
    return -val[::-1], asym


def main():
    models = {"toric": (toric(), (0, 0), (1, 0)), "ising": (ising(), (0, 0), (1, 0))}
    names = sys.argv[1].split(",")
    betas = [float(b) for b in sys.argv[2].split(",")]
    hs = [float(h) for h in sys.argv[3].split(",")]
    for name in names:
        (e0, ops), c1, c2 = models[name]
        for h in hs:
            s1, s2 = sector(e0, ops, h, c1), sector(e0, ops, h, c2)
            for b in betas:
                t = time.time()
                v, asym = rate(s1, s2, b)
                print(name, "h", h, "beta", b, "rate %.6e" % v[0], "splitting %.3e" % (s2[0][0] - s1[0][0]),
                      "gap %.4f" % (s1[0][1] - s1[0][0]), "asym %.1e" % asym, "%.1fs" % (time.time() - t), flush=True)


if __name__ == "__main__":
    main()
