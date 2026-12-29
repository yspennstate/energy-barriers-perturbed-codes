"""Check of the section on corrected logical operators by enumeration, and the
probability of the boundary in the thermal state.

Example: bit flips in the Ising code on a 3x3 or 4x3 torus (n spins, checks = bonds).
Syndromes are the spin configurations modulo the global flip, and
dist(c,c') = min(k, n-k) for the number k of different spins.
1. Delta_r for steps of size r (largest m such that no path of steps of size <= r
   with fewer than m violated checks leads to the global flip).
2. For q, m <= Delta_{3q}: the set A, theta, the corrections E_c, and
   (a) for every c and every flip Q with |Q| <= r <= q: [Q, O^] Pi_c = 0 unless
       c and c + dQ are in B_r;  (b) dist(c, c') > q - r for c in B_r and |c'| < m.
3. Tr(Pi_B rho) for rho = exp(-beta(H_0 - h sum X))/Z by exact diagonalization (3x3).
Output: boundary.json
"""
import json, itertools, sys
import numpy as np


def bonds(a, b):
    out = []
    for x in range(a):
        for y in range(b):
            out.append((x * b + y, ((x + 1) % a) * b + y))
            out.append((x * b + y, x * b + (y + 1) % b))
    return out


def energy(n, bd):
    s = np.arange(1 << n)
    e = np.zeros(1 << n, int)
    for i, j in bd:
        e += (s >> i & 1) ^ (s >> j & 1)
    return e


def flips(n, r):
    return [sum(1 << i for i in c) for k in range(1, r + 1) for c in itertools.combinations(range(n), k)]


def reach(e, n, r, m):
    """configurations reached from 0 with fewer than m violated checks by steps of size <= r"""
    F = np.array(flips(n, r))
    ok = e < m
    seen = np.zeros(1 << n, bool)
    seen[0] = True
    front = np.array([0])
    while len(front):
        nb = np.unique((front[:, None] ^ F[None, :]).ravel())
        nb = nb[ok[nb] & ~seen[nb]]
        seen[nb] = True
        front = nb
    return seen


def barrier(e, n, r):
    full = (1 << n) - 1
    m = 0
    while not reach(e, n, r, m + 1)[full]:
        m += 1
    return m


def main():
    out = {"barrier": [], "lemma": [], "prob": []}
    for a, b in ((3, 3), (4, 3), (4, 4)):
        n = a * b
        e = energy(n, bonds(a, b))
        full = (1 << n) - 1
        D = [barrier(e, n, r) for r in range(1, 5)]
        out["barrier"].append([a, b, D])
        print("torus", a, b, "Delta_r for r=1..4:", D, flush=True)
        if n > 12:
            continue
        pop = np.array([bin(s).count("1") for s in range(1 << n)])
        for q in (1, 2):
            Dq = barrier(e, n, 3 * q)
            for m in range(1, Dq + 1):
                A = reach(e, n, 3 * q, m)         # spin configurations, not syndromes
                assert not (A & A[full ^ np.arange(1 << n)]).any()
                # correction: a configuration within q of A is corrected to the side of A
                near = A.copy()
                for f in flips(n, q):
                    near |= A[np.arange(1 << n) ^ f]
                mirror = near[full ^ np.arange(1 << n)]
                assert not (near & mirror).any()   # the correction is unique
                chi = near.astype(int) - mirror.astype(int)   # corrected logical sigma^z (up to sigma^z of the frame)
                theta = near | mirror
                # E_c is the flip of s if near, of the complement if mirror
                for r in range(0, q + 1):
                    B = np.zeros(1 << n, bool)
                    for f in flips(n, r):
                        B |= theta != theta[np.arange(1 << n) ^ f]
                    bad = 0
                    for f in flips(n, r):
                        ch = chi != chi[np.arange(1 << n) ^ f]
                        bad += int((ch & ~(B & B[np.arange(1 << n) ^ f])).sum())
                    low = np.flatnonzero(e < m)
                    dmin = None
                    if B.any():
                        bb = np.flatnonzero(B)
                        dd = pop[bb[:, None] ^ low[None, :]]
                        dmin = int(np.minimum(dd, n - dd).min())
                        if r < q:
                            assert dmin > q - r
                    assert bad == 0 and not B[0]
                    out["lemma"].append([a, b, q, m, r, int(B.sum()) // 2, dmin])
            print("  q", q, "Delta_3q", Dq, "all cases of the lemma hold", flush=True)
    # probability of the boundary, 3x3, q = 1, m = Delta_3, r = 1
    n = 9
    e = energy(n, bonds(3, 3)).astype(float)
    N = 1 << n
    full = N - 1
    m = barrier(e, n, 3)
    A = reach(e, n, 3, m)
    near = A.copy()
    for f in flips(n, 1):
        near |= A[np.arange(N) ^ f]
    theta = near | near[full ^ np.arange(N)]
    B = np.zeros(N, bool)
    for f in flips(n, 1):
        B |= theta != theta[np.arange(N) ^ f]
    print("3x3: m", m, "states in the boundary", int(B.sum()), "least energy there", e[B].min())
    X = np.zeros((N, N), np.float32)
    for i in range(n):
        X[np.arange(N) ^ (1 << i), np.arange(N)] = 1
    for h in (0, 0.2, 0.4, 0.6):
        E, U = np.linalg.eigh((np.diag(e) - h * X).astype(float))
        w = (U[B] ** 2).sum(0)
        low = (U[:, :2] ** 2)[B].sum() / 2
        for beta in np.arange(0.5, 6.01, 0.25):
            p = np.exp(-beta * (E - E[0]))
            out["prob"].append([h, float(beta), float((p * w).sum() / p.sum())])
        print("h", h, "gap", E[2] - E[0], "weight of the boundary in the ground space", low, flush=True)
    json.dump(out, open("boundary.json", "w"), indent=0)


if __name__ == "__main__":
    main()
