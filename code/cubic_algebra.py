"""Checks of the algebra in the section on the cubic code.

1. f and g vanish on the curve (1+t, 1+wt, 1+w^2 t) over the field with four
   elements, and G = g + f(y+z) = (1+wy+w^2z)(1+w^2y+wz).
2. Local order: a Pauli operator in a box of side N on the torus of side L that
   commutes with all checks is a product of checks in the box (rank count).
3. Neutral clusters: s in the box [0,N]^3 with phi(s) = 0 is created by an
   operator in the box [0,3N-1]^3, and such an s is the only kind that a finite
   operator can create.
4. Strings: the largest displacement of two clusters of side rho with the same
   nonzero charge, compared with the bound 3(rho-1).
Output: cubic_algebra.json
"""
import itertools, json, random, sys

# field with four elements: 0,1,2=w,3=w^2=w+1
def mul(a, b):
    if a == 0 or b == 0:
        return 0
    return (a - 1 + b - 1) % 3 + 1


def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] ^= mul(a, b)
    return r


def ppow(p, n):
    r = [1]
    for _ in range(n):
        r = pmul(r, p)
    return r


LIN = ([1, 1], [1, 2], [1, 3])


def phi_mono(e, cache={}):
    if e not in cache:
        r = [1]
        for l, n in zip(LIN, e):
            r = pmul(r, ppow(l, n))
        cache[e] = r
    return cache[e]


def bits(p):
    """polynomial over F_4 as an integer with two bits per coefficient"""
    v = 0
    for i, a in enumerate(p):
        v |= a << (2 * i)
    return v


def phi(s):
    v = 0
    for e in s:
        v ^= bits(phi_mono(e))
    return v


def reduce_basis(vecs):
    """echelon basis over F_2 of integers, as dict pivot -> vector"""
    B = {}
    for v in vecs:
        while v:
            h = v.bit_length()
            if h in B:
                v ^= B[h]
            else:
                B[h] = v
                break
    return B


def in_span(v, B):
    while v:
        h = v.bit_length()
        if h not in B:
            return False
        v ^= B[h]
    return True


F = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
G = [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def box(N):
    return list(itertools.product(range(N), repeat=3))


def shift_dict(vs):
    return {v: i for i, v in enumerate(vs)}


def main():
    out = {}
    out["phi_f"] = phi(F)
    out["phi_g"] = phi(G)
    # G2 = g + f(y+z) after cancelling mod 2
    from collections import Counter
    c = Counter(G)
    for u in F:
        c[add(u, (0, 1, 0))] += 1
        c[add(u, (0, 0, 1))] += 1
    G2 = sorted(k for k, n in c.items() if n % 2)
    out["G"] = G2
    assert out["phi_f"] == 0 and out["phi_g"] == 0
    assert G2 == sorted([(0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 2, 0), (0, 0, 2), (0, 1, 1)])

    # 2. local order on the torus
    lo = []
    for L in (5, 6, 7):
        for N in range(1, L - 1):
            sites = box(N)
            # X type operator: first qubits p, second qubits q; violated Z checks pg+qf
            idx = {}
            cols = []
            for poly in (G, F):
                for u in sites:
                    v = 0
                    for e in poly:
                        w = tuple(a % L for a in add(u, e))
                        v ^= 1 << idx.setdefault(w, len(idx))
                    cols.append(v)
            rank = len(reduce_basis(cols))
            kernel = 2 * N ** 3 - rank
            lo.append([L, N, kernel, (N - 1) ** 3])
            assert kernel == (N - 1) ** 3
    out["local_order"] = lo

    # 3. neutral clusters
    neu = []
    for N in (1, 2, 3, 4):
        big = 3 * N
        gens = []
        idx = {}
        for v in itertools.product(range(-1, big + 2), repeat=3):
            idx[v] = len(idx)
        for poly in (G, F):
            for u in box(big):
                w = 0
                for e in poly:
                    w ^= 1 << idx[add(u, e)]
                gens.append(w)
        B = reduce_basis(gens)
        mons = box(N + 1)
        # kernel of phi on the box [0,N]^3
        piv, ker = {}, []
        for i, m in enumerate(mons):
            v, tag = bits(phi_mono(m)), 1 << i
            while v:
                h = v.bit_length()
                if h in piv:
                    v ^= piv[h][0]
                    tag ^= piv[h][1]
                else:
                    piv[h] = (v, tag)
                    break
            if v == 0:
                ker.append(tag)
        ok = 0
        for tag in ker:
            w = 0
            for i, m in enumerate(mons):
                if tag >> i & 1:
                    w ^= 1 << idx[m]
            ok += in_span(w, B)
        neu.append([N, len(mons), len(piv), len(ker), ok])
        assert ok == len(ker)
    out["neutral"] = neu

    # 4. strings
    st = []
    rhos = range(1, 7) if len(sys.argv) < 2 else range(1, int(sys.argv[1]) + 1)
    for rho in rhos:
        N = rho - 1
        W = [bits(phi_mono(m)) for m in box(rho)]
        BW = list(reduce_basis(W).values())
        best, where = 0, None
        R = 3 * N + 2
        # u = x^a y^b z^c, use only a>=0 and signs of the others; multiply out
        count = 0
        for a in range(0, R + 1):
            for b in range(-R, R + 1):
                for c in range(-R, R + 1):
                    d = max(a, abs(b), abs(c))
                    if d <= best:
                        continue
                    pos = phi_mono((a, max(b, 0), max(c, 0)))
                    neg = phi_mono((0, max(-b, 0), max(-c, 0)))
                    pb, nb = bits(pos), None
                    A = [mulint(v, neg) for v in BW]
                    Bv = [mulint(v, pos) for v in BW]
                    count += 1
                    if len(reduce_basis(A + Bv)) < 2 * len(BW):
                        best, where = d, [a, b, c]
        st.append([rho, len(BW), best, where, 3 * N])
        print("rho", rho, "dim", len(BW), "longest", best, where, "bound", 3 * N, flush=True)
        assert best <= 3 * N
    out["strings"] = st
    json.dump(out, open("cubic_algebra.json", "w"), indent=0)
    print("local order", len(lo), "cases ok; neutral", neu)


def mulint(v, p):
    """integer coded polynomial times a coefficient list"""
    r = 0
    i = 0
    while v:
        a = v & 3
        if a:
            for j, b in enumerate(p):
                r ^= mul(a, b) << (2 * (i + j))
        v >>= 2
        i += 1
    return r


if __name__ == "__main__":
    main()
