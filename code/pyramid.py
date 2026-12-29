"""Number of violated checks along the path of Bravyi and Haah to a logical operator of the cubic code, L = 2^n.
The single flips act on the second qubits; the flip at u violates the Z-checks at u, u+x, u+y, u+z.
Level p+1 is made of level p at u, u+2^p x, u+2^p y, u+2^p z, in this order.  Output: pyramid.json"""
import json


def path(p, u):
    if p == 0:
        yield u
        return
    s = 1 << (p - 1)
    for d in ((0, 0, 0), (s, 0, 0), (0, s, 0), (0, 0, s)):
        yield from path(p - 1, tuple(a + b for a, b in zip(u, d)))


out = {"max": [], "counts": {}}
for n in range(1, 9):
    L = 1 << n
    S, cnt, flips = set(), [], set()
    for u in path(n, (0, 0, 0)):
        flips ^= {tuple(a % L for a in u)}
        for d in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
            S ^= {tuple((a + b) % L for a, b in zip(u, d))}
        cnt.append(len(S))
    assert cnt[-1] == 0
    # it is nontrivial: it anticommutes with sigma^z on the first... all points of a plane x = const have odd overlap
    plane = [sum(1 for u in flips if u[0] == a) % 2 for a in range(L)]
    out["max"].append([n, L, len(cnt), max(cnt)])
    if n <= 5:
        out["counts"][n] = cnt
    print(n, L, "flips", len(cnt), "largest number", max(cnt), "4n+4 =", 4 * n + 4, "odd planes", sum(plane), flush=True)
json.dump(out, open("pyramid.json", "w"))
