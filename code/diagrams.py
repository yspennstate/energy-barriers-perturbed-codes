"""Writes the diagrams of the paper as TikZ files (no data): figs/region, see, traj, setA, cube, worldlines."""
import os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figs")


def put(name, lines, opt=""):
    with open(os.path.join(D, name + ".tex"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\\begin{tikzpicture}[" + opt + "]\n" + "\n".join(lines) + "\n\\end{tikzpicture}\n")


# region with a hole
L = []
for ox, part in ((0, "a"), (7.2, "b")):
    L.append(r"\begin{scope}[xshift=%scm]" % ox)
    ring = [(x, y) for x in range(1, 6) for y in range(1, 6) if not (x == 3 and y == 3)]
    if part == "b":
        L.append(r"\fill[black!7] (0.15,0.15) rectangle (6.85,6.85);")
    for x, y in ring:
        L.append(r"\fill[black!18] (%s,%s) rectangle (%s,%s);" % (x, y, x + 1, y + 1))
    L.append(r"\draw[black!45,thin] (0,0) grid (7,7);")
    if part == "a":
        L.append(r"\draw[pattern=north east lines] (4,1) rectangle (5,2);")
        L.append(r"\draw[pattern=north east lines] (1,4) rectangle (2,5);")
        L.append(r"\draw[dashed,thick] (5,5) rectangle (6,6);")
        L.append(r"\draw[dashed,thick] (6,3) rectangle (7,4);")
        L.append(r"\node[fill=white,inner sep=1.5pt] at (2.5,2.5) {$R$};")
    else:
        L.append(r"\draw[line width=1.6pt] (2,2) rectangle (5,5);")
        L.append(r"\fill (3.5,3.5) circle (4pt);")
        L.append(r"\node[fill=white,inner sep=1.5pt] at (4.5,5.5) {$g$};")
        L.append(r"\node[fill=white,inner sep=1.5pt] at (0.6,0.6) {$\overline R$};")
    L.append(r"\node at (3.5,-0.7) {(%s)};" % part)
    L.append(r"\end{scope}")
L = [l.replace("xshift=7.2cm", "xshift=9cm") for l in L]
put("region", L, "scale=0.62")

# a term sees an excitation
L = [r"\draw[fill=black!10,rounded corners=6pt] (0,0) rectangle (4.6,2.6);",
     r"\node at (0.5,2.2) {$T$};",
     r"\draw[rounded corners=6pt,dashed] (2.55,-0.75) rectangle (6.6,1.75);",
     r"\draw[fill=black!25,fill opacity=.6,rounded corners=4pt] (3.7,0.1) rectangle (5.4,0.95);",
     r"\node at (5.0,0.5) {$R$};", r"\node at (6.2,-0.4) {$\overline R$};"]
for x, y in ((0.8, 1.2), (2.0, 0.6), (3.05, 1.35), (2.2, 2.0)):
    L.append(r"\fill (%s,%s) circle (2.6pt);" % (x, y))
L += [r"\draw[rounded corners=4pt,fill=black!25,fill opacity=.6] (7.6,1.2) rectangle (9.0,2.1);", r"\node at (8.3,1.65) {$R'$};",
      r"\draw[rounded corners=6pt,dashed] (7.0,0.5) rectangle (9.7,2.7);",
      r"\node[align=left] at (8.6,0.0) {$D_{R'}t_T\psi_0=0$};"]
put("see", L)

# trajectories
L = [r"\draw[-{Latex}] (0,0) -- (10.6,0) node[below] {$t$};", r"\draw[-{Latex}] (0,0) -- (0,4.3) node[left] {$|c(t)|$};",
     r"\draw[densely dotted] (0,1.75) node[left] {$m$} -- (10,1.75);", r"\draw (10,0.1) -- (10,-0.1) node[below] {$\beta$};",
     r"\node[below] at (0,-0.05) {$0$};"]


def steps(pts, style):
    s = r"\draw[%s] (%s,%s)" % (style, pts[0][0], pts[0][1])
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        s += " -- (%s,%s) -- (%s,%s)" % (x1, y0, x1, y1)
    return s + ";"


L.append(steps([(0, 3.0), (1.2, 3.5), (2.1, 3.0), (3.4, 2.5), (4.4, 3.0), (5.5, 2.5), (6.6, 2.0), (7.7, 2.5), (8.8, 3.0), (10, 3.0)], "very thick"))
L.append(steps([(0, 2.55), (0.9, 2.05), (1.7, 1.55), (2.6, 1.05), (3.9, 0.55), (6.1, 1.05), (7.2, 1.55), (8.2, 2.05), (9.3, 2.55), (10, 2.55)], "very thick,dashed"))
put("traj", L)

# the set A
L = [r"\draw[thick,black!60] (-5.6,-2.7) rectangle (6.4,2.7);",
     r"\draw[line width=7pt,black!18] plot[smooth cycle] coordinates {(-4.6,0) (-3.6,1.5) (-1.8,1.7) (-0.4,1.2) (0.3,0) (-0.6,-1.4) (-2.4,-1.8) (-4.0,-1.4)};",
     r"\draw[thick] plot[smooth cycle] coordinates {(-4.6,0) (-3.6,1.5) (-1.8,1.7) (-0.4,1.2) (0.3,0) (-0.6,-1.4) (-2.4,-1.8) (-4.0,-1.4)};",
     r"\node at (-2.3,1.25) {$\theta=1$};", r"\node at (-1.0,-0.95) {$A$};", r"\node[below left] at (-2.55,0) {$0$};", r"\node at (0.95,1.35) {$B_r$};",
     r"\draw[thin] (0.72,1.2) -- (0.02,0.85);"]
A = [(-2.5, 0), (-3.2, 0.5), (-1.9, 0.55), (-1.6, -0.35), (-2.9, -0.8), (-1.0, 0.25), (-3.6, -0.3), (-2.0, -1.05)]
for x, y in A:
    L.append(r"\draw[fill=white] (%s,%s) circle (2.6pt);" % (x, y))
for a, b in ((0, 1), (0, 2), (0, 3), (0, 4), (3, 5), (1, 6), (3, 7)):
    L.insert(3, r"\draw[thin,black!55] (%s,%s) -- (%s,%s);" % (A[a] + A[b]))
O = [(3.6, 0.7), (4.3, 1.3), (4.6, 0.3), (3.9, -0.4), (5.0, -0.8)]
for a, b in ((0, 1), (0, 2), (0, 3), (3, 4)):
    L.append(r"\draw[thin,black!55] (%s,%s) -- (%s,%s);" % (O[a] + O[b]))
for x, y in O:
    L.append(r"\draw[fill=white] (%s,%s) circle (2.6pt);" % (x, y))
L += [r"\fill (0.3,0) circle (2.4pt);", r"\node[right] at (0.38,0.1) {$c$};", r"\node at (4.3,-1.7) {$\theta=0$};",
      r"\draw[{Latex}-{Latex},thin] (0.75,-0.28) -- (3.5,-0.42) node[midway,below] {$>q-r$};"]
put("setA", L)

# the two checks
V = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (1, 1, 1)]
f, g = {(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)}, {(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)}
inv = lambda s: {tuple(1 - a for a in v) for v in s}
L = []
P = lambda v: (2.6 * v[0] + 1.25 * v[1], 2.6 * v[2] + 0.95 * v[1])
for k, (first, second, s, name) in enumerate(((f, g, "x", "$X(f,g)$"), (inv(g), inv(f), "z", r"$Z(\bar g,\bar f)$, translated"))):
    L.append(r"\begin{scope}[xshift=%scm]" % (6.6 * k))
    for u in V:
        for d in range(3):
            if u[d] == 0:
                w = tuple(1 if i == d else a for i, a in enumerate(u))
                hid = (u[1] == 1 and u[0] == 0 and d == 2) or (u[1] == 1 and u[2] == 0 and d == 0) or (d == 1 and u[0] == 0 and u[2] == 0)
                L.append(r"\draw[%s] (%.2f,%.2f) -- (%.2f,%.2f);" % (("dashed,black!50" if hid else "black!70",) + P(u) + P(w)))
    for u in V:
        t = "".join((r"\sigma^%s" % s if u in q else "1") + ("\\," if q is first else "") for q in (first, second))
        L.append(r"\node[fill=white,inner sep=1.5pt,font=\small] at (%.2f,%.2f) {$%s$};" % (P(u) + (t,)))
    L.append(r"\node at (1.9,-0.75) {%s};" % name)
    L.append(r"\end{scope}")
L.append(r"\begin{scope}[shift={(-2.6,0.2)}]\draw[-{Latex}] (0,0) -- (0.8,0) node[right] {$x$};\draw[-{Latex}] (0,0) -- (0.5,0.38) node[right] {$y$};\draw[-{Latex}] (0,0) -- (0,0.8) node[left] {$z$};\end{scope}")
put("cube", L)

# world lines
L = [r"\draw[-{Latex}] (-0.7,0.1) -- (-0.7,5.6) node[left] {$i$};"]
for y, n in ((0.3, "$S'$"), (5.2, "$S''$")):
    L.append(r"\draw[black!40] (0,%s) -- (12,%s);" % (y, y))
    L.append(r"\node[right] at (12.05,%s) {%s};" % (y, n))
for x in (1.0, 1.7, 2.3, 7.4, 8.0, 8.8):
    L.append(r"\fill (%s,0.18) rectangle (%s,0.42);" % (x, x + 0.3))
for x in (1.4, 2.0, 2.9, 7.2, 8.3, 8.8):
    L.append(r"\fill (%s,5.08) rectangle (%s,5.32);" % (x, x + 0.3))
c1 = [1.6, 1.8, 1.5, 1.7, 1.9, 1.7]
c2 = [7.9, 8.1, 8.3, 8.0, 7.8, 8.0]
for i in range(6):
    y = 1.0 + 0.7 * i
    L.append(r"\draw[black!15] (0,%.2f) -- (12,%.2f);" % (y, y))
    for c in (c1, c2):
        L.append(r"\fill (%.2f,%.2f) rectangle (%.2f,%.2f);" % (c[i], y - .13, c[i] + .6, y + .13))
n1 = {1: 4.2, 2: 4.6, 3: 4.9, 4: 4.5}
n2 = {0: 10.6, 1: 10.3, 2: 10.7}
n3 = {3: 6.0, 4: 5.9, 5: 6.2}
n3 = {k: v + 4.4 for k, v in {4: 6.0, 5: 5.8}.items()}
for n in (n1, n2, n3):
    for i, x in n.items():
        y = 1.0 + 0.7 * i
        L.append(r"\draw[fill=white] (%.2f,%.2f) rectangle (%.2f,%.2f);" % (x, y - .13, x + .6, y + .13))
L.append(r"\draw[{Latex}-{Latex},thin] (2.55,3.8) -- (4.45,3.8) node[midway,above] {$>8\xi$};")
put("worldlines", L)
print("done")
