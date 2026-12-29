"""Writes the data figures as pgfplots files from the output of the other programs.

    python figures.py OUTDIR
"""
import json
import math
import os
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
STYLES = ["blue!75!black,mark=*", "red!80!black,mark=square*", "green!45!black,mark=triangle*",
          "orange!90!black,mark=diamond*", "violet,mark=o"]


def plot(name, opts, curves, width="0.72", height="0.38"):
    """curves: list of (style, points, legend); a legend None is left out"""
    s = ["\\begin{tikzpicture}",
         "\\begin{axis}[width=%s\\textwidth,height=%s\\textwidth," % (width, height) + opts
         + ",tick label style={font=\\small},label style={font=\\small},"
           "legend style={font=\\small,draw=none,fill=none},legend cell align=left]"]
    for st, pts, leg in curves:
        s.append("\\addplot[%s,mark size=1.5pt,thick%s] coordinates {%s};"
                 % (st, "" if leg else ",forget plot", " ".join("(%.6g,%.6g)" % q for q in pts)))
        if leg:
            s.append("\\addlegendentry{%s}" % leg)
    s += ["\\end{axis}", "\\end{tikzpicture}"]
    open(os.path.join(OUT, name + ".tex"), "w", newline="\n").write("\n".join(s) + "\n")


def cubic():
    st = json.load(open("cubic_algebra.json"))["strings"]
    r = [x[0] for x in st]
    plot("strings", "xlabel={$\\rho$},ylabel={displacement},xtick={1,2,3,4},ymin=-1,legend pos=north west",
         [(STYLES[0] + ",only marks", [(x[0], x[2]) for x in st], "longest string found"),
          ("black,dashed,mark=none", [(x, 3 * (x - 1)) for x in r], "$3(\\rho-1)$"),
          ("red!80!black,dotted,mark=none", [(x, 15 * x) for x in r], "$15\\rho$")])
    p = json.load(open("pyramid.json"))
    c = p["counts"]["4"]
    plot("pyramid", "xlabel={number of flips},ylabel={violated checks},ymin=0,ymax=11,xmin=0,xmax=%d" % len(c),
         [("blue!75!black,mark=none,const plot", list(enumerate([0] + c)), None)], width="0.9", height="0.36")
    m = p["max"]
    plot("maxima", "xmode=log,log basis x=2,xlabel={$L$},ylabel={violated checks},ymin=0,legend pos=north west",
         [(STYLES[0] + ",only marks", [(x[1], x[3]) for x in m], "largest number on the path"),
          ("black,dashed,mark=none", [(x[1], 4 + 4 * x[0]) for x in m], "$4+4\\log_2L$"),
          ("red!80!black,dotted,mark=none", [(x[1], 2 + 2 * x[0]) for x in m], "$2+2\\log_2L$"),
          ("green!45!black,const plot,mark=none",
           [(2 ** (i / 20), max(0, math.floor(math.log10(2 ** (i / 20) / 3) + 1e-12))) for i in range(20, 161)],
           "$\\lfloor\\log_{10}(L/3)\\rfloor$")])


def boundary():
    d = json.load(open("dressed.json"))
    cur = []
    for h, st in ((0.0, "black"), (0.2, "blue!75!black"), (0.4, "red!80!black")):
        rows = [x for x in d if x[0] == h]
        if h == 0:
            cur.append((st + ",mark=none", [(x[1], x[2]) for x in rows], "$h=0$"))
        else:
            cur.append((st + ",mark=square*,only marks", [(x[1], x[2]) for x in rows], "$h=%g$, checks $g_s$" % h))
            cur.append((st + ",mark=*,only marks", [(x[1], x[3]) for x in rows], "$h=%g$, dressed checks" % h))
    plot("boundary", "ymode=log,xlabel={$\\beta$},ylabel={probability of $B_1$},ymax=2,ymin=1e-15,"
                     "legend pos=outer north east", cur, width="0.66", height="0.46")


def rates():
    d = {}
    for l in open("rates.txt"):
        w = l.split()
        d.setdefault((w[0], float(w[2])), []).append((float(w[4]), float(w[6])))
    z = json.load(open("zero_temp.json"))
    for name in ("toric", "ising"):
        hs = sorted(h for n, h in d if n == name)
        cur = [(STYLES[i], sorted(d[name, h]), "$h=%g$" % h) for i, h in enumerate(hs)]
        if name == "toric":
            for i, h in enumerate(hs):
                if h:
                    r = z["toric %g" % h][0]
                    cur.append((STYLES[i].split(",")[0] + ",dashed,mark=none", [(2, r), (8, r)], None))
        plot("rate_" + name, "ymode=log,xlabel={$\\beta$},ylabel={$\\gamma$},legend pos=outer north east", cur, width="0.66", height="0.38")
    cur = []
    hs = sorted(h for n, h in d if n == "ising")
    for i, h in enumerate(hs):
        p = sorted(d["ising", h])
        s = [((a[0] + b[0]) / 2, math.log(a[1] / b[1]) / (b[0] - a[0])) for a, b in zip(p, p[1:])]
        cur.append((STYLES[i], s, "$h=%g$" % h))
        print(h, [(round(x, 3), round(y, 3)) for x, y in s])
    cur.append(("black,dashed,mark=none", [(0.5, 8), (2.5, 8)], "$\\Delta_1=8$"))
    plot("slope_ising", "xlabel={$\\beta$},ylabel={$-\\frac{d}{d\\beta}\\log\\gamma$},legend pos=outer north east", cur, width="0.66", height="0.38")


cubic()
boundary()
rates()
