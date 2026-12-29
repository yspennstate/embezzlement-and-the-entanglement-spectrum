"""TikZ files for the figures and the table, from fig_data.json and the logs. Writes figs/*.tex and table.tex."""
import json
import math
import os
import re

os.makedirs("figs", exist_ok=True)
D = json.load(open("fig_data.json"))
LOG = {n: open(n + ".log", encoding="utf-8").read() for n in ("rate_check", "copies_check", "lattice_check", "pairs_check", "design_check")}
S2 = {"(0.5, 0.5)": math.log(2), "(0.7, 0.3)": -0.7 * math.log(0.7) - 0.3 * math.log(0.3),
      "(0.5, 0.3, 0.2)": -0.5 * math.log(0.5) - 0.3 * math.log(0.3) - 0.2 * math.log(0.2)}
MU = list(S2)


class Plot:
    def __init__(s, x0, x1, y0, y1, w=9.0, h=5.0):
        s.b = (x0, x1, y0, y1, w, h); s.o = []

    def p(s, x, y):
        x0, x1, y0, y1, w, h = s.b
        return "(%.3f,%.3f)" % ((x - x0) / (x1 - x0) * w, (y - y0) / (y1 - y0) * h)

    def ticks(s, xs, ys, xl, yl, off=1.05):
        w, h = s.b[4:]
        for x, t in xs: s.o.append(r"\draw %s -- +(0,0.1); \node[below] at %s {%s};" % (s.p(x, s.b[2]), s.p(x, s.b[2]), t))
        for y, t in ys: s.o.append(r"\draw %s -- +(0.1,0); \node[left] at %s {%s};" % (s.p(s.b[0], y), s.p(s.b[0], y), t))
        s.o.append(r"\node[below] at (%.2f,-0.5) {%s};" % (w / 2, xl)); s.o.append(r"\node[rotate=90] at (-%.2f,%.2f) {%s};" % (off, h / 2, yl))

    def line(s, pts, st="thick"):
        s.o.append(r"\begin{scope}\clip (0,0) rectangle (%.2f,%.2f);" % s.b[4:]); s.o.append(r"\draw[%s] %s;" % (st, " -- ".join(s.p(*q) for q in pts))); s.o.append(r"\end{scope}")

    def marks(s, pts, m, fill="white"):
        for q in pts:
            if not (s.b[0] <= q[0] <= s.b[1] and s.b[2] <= q[1] <= s.b[3]): print("outside", m, q); continue
            s.o.append({"o": r"\draw[fill=%s] %s circle (0.075);", "s": r"\draw[fill=%s] %s ++(-0.07,-0.07) rectangle +(0.14,0.14);",
                        "t": r"\draw[fill=%s] %s ++(0,0.095) -- +(-0.09,-0.16) -- +(0.09,-0.16) -- cycle;"}[m] % (fill, s.p(*q)))

    def text(s, x, y, t, a="right"): s.o.append(r"\node[%s] at %s {%s};" % (a, s.p(x, y), t))

    def save(s, name):
        open("figs/fig_" + name + ".tex", "w", newline="").write("\n".join([r"\begin{tikzpicture}[font=\small]", r"\draw (0,0) rectangle (%.2f,%.2f);" % s.b[4:]] + s.o + [r"\end{tikzpicture}"]) + "\n")


def num(xs, f="%g"): return [(x, "$" + f % x + "$") for x in xs]


def shift():
    P = Plot(0, 10, 0, 1.15, 9.0, 3.6); g = lambda m: [(i / 20, math.exp(-(i / 20 - m)**2 / 4.5)) for i in range(201)]
    P.line(g(4)); P.line(g(5.3), "thick,dashed")
    P.o.append(r"\draw[<->] %s -- %s node[midway,above] {$S$};" % (P.p(4, 1.03), P.p(5.3, 1.03))); P.o.append(r"\draw[dotted] %s -- %s; \draw[dotted] %s -- %s;" % (P.p(4, 0), P.p(4, 1.03), P.p(5.3, 0), P.p(5.3, 1.03)))
    P.o.append(r"\draw[<->] %s -- %s node[midway,below] {$\sigma$};" % (P.p(2.5, 0.607), P.p(4, 0.607)))
    P.ticks([], [], "level $-\\ln p$", "density", 0.4); P.save("shift")


def widths():
    P = Plot(0, 12, 0, 1.6, 9.0, 5.6); a = D["chain512"]["hist"]; b = D["mp"]
    P.line([(0.1 + 0.2 * i, y) for i, y in enumerate(a)]); P.line([(4.1 + 0.2 * i, y) for i, y in enumerate(b)], "thick,dashed")
    print("widths max", max(a), max(b)); P.ticks(num(range(0, 13, 2)), num((0, 0.4, 0.8, 1.2, 1.6)), "level $-\\ln p$", "density"); P.save("widths")


def rate(kind, mu):
    r = re.findall(kind + r" +(\d+) var ([\d.]+) mu " + re.escape(mu) + r" err ([\d.]+) err\*8var/S\^2 ([\d.]+) bound/err ([\d.]+)", LOG["rate_check"])
    return [(int(a), float(b), float(c), float(d), float(e)) for a, b, c, d, e in r]


def entropy():
    P = Plot(0, 13, 0, 0.3); P.marks([(r[1], r[3]) for r in D["random"]], "t")
    H = {b[0]: b[1] for b in D["blocks"]}; P.marks([(H[r[0]], r[2]) for r in rate("chain L", MU[0]) if r[0] in H], "o")
    h = -sum(x * math.log(x) for x in (0.4, 0.3, 0.2, 0.1)); P.marks([(int(n) * h, float(e)) for n, e in re.findall(r"lam \(0.4, 0.3, 0.2, 0.1\) v [\d.]+ N +(\d+) mass [\d.]+ err ([\d.]+)", LOG["copies_check"]) if int(n) * h < 13], "s")
    P.ticks(num(range(0, 13, 2)), num((0, 0.1, 0.2, 0.3)), "entropy of the shared state", "$1-F$"); P.save("entropy")


def levels():
    P = Plot(2.3, 7.1, -8, 8, 9.0, 6.0)
    for c in D["curves"]:
        if len(c) > 1: P.line(c, "gray"); P.line([(x, -y) for x, y in c], "gray")
    P.marks([q for q in D["levels"]], "o"); P.ticks(num((3, 4, 5, 6, 7)), num((-8, -4, 0, 4, 8)), "$\\ln(2\\ell)$", "$\\varepsilon_k$"); P.save("levels")


def phases():
    q = D["phases"]; P = Plot(0, 30, 0, 12)
    for n, st in (("two", "thick,gray"), ("chain", "thick"), ("cft", "thick,dashed"), ("four", "thick,dotted")): P.line([(x, min(y, 14)) for x, y in zip(q["theta"], q[n])], st)
    print("phases: N", q["N_two"], q["N_four"], "max chain", max(q["chain"]), "max cft", max(q["cft"]), "max four", max(q["four"]))
    P.ticks(num(range(0, 31, 5)), num(range(0, 13, 3)), "$\\theta$", "$-\\ln|Z(1+i\\theta)|$"); P.save("phases")


def table():
    a = [rate("chain L", m) for m in MU]; b = [rate("equal spacing W", m) for m in MU]; out = []
    A = {r[0]: i for i, r in enumerate(a[0])}; Ls = (4, 16, 64, 128, 256, 512, 1024); Ws = [r[0] for r in b[0]][:7]
    for L, W in zip(Ls, Ws):
        i = A[L]; j = [r[0] for r in b[0]].index(W)
        out.append("%d & %.3f & %.3f & %.3f & %.3f & %d & %.3f & %.3f & %.3f\\\\" % (L, a[0][i][1], a[0][i][3], a[1][i][3], a[2][i][3], 2 * W, b[0][j][3], b[1][j][3], b[2][j][3]))
    open("table.tex", "w", newline="").write("\n".join(out)); print("\n".join(out))


def ratio():
    lx = lambda v: math.log10(v); P = Plot(-0.1, 2.1, 0.8, 2.0)
    P.line([(-0.1, 1), (2.1, 1)], "dashed")
    for m, s in zip(MU, "ost"):
        P.marks([(lx(r[1]), r[3]) for r in rate("equal spacing W", m)], s, "black"); P.marks([(lx(r[1]), r[3]) for r in rate("chain L", m)], s)
    P.ticks([(0, "$1$"), (1, "$10$"), (2, "$100$")] , num((0.8, 1, 1.2, 1.4, 1.6, 1.8, 2)), "$\\sigma^2$", "$(1-F)\\,8\\sigma^2/S^2$"); P.save("ratio")


def pairing():
    q = D["pairing"]; P = Plot(-0.45, 0.45, -0.4, 0.4); s = S2[MU[0]]
    P.line([(-0.45, 0.45 * s), (0.45, -0.45 * s)]); P.marks([(x, y) for x, y, _ in q["pts"]], "o")
    P.ticks(num((-0.4, -0.2, 0, 0.2, 0.4)), num((-0.4, -0.2, 0, 0.2, 0.4)), "$(t-t(0))/\\sigma^2$", "$\\delta_r$"); P.save("pairing")


def copies():
    P = Plot(0.6, 3.1, 0.9, 1.8); P.line([(0.6, 1), (3.1, 1)], "dashed")
    for lam, s in (("(0.4, 0.3, 0.2, 0.1)", "o"), ("(0.55, 0.25, 0.13, 0.07)", "s"), ("(0.6, 0.3, 0.1)", "t")):
        r = re.findall("lam " + re.escape(lam) + r" v [\d.]+ N +(\d+) mass [\d.]+ err [\d.]+ err\*8Nv/S\^2 ([\d.]+)", LOG["copies_check"]); P.marks([(math.log10(int(n)), float(y)) for n, y in r], s)
    P.ticks([(1, "$10$"), (2, "$100$"), (3, "$1000$")], num((1, 1.2, 1.4, 1.6, 1.8)), "$N$", "$(1-F)\\,8Nv/S^2$"); P.save("copies")


def lattice():
    P = Plot(0.6, 3.6, -3.4, -0.6); L = LOG["lattice_check"].split("two levels"); lg = math.log10
    r1 = [(lg(int(n)), lg(float(e))) for n, e in re.findall(r"N +(\d+) err ([\d.]+) err\*sqrt", L[1])]; r2 = [(lg(int(n)), lg(float(e))) for n, e in re.findall(r"N +(\d+) err ([\d.]+) bound", L[2])]
    r3 = re.findall(r"lam \(0.4, 0.3, 0.2, 0.1\) v ([\d.]+) N +(\d+) mass [\d.]+ err ([\d.]+)", LOG["copies_check"]); v = float(r3[0][0]); h = math.log(4)
    c = h * math.tanh(h / 4) / math.sqrt(2 * math.pi * 0.16 * h * h); s = S2[MU[0]]
    P.line([(0.6, lg(c) - 0.3), (3.6, lg(c) - 1.8)]); P.line([(0.6, lg(s * s / 8 / v) - 0.6), (3.6, lg(s * s / 8 / v) - 3.6)])
    P.marks(r1, "o"); P.marks(r2, "s"); P.marks([(lg(int(n)), lg(float(e))) for _, n, e in r3], "t")
    P.ticks([(1, "$10$"), (2, "$100$"), (3, "$1000$")], [(-1, "$10^{-1}$"), (-2, "$10^{-2}$"), (-3, "$10^{-3}$")], "$N$", "$1-F$"); P.save("lattice"); print("lattice constant", c)


def pairs():
    r = [tuple(map(float, x)) for x in re.findall(r"pairs +(\d+) three: err ([\d.]+) var ([\d.]+) S\^2/\(8var\) ([\d.]+) bound ([\d.]+) \| one angle: err ([\d.]+) \| one free bell pair per copy: err ([\d.]+)", LOG["pairs_check"])]
    g = re.findall(r"pairs +(\d+) best g ([\d.]+) err ([\d.]+) var ([\d.]+) weights ([\d. ]+)", LOG["design_check"]); s2 = S2[MU[0]]**2 / 8
    P = Plot(0, 22, 0, 0.32); P.line([(x / 4, s2 / 0.43923 / (x / 4)) for x in range(3, 89)])
    P.marks([(x[0], x[1]) for x in r], "o"); P.marks([(x[0], x[5]) for x in r], "s"); P.marks([(n, 1 - math.sqrt(0.5)) for n in range(3, 22, 3)], "t"); P.marks([(int(x[0]), float(x[2])) for x in g], "o", "black")
    P.ticks(num(range(0, 22, 3)), num((0, 0.1, 0.2, 0.3)), "number of pairs", "$1-F$"); P.save("pairs")
    out = []
    for n, gg, e, v, w in g:
        w = w.split(); w = ", ".join(w) if len(w) <= 6 else ", ".join(w[:3]) + ", $\\dots$, " + w[-1]
        out.append("%s & %s & %.4f & %.4f & %s\\\\" % (n, gg, float(e), s2 / float(v), w))
    open("design.tex", "w", newline="").write("\n".join(out)); print("\n".join(out))


def number():
    P = Plot(0.2, 1.0, 0, 0.065); s = S2[MU[1]]; nv = {b[0]: b[3] for b in D["blocks"]}; r = [(nv[x[0]], x[2]) for x in rate("chain L", MU[1]) if x[0] in nv]
    P.line([(x / 100, 3 * s * s / (8 * math.pi**2 * x / 100)) for x in range(20, 101)]); P.marks(r, "o"); print("number", r)
    P.ticks(num((0.2, 0.4, 0.6, 0.8, 1)), num((0, 0.02, 0.04, 0.06)), "variance of the particle number", "$1-F$"); P.save("number")


for f in (shift, widths, entropy, levels, phases, table, ratio, pairing, copies, lattice, pairs, number): f()
print("exit 0")
