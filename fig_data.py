"""Numbers for the figures that are not in the logs of rate_check.py, copies_check.py and lattice_check.py.

Output: fig_data.json. Seed 20261225 for the random states.
"""
import cmath
import json
import os
import math
import numpy as np
from copies_check import spectrum
from rate_check import chain, law

OUT = {}
LN2 = math.log(2)


def arggamma(y):
    """arg Gamma(1/2 + i y), continuous, 0 at y = 0: shift by 12 and Stirling's series"""
    z = complex(12.5, y); g = (z - 0.5) * cmath.log(z) - z + 1 / (12 * z) - 1 / (360 * z**3) + 1 / (1260 * z**5)
    return g.imag - sum(math.atan(y / (k + 0.5)) for k in range(12))


def sorted_error(p, mu):
    """1 - sum sqrt(p_r q_r) for a finite spectrum p"""
    p = np.sort(p)[::-1]; q = np.sort(np.concatenate([p * m for m in mu]))[::-1][:len(p)]
    return 1 - float(np.sum(np.sqrt(p * q)))


def levels():
    """levels of a half filled block against ln(2 l), and the zeros of cos Psi"""
    pts, curves = [], []
    for L in (6, 10, 16, 26, 42, 68, 110, 180, 290, 470):
        for e in chain(L):
            if abs(e) < 8: pts.append((math.log(2 * L), float(e)))
    # for half filling and even l the zeros are Psi - k_F l = pi (m + 1/2) up to the parity of l / 2; both parities give the same set
    for m in range(7):
        c = []
        for i in range(41):
            y = 2.3 + i * 0.12; lo, hi = 0.0, 40.0
            f = lambda x: x / math.pi * y - 2 * arggamma(x / (2 * math.pi)) - math.pi * (m + 0.5)
            for _ in range(50):
                mid = (lo + hi) / 2
                if f(mid) < 0: lo = mid
                else: hi = mid
            if lo < 8: c.append((y, lo))
        curves.append(c)
    OUT["levels"] = pts; OUT["curves"] = curves


def phases():
    """-ln |Z(1 + i theta)| for a block of 512 sites, the conformal spectrum with the same variance, and copies"""
    th = np.linspace(0, 30, 601); res = {}
    e = chain(512); e = np.abs(e[np.abs(e) < 34])
    var = float(np.sum(e**2 * np.exp(-e) / (1 + np.exp(-e))**2)); W = 6 * var
    k = np.arange(200) + 0.5; g = 2 * math.pi**2 / W * np.concatenate([k, k]); g = g[g < 34]
    for name, lev in (("chain", e), ("cft", g)):
        res[name] = [float(-np.sum(np.log(np.abs(1 + np.exp(-(1 + 1j * t) * lev)) / (1 + np.exp(-lev))))) for t in th]
    for name, lam in (("four", (0.4, 0.3, 0.2, 0.1)), ("two", (0.8, 0.2))):
        l = -np.log(lam); v = float(np.dot(lam, l**2) - np.dot(lam, l)**2); N = round(var / v)
        res[name] = [float(-N * math.log(max(1e-9, abs(np.sum(np.array(lam) * np.exp(-1j * t * l)))))) for t in th]; res["N_" + name] = N
    OUT["phases"] = {"theta": th.tolist(), "var": var, "W": W, **res}


def pairing():
    """shift delta_r of the r-th level against (t_r - mean)/variance for copies of (.4,.3,.2,.1), target (1/2,1/2)"""
    lam = (0.4, 0.3, 0.2, 0.1); N = 60; h = -sum(x * math.log(x) for x in lam); v = sum(x * math.log(x)**2 for x in lam) - h * h
    t, lc = spectrum(lam, N); s0 = lc.max(); Np = np.cumsum(np.exp(lc - s0)); tq = np.concatenate([t + LN2, t + LN2]); lq = np.concatenate([lc, lc])
    o = np.argsort(tq, kind="stable"); tq, lq = tq[o], lq[o]; Nq = np.cumsum(np.exp(lq - s0))
    cut = np.union1d(Np, Nq); cut = cut[cut <= Np[-1]]; mass = np.diff(np.concatenate([[0.0], cut]))
    a = t[np.minimum(np.searchsorted(Np, cut), len(t) - 1)]; b = tq[np.minimum(np.searchsorted(Nq, cut), len(tq) - 1)]
    x = (a - N * h) / (N * v); w = mass * np.exp(-(a - a[0])); pts = []
    edges = np.linspace(-0.45, 0.45, 37)
    for i in range(36):
        s = (x >= edges[i]) & (x < edges[i + 1])
        if w[s].sum() > 0:
            d = (b - a)[s]; m = float(np.average(d, weights=w[s])); pts.append((float((edges[i] + edges[i + 1]) / 2), m, float(math.sqrt(np.average((d - m)**2, weights=w[s])))))
    OUT["pairing"] = {"pts": pts, "N": N, "sigma2": N * v}


def random_states():
    """error of random states of two systems of dimension n for the target (1/2,1/2), with the entropy and the variance"""
    rng = np.random.default_rng(20261225); res = []
    for n, rep in ((4, 200), (8, 200), (16, 100), (32, 50), (64, 20), (128, 10), (256, 4), (512, 2)):
        E, H, V = [], [], []
        for _ in range(rep):
            g = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); p = np.linalg.svd(g, compute_uv=False)**2; p /= p.sum()
            l = -np.log(np.maximum(p, 1e-300)); m = float(p @ l); E.append(sorted_error(p, (0.5, 0.5))); H.append(m); V.append(float(p @ (l - m)**2))
        res.append((n, float(np.mean(H)), float(np.mean(V)), float(np.mean(E)), float(np.min(E)), float(np.max(E))))
        if n == 512: OUT["mp"] = [float(x) for x in np.histogram(l, bins=60, range=(4, 16), weights=p)[0] * 5]
    OUT["random"] = res


def widths():
    """distribution of the levels: block of 512 sites, copies of (.4,.3,.2,.1), as densities on a grid of width 0.2"""
    t, m, mean, var = law(chain(512), 0.002); OUT["chain512"] = {"mean": mean, "var": var, "hist": [float(x) for x in np.histogram(t, bins=60, range=(0, 12), weights=m)[0] * 5]}
    lam = (0.4, 0.3, 0.2, 0.1); N = 12; t, lc = spectrum(lam, N); w = np.exp(lc - t)
    OUT["copies12"] = {"hist": [float(x) for x in np.histogram(t, bins=60, range=(8, 26), weights=w)[0] / 0.3], "N": N}


def entropies():
    """entropy and variance of blocks for the entropy axis, and the variance of the particle number"""
    res = []
    for L in (4, 8, 16, 32, 64, 128, 256, 512):
        e = chain(L); e = np.abs(e[np.abs(e) < 34]); f = np.exp(-e) / (1 + np.exp(-e))
        res.append((L, float(np.sum(np.log1p(np.exp(-e)) + e * f)), float(np.sum(e**2 * f * (1 - f))), float(np.sum(f * (1 - f)))))
    OUT["blocks"] = res


if __name__ == "__main__":
    if os.path.exists("fig_data.json"): OUT.update(json.load(open("fig_data.json")))
    for f, key in ((levels, "levels"), (phases, "phases"), (entropies, "blocks"), (widths, "chain512"), (pairing, "pairing"), (random_states, "random")):
        if key not in OUT:
            f(); json.dump(OUT, open("fig_data.json", "w"))
        print(f.__name__, "done", flush=True)
    for r in OUT["random"]: print("random n %d H %.3f var %.3f err %.4f min %.4f max %.4f" % r)
    for r in OUT["blocks"]: print("block %d H %.4f var %.4f numbervar %.4f ratio %.4f" % (r + (r[2] / r[3] / (math.pi**2 / 3),)))
    print("pairing", OUT["pairing"]["sigma2"], OUT["pairing"]["pts"][16:20]); print("phases var", OUT["phases"]["var"], "N four", OUT["phases"]["N_four"], "N two", OUT["phases"]["N_two"])
    print("exit 0")
