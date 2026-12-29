"""N copies of a shared state with squared Schmidt coefficients lam: best overlap for a target mu, exact counts."""
import math, sys
import numpy as np
from itertools import product


def spectrum(lam, N):
    k = len(lam); lg = np.array([math.lgamma(i + 1) for i in range(N + 1)]); L = [math.log(x) for x in lam]
    if k == 2:
        a = np.arange(N + 1); parts = [a, N - a]
    elif k == 3:
        a, b = np.meshgrid(np.arange(N + 1), np.arange(N + 1), indexing="ij"); s = a + b <= N; a, b = a[s], b[s]; parts = [a, b, N - a - b]
    else:
        a, b, c = np.meshgrid(*[np.arange(N + 1)] * 3, indexing="ij"); s = a + b + c <= N; a, b, c = a[s], b[s], c[s]; parts = [a, b, c, N - a - b - c]
    logc = lg[N] - sum(lg[x] for x in parts); t = -sum(x * l for x, l in zip(parts, L))
    keep = logc - t > -40; t, logc = t[keep], logc[keep]
    o = np.argsort(t, kind="stable"); return t[o], logc[o]


def overlap(t, logc, mu):
    c = np.array([-math.log(x) for x in mu]); t0 = t[0]; s0 = float(np.max(logc - 0)); 
    tq = np.concatenate([t + x for x in c]); lq = np.concatenate([logc] * len(c)); o = np.argsort(tq, kind="stable"); tq, lq = tq[o], lq[o]
    # counts scaled by e^-s0
    Np = np.cumsum(np.exp(logc - s0)); Nq = np.cumsum(np.exp(lq - s0))
    cuts = np.union1d(Np, Nq); cuts = cuts[cuts <= min(Np[-1], Nq[-1])]; left = np.concatenate([[0.0], cuts[:-1]])
    a = t[np.minimum(np.searchsorted(Np, cuts), len(t) - 1)]; b = tq[np.minimum(np.searchsorted(Nq, cuts), len(tq) - 1)]
    return float(np.sum(np.exp(np.log(np.maximum(cuts - left, 1e-300)) + s0 - (a + b) / 2)))


if __name__ == "__main__":
    mu = (0.5, 0.5); S = math.log(2)
    for lam, Ns in (((0.4, 0.3, 0.2, 0.1), (5, 10, 20, 40, 80, 120)), ((0.55, 0.25, 0.13, 0.07), (5, 10, 20, 40, 80, 120)),
                    ((0.6, 0.3, 0.1), (5, 10, 20, 40, 80, 160, 320, 640, 1000)), ((0.7, 0.3), (10, 40, 160, 640))):
        h = -sum(x * math.log(x) for x in lam); v = sum(x * math.log(x)**2 for x in lam) - h * h
        for N in Ns:
            t, lc = spectrum(lam, N); e = 1 - overlap(t, lc, mu)
            print("lam %s v %.4f N %4d mass %.6f err %.6f err*8Nv/S^2 %.4f" % (lam, v, N, np.exp(lc - t).sum(), e, e * 8 * N * v / S**2)); sys.stdout.flush()
    print("exit 0")
