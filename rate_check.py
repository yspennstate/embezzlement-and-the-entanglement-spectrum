"""Best overlap F(xi) = sum_r sqrt(p_r q_r) for given shared states xi (p sorted, q = p x mu sorted).

States: a block of L sites of the free fermion chain (XX chain, half filling), and the model with
equally spaced single particle levels eps_k = (k + 1/2) pi^2 / W.
Compared with the lower bound of the theorem and with S^2 / (8 Var).
"""
import math
import sys
import numpy as np

H = 0.001


def law(eps, h=H):
    """probability mass of -ln p on a grid, for independent modes with occupation 1/(1+e^eps)"""
    eps = np.abs(np.asarray(eps, float)); eps = eps[eps < 34]
    base = float(np.sum(np.log1p(np.exp(-eps))))
    var = float(np.sum(eps**2 * np.exp(-eps) / (1 + np.exp(-eps))**2))
    mean = base + float(np.sum(eps * np.exp(-eps) / (1 + np.exp(-eps))))
    top = int((mean - base + 14 * math.sqrt(var) + 40) / h)
    m = np.zeros(top); m[0] = 1.0
    for e in eps:
        f = math.exp(-e) / (1 + math.exp(-e)); k = int(e / h); r = e / h - k
        new = m * (1 - f)
        if k + 1 < top:
            if k > 0:
                new[k:] += f * (1 - r) * m[:-k]
            else:
                new += f * (1 - r) * m
            new[k + 1:] += f * r * m[:-(k + 1)]
        m = new
    t = base + h * np.arange(top)
    return t, m, mean, var


def overlap(t, m, mu, h=H):
    """sum_r sqrt(p_r q_r) for sorted p and q = p x mu, from the masses on the grid"""
    top = len(t); mq = np.zeros(top + int(max(-math.log(x) for x in mu) / h) + 2)
    for x in mu:
        c = -math.log(x) / h; k = int(c); r = c - k
        mq[k:k + top] += x * (1 - r) * m; mq[k + 1:k + 1 + top] += x * r * m
    tq = t[0] + h * np.arange(len(mq))
    ip = m > 0; iq = mq > 0
    tp, mp = t[ip], m[ip]; tq, mq = tq[iq], mq[iq]
    Np = np.cumsum(mp * np.exp(tp - t[0])); Nq = np.cumsum(mq * np.exp(tq - t[0]))
    cuts = np.union1d(Np, Nq); cuts = cuts[cuts <= min(Np[-1], Nq[-1])]
    left = np.concatenate([[0.0], cuts[:-1]])
    a = tp[np.minimum(np.searchsorted(Np, cuts, side="left"), len(tp) - 1)]
    b = tq[np.minimum(np.searchsorted(Nq, cuts, side="left"), len(tq) - 1)]
    return float(np.sum((cuts - left) * np.exp(-(a + b) / 2 + t[0])))


def lattice_law(W):
    """entanglement levels of the strip model: modes eps_k = (2k+1) d, d = pi^2/(2W), each twice.
    The many-body levels lie exactly on the lattice base + j d; returns their masses without binning."""
    d = math.pi**2 / (2 * W); K = int(34 / (2 * d)) + 2
    eps = np.repeat((2 * np.arange(K) + 1) * d, 2); eps = eps[eps < 34]
    f = np.exp(-eps) / (1 + np.exp(-eps))
    base = float(np.sum(np.log1p(np.exp(-eps)))); var = float(np.sum(eps**2 * f * (1 - f)))
    mean = base + float(np.sum(eps * f))
    top = int((mean - base + 14 * math.sqrt(var) + 40) / d)
    m = np.zeros(top); m[0] = 1.0
    for e, fe in zip(eps, f):
        s = int(round(e / d))
        if s >= top:
            continue
        new = m * (1 - fe); new[s:] += fe * m[:-s]; m = new
    return base + d * np.arange(top), m, mean, var


def overlap_exact(t, m, mu):
    """sum_r sqrt(p_r q_r) for sorted p and q = p x mu when the levels t of p carry the masses m; no grid for q"""
    ip = m > 0; tp, mp = t[ip], m[ip]
    tq = np.concatenate([tp - math.log(x) for x in mu]); mq = np.concatenate([x * mp for x in mu])
    o = np.argsort(tq, kind="stable"); tq, mq = tq[o], mq[o]
    Np = np.cumsum(mp * np.exp(tp - t[0])); Nq = np.cumsum(mq * np.exp(tq - t[0]))
    cuts = np.union1d(Np, Nq); cuts = cuts[cuts <= min(Np[-1], Nq[-1])]
    left = np.concatenate([[0.0], cuts[:-1]])
    a = tp[np.minimum(np.searchsorted(Np, cuts, side="left"), len(tp) - 1)]
    b = tq[np.minimum(np.searchsorted(Nq, cuts, side="left"), len(tq) - 1)]
    return float(np.sum((cuts - left) * np.exp(-(a + b) / 2 + t[0])))


def bound(var, mu):
    """largest eps allowed to be excluded by D <= sqrt(2 eps)(A+B) + (8 ln 2 - 2) eps"""
    S = -sum(x * math.log(x) for x in mu); V = sum(x * math.log(x)**2 for x in mu) - S * S
    A = math.sqrt(var + S * S / 4) + math.sqrt(var + V + S * S / 4); k = 8 * math.log(2) - 2
    y = (-math.sqrt(2) * A + math.sqrt(2 * A * A + 4 * k * S)) / (2 * k)
    return y * y


def chain(L, kf=math.pi / 2):
    d = np.arange(1, L); row = np.concatenate([[kf / math.pi], np.sin(kf * d) / (math.pi * d)])
    i = np.arange(L); T = row[np.abs(i[:, None] - i[None, :])]
    nu = np.linalg.eigvalsh(T); nu = np.clip(nu, 1e-15, 1 - 1e-15)
    return np.log((1 - nu) / nu)


if __name__ == "__main__":
    targets = [(0.5, 0.5), (0.7, 0.3), (0.5, 0.3, 0.2)]
    print("mode check, two grids:")
    e = chain(64)
    for h in (0.002, 0.001):
        t, m, mean, var = law(e, h); print(h, m.sum(), [1 - overlap(t, m, mu, h) for mu in targets])
    for L in (4, 8, 16, 32, 64, 128, 256, 512, 1024):
        t, m, mean, var = law(chain(L))
        for mu in targets:
            S = -sum(x * math.log(x) for x in mu); err = 1 - overlap(t, m, mu)
            print("chain L %5d var %.4f mu %s err %.6f err*8var/S^2 %.4f bound/err %.4f" % (
                L, var, mu, err, err * 8 * var / S**2, bound(var, mu) / err))
        sys.stdout.flush()
    for W in (5, 10, 20, 40, 80, 160, 320, 640):
        t, m, mean, var = lattice_law(W)
        sig2 = W / 3.0  # nominal variance of the conformal spectrum (W/6 in the width of the paper, which is 2 W here)
        for mu in targets:
            S = -sum(x * math.log(x) for x in mu); err = 1 - overlap_exact(t, m, mu)
            print("equal spacing W %4d var %.3f mu %s err %.6f err*8var/S^2 %.4f bound/err %.4f" % (
                W, sig2, mu, err, err * 8 * sig2 / S**2, bound(var, mu) / err))
        sys.stdout.flush()
    print("exit 0")
