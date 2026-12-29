"""Levels eps_k of a block of n sites of free fermions against the two term Fisher-Hartwig phase:
cos(Psi_n(x)) = 0 with Psi_n(x) = (x/pi) ln(2 n sin kF) + kF n + arg of Gamma(1/2 - i x/2pi)/Gamma(1/2 + i x/2pi) (sign to be found)."""
import math
import numpy as np
from rate_check import chain


def arggamma(y, N=200000):
    """arg Gamma(1/2 + i y) by the product formula"""
    k = np.arange(N) + 0.5
    return float(y * math.log(N) - np.sum(np.arctan(y / k)))


for n, kf in ((200, math.pi / 2), (801, math.pi / 2), (800, 1.0)):
    e = np.sort(chain(n, kf)); e = e[np.abs(e) < 6]
    for s in (1, -1):
        psi = np.array([x / math.pi * math.log(2 * n * math.sin(kf)) + kf * n + s * 2 * arggamma(x / (2 * math.pi)) for x in e])
        r = (psi / math.pi - 0.5) % 1.0; r = np.where(r > 0.5, r - 1, r)
        print(n, round(kf, 3), "sign", s, "largest distance of Psi/pi - 1/2 from an integer %.2e" % np.max(np.abs(r)), "levels", len(e))
    g = np.diff(e); print("  gaps * ln(2 n sin kF) / pi^2:", np.round(g * math.log(2 * n * math.sin(kf)) / math.pi**2, 3))
print("exit 0")
