"""N copies of states whose levels lie on a lattice, and two more four level spectra."""
import math, sys
from copies_check import spectrum, overlap
import numpy as np

print("two levels (0.8, 0.2), lattice spacing ln 4; target uniform of rank 4 (levels ln 4, on the lattice)")
for N in (10, 40, 160, 640, 2560):
    t, lc = spectrum((0.8, 0.2), N)
    # the levels are l_0 + k ln 4: put them exactly on the lattice, so that ties are exact
    e = 1 - overlap(np.round((t - t[0]) / math.log(4)) * math.log(4) + t[0], lc, (0.25,) * 4)
    print("N %5d err %.6f err*sqrt(N) %.4f" % (N, e, e * math.sqrt(N))); sys.stdout.flush()
print("two levels (0.8, 0.2), target (0.7, 0.3): bound of the proposition")
h = math.log(4); mu = (0.7, 0.3); d = [abs(math.log(x) / h - round(math.log(x) / h)) * h for x in mu]
b = 0.5 * sum(x * (1 - math.exp(-y / 2))**2 for x, y in zip(mu, d))
for N in (10, 40, 160, 640, 2560):
    t, lc = spectrum((0.8, 0.2), N); e = 1 - overlap(t, lc, mu)
    print("N %5d err %.6f bound %.6f" % (N, e, b)); sys.stdout.flush()
for lam in ((0.4, 0.3, 0.2, 0.1), (0.55, 0.25, 0.13, 0.07), (0.7, 0.2, 0.06, 0.04)):
    h = -sum(x * math.log(x) for x in lam); v = sum(x * math.log(x)**2 for x in lam) - h * h
    for mu in ((0.7, 0.3), (0.5, 0.3, 0.2)):
        S = -sum(x * math.log(x) for x in mu)
        for N in (5, 10, 20, 40, 80):
            t, lc = spectrum(lam, N); e = 1 - overlap(t, lc, mu)
            print("lam %s mu %s N %4d err %.6f err*8Nv/S^2 %.4f" % (lam, mu, N, e, e * 8 * N * v / S**2)); sys.stdout.flush()
print("exit 0")
