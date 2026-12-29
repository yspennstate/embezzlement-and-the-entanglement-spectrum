"""n partially entangled qubit pairs with levels h_k = ln(lam_k/(1-lam_k)) = (k + 1/2) g, k = 0..n-1: best spacing g for the target (1/2,1/2)."""
import math
from pairs_check_lib import error
for n in (2, 4, 6, 8, 10, 12, 14):
    best = min((error([1 / (1 + math.exp(-(k + 0.5) * g / 100)) for k in range(n)]), g / 100) for g in range(10, 300, 5))
    g = best[1]; lam = [1 / (1 + math.exp(-(k + 0.5) * g)) for k in range(n)]
    print("pairs %2d best g %.2f err %.5f var %.5f weights %s" % (n, g, best[0], sum(x * (1 - x) * math.log(x / (1 - x))**2 for x in lam), " ".join("%.3f" % x for x in lam)), flush=True)
print("exit 0")
