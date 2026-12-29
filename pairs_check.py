"""Partially entangled qubit pairs as the shared state, target one maximally entangled pair: three different angles against one angle."""
import math
import numpy as np


def cap(x): return x * (1 - x) * math.log(x / (1 - x))**2


def error(lams, mu=(0.5, 0.5)):
    p = np.ones(1)
    for x in lams: p = np.concatenate([p * x, p * (1 - x)])
    p = np.sort(p)[::-1]; q = np.sort(np.concatenate([p * m for m in mu]))[::-1][:len(p)]
    return 1 - float(np.sum(np.sqrt(p * q)))


S = math.log(2)
best = max((cap(x / 1000), x / 1000) for x in range(501, 1000)); print("largest variance of one pair %.4f at %.3f" % best)
three = (0.88, 0.92, 0.95); one = best[1]
print("three angles", three, [round(cap(x), 4) for x in three], "one angle", one)
for n in range(3, 22, 3):
    L3 = [three[i % 3] for i in range(n)]; v3 = sum(map(cap, L3)); e3 = error(L3); e1 = error([one] * n); S2 = S * S / 8
    print("pairs %2d three: err %.5f var %.3f S^2/(8var) %.5f bound %.5f | one angle: err %.5f | one free bell pair per copy: err %.5f" % (
        n, e3, v3, S2 / v3, S * S / (8 * (math.sqrt(v3) + S / 2 + 1.26)**2), e1, error([0.5] * min(n, 18))))
print("exit 0")
