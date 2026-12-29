"""Partially entangled qubit pairs as the shared state, target one maximally entangled pair: three different angles against one angle."""
import math
import numpy as np


def cap(x): return x * (1 - x) * math.log(x / (1 - x))**2


def error(lams, mu=(0.5, 0.5)):
    p = np.ones(1)
    for x in lams: p = np.concatenate([p * x, p * (1 - x)])
    p = np.sort(p)[::-1]; q = np.sort(np.concatenate([p * m for m in mu]))[::-1][:len(p)]
    return 1 - float(np.sum(np.sqrt(p * q)))


