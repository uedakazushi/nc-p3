"""Harmonic periods, even overlattices and the residual permutation on the boundary."""
from itertools import product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from quantum_transcendental import GRAM
from quantum_diagonal import intersection


def harmonic():
    inclusion = sp.Matrix([[2, 0], [0, 1], [-2, 0]])
    return inclusion.T*GRAM*inclusion


def extensions():
    # The sublattice from the bottom K3 is diag(4,4); list its index two even extensions.
    d = 4*sp.eye(2)
    result = []
    for x, y in product([0, 1], repeat=2):
        v = sp.Matrix([x, y])/2
        if (x or y) and (v.dot(d*v)) % 2 == 0:
            result.append((x, y))
    return result


def boundary(p, swap):
    perm = list(p)
    for j in range(4):
        t = (-j if swap else j) % 4
        perm.extend(4+4*t+k for k in p)
    assert sorted(perm) == list(range(20))
    return perm


def counts(perm):
    remaining = set(perm)
    cycles = []
    while remaining:
        i = min(remaining)
        cycle = []
        while i in remaining:
            cycle.append(i)
            remaining.remove(i)
            i = perm[i]
        cycles.append(tuple(cycle))
    return len(cycles), sum(len(c) == 1 for c in cycles)


if __name__ == '__main__':
    perm = boundary((0, 2, 1, 3), True)
    print('transcendental form:', harmonic())
    print('even index two extensions:', extensions())
    print('orbits and fixed curves:', counts(perm))
    print('preserves matrix:', intersection()[perm, perm] == intersection())
