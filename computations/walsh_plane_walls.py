"""Squares of norm lifts and strata of marks on the conic contact divisor."""

from itertools import combinations
from pathlib import Path
import sys

from sympy import diag

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_bitangents import K, bitangent, exceptional, inner, residue


def wall_table():
    entries = {}
    for row, deg, squares in [('I', 2, (-2, -10, -18, -26)), ('II', 0, (-6,)),
                              ('III', 2, (-2,)), ('IV', 2, (-6,))]:
        kd = deg//2 - 1
        for rr in squares:
            for dd in range((rr - 2*kd + 2)//2, kd**2//2 + 1):
                if (dd - kd) % 2:
                    continue
                if row == 'I' and dd % 8 not in (0, 2):
                    continue
                bb = rr - 2*kd - 2*dd
                if bb <= -2 and (bb-2) % 4 == 0:
                    entries.setdefault((row, dd), set()).add(bb)
    return entries


def norm_squares():
    return sorted({(bb-2)//2 for values in wall_table().values() for bb in values})


def positive_roots():
    points = range(1, 8)
    for i, j in combinations(points, 2):
        yield tuple(int(n == i) - int(n == j) for n in range(8))
    for triple in combinations(points, 3):
        yield (1,) + tuple(-int(n in triple) for n in points)
    for i in points:
        yield (2,) + tuple(-int(n != i) for n in points)


def strata():
    roots = {bitangent(residue(a)) for a in positive_roots()}
    curves = {bitangent(residue(a)) for a in exceptional()}
    return roots, curves, set(range(128)) - roots - curves - {0}


def parity_switches():
    return {r: next(z for z in range(256) if z.bit_count() % 2 == 0
                    and (r & z).bit_count() % 2) for r in strata()[0]}


def admitted():
    roots, _, remaining = strata()
    return len(roots)*2**12 + len(remaining)*2**13


def discriminants(t=1):
    def extend(degrees, square):
        gram = diag(2, *([-2]*7), square)
        for j, v in enumerate(degrees):
            gram[8, j] = gram[j, 8] = v
        return abs(gram.det())
    return extend([3] + [1]*7, 2-4*t), extend([0, -1] + [0]*6, -2*t)


if __name__ == '__main__':
    print('squares:', norm_squares())
    print('strata:', [len(s) for s in strata()])
    print('switches and admitted:', len(parity_switches()), admitted())
    print('discriminants:', discriminants())
