"""Two inequivalent maps between one pair of K3 surfaces at t=22."""

from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_nikulin import square_roots

A = 85
DEG = 13
CHANGE = ((69, 510, 340, 170), (2, 15, 10, 4), (4, 30, 19, 10), (6, 44, 30, 15))


def inner(v, w):
    return 2*A*v[0]*w[0] - 2*sum(x*y for x, y in zip(v[1:], w[1:]))


def gram():
    return [[inner(v, w) for v in CHANGE] for w in CHANGE]


def degrees():
    return [4*A*v[0] - DEG*sum(v[1:]) for v in CHANGE[1:]]


def representatives():
    return sorted({min(u, A-u) for u in square_roots(A)})


def edges():
    return list(combinations(range(8), 2))


def stars():
    # All maximal stars arise from intersecting pairs of edges.
    graph = edges()
    return {frozenset(e for e in graph if vertex in e)
            for vertex in range(8)}


if __name__ == '__main__':
    print('Gram:', gram())
    print('degrees:', degrees())
    print('residues:', representatives())
