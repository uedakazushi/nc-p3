"""Root restrictions and complementary sixes on marked cubic surfaces."""

from itertools import combinations
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_six_points import D, E, H, combine, dot, reflect, weyl_orbit

R = combine((1, D), (-1, H))
ALL = weyl_orbit(R)
N = 62
ZERO = (0, 0)
ETA = (N//2, 0)


def total(*pts):
    return tuple(sum(u) % N for u in zip(*pts))


def neg(p):
    return tuple(-v % N for v in p)


def restriction(six, r):
    # The plane embedding is normalized by a flex, so d restricts to 0.
    return tuple(sum(t*c for t, c in zip(u, r[1:])) % N for u in zip(*six))


def choices(six):
    return {r for r in ALL if restriction(six, r) == ETA}


def examples(m):
    """Deterministically choose six torsion points with m matched pairs."""
    if m not in range(4):
        raise ValueError(m)
    rng = Random(311+m)

    def point():
        return rng.randrange(N), rng.randrange(N)

    for _ in range(100):
        p = [point() for i in range(min(m, 2))]
        if m == 3:
            p.append(total((0, N//2), neg(total(*p))))
        q = p+[total(x, ETA) for x in p]
        if m < 3:
            q += [point() for i in range(5-2*m)]
            q.append(total(ETA, neg(total(*q))))
        if len(set(q)) < 6 or any(total(*t) == ZERO for t in combinations(q, 3)):
            continue
        if sum(total(x, ETA) in q for x in q) == 2*m:
            return tuple(q)
    raise ValueError('no example')


if __name__ == '__main__':
    print('orbit, weight:', len(ALL), 2*2*2*3//2)
    print('roots restricting to eta:', [len(choices(examples(i))) for i in range(4)])
    print('complementary six:', [reflect(e, R) for e in E])
