"""Primitive rays of the order fan of all ten two-letter weights."""
from itertools import combinations, combinations_with_replacement
from math import gcd


def primitive(v):
    scale = gcd(*v)
    if not scale:
        return None
    if next(x for x in v if x) < 0:
        scale = -scale
    return tuple(x // scale for x in v)


def cross(u, v):
    return tuple(u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3))


def main():
    letters = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    pairs = [tuple(x+y for x, y in zip(p, q))
             for p, q in combinations_with_replacement(letters, 2)]
    assert len(set(pairs)) == 10
    walls = {primitive(tuple(x-y for x, y in zip(p, q)))
             for p, q in combinations(pairs, 2)}
    assert {(1, 0, 0), (1, -1, 0), (0, 1, -1)} <= walls
    rays = {primitive(cross(p, q)) for p, q in combinations(walls, 2)}
    rays = sorted((a, b, c) for a, b, c in rays if 0 <= a <= b <= c)
    assert rays == [(0, 0, 1), (0, 1, 1), (0, 1, 2),
                    (1, 1, 1), (1, 1, 2), (1, 2, 2),
                    (1, 2, 3), (1, 2, 4), (2, 3, 4)]
    print(len(walls), "walls,", len(rays), "rays", rays)


if __name__ == "__main__":
    main()
