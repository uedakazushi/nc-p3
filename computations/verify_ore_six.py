"""Check the fifteen projections of the dual six-point example exactly."""
from fractions import Fraction
from itertools import combinations

POINTS = (
    (1, 0, 0), (0, 1, 0), (3, 6, 7), (5, 15, 17), (0, 0, 1), (1, 1, 1),
)


def bracket(a, b, c):
    x, y, z = POINTS[a]
    r, s, t = POINTS[b]
    u, v, w = POINTS[c]
    return x * (s*w - t*v) - y * (r*w - t*u) + z * (r*v - s*u)


def projection(a, b):
    rest = [n for n in range(6) if n not in (a, b)]
    directions = {
        pair: Fraction(bracket(a, *pair), bracket(b, *pair))
        for pair in combinations(rest, 2)
    }
    assert len(set(directions.values())) == 6
    assert all(directions.values())
    i, j, k, l = rest
    return (directions[i, j] / directions[k, l],
            directions[i, k] / directions[j, l],
            directions[i, l] / directions[j, k])


def verify():
    assert all(bracket(*t) for t in combinations(range(6), 3))
    for x, y, z in POINTS[2:]:
        assert x * (x - z) == 2 * y * (y - z)
    triples = {}
    repeats = {}
    for pair in combinations(range(6), 2):
        ratios = projection(*pair)
        triple = tuple(sorted(x + 2 + 1/x for x in ratios))
        triples[pair] = triple
        if len(set(triple)) < 3:
            repeats[pair] = triple[1]
    assert len(set(triples.values())) == 15
    assert repeats == {(0, 1): Fraction(169, 12), (2, 3): Fraction(121, 30)}
    return triples


if __name__ == "__main__":
    for key, values in verify().items():
        print(key, *values)
