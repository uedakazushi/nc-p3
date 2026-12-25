"""Keeping only the elliptic quotients fixes U rather than a conjugate point."""
from itertools import permutations
from plane_node_mixed import AFFINE, INFTY, SMOOTH, interpolate, image, conjugate, j4


def matches(source, target):
    for order in permutations(target):
        pi = interpolate(source, order[:5])
        if not pi:
            continue
        r = interpolate(order[:5], source)
        assert r
        if image(r, order[5]) not in source:
            yield order, pi, r


def verify():
    source = [(x, 1) for x in AFFINE]+[INFTY]
    target = [(x, 1) for x in SMOOTH]
    cases = list(matches(source, target))
    quotients = {j4(source[:i]+source[i+1:]) for i in range(5)}
    neighbors = [{conjugate(f, x) for _, f, _ in cases} for x in source]
    return len(cases), len(quotients), [len(u) for u in neighbors]


if __name__ == "__main__":
    print("matches, elliptic quotients, conjugate points per index", verify())
