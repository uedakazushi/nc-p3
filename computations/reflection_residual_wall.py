"""The movable four-point reflection on the exceptional reduced octad."""
from itertools import combinations, permutations


def reflections():
    """Generators of N, written with one redundant set of signs and four-sets."""
    for i, j in permutations(range(8), 2):
        yield tuple(int(i == k)-int(j == k) for k in range(8)), 0
    for subset in combinations(range(8), 4):
        yield tuple(int(k in subset) for k in range(8)), 1


def coordinates(pair):
    # E[4], with t=(2,0), r=(0,2), half of t=(1,0).
    # Reduce modulo t. The lifting coordinates are ordered in two groups.
    p, q = pair
    a = [(0, 0), (0, 2), (p, q), (-p, -q)]
    return a+[(u+2, v) for u, v in a]


def evaluate(points, a, b):
    return ((sum(z*x for z, (x, _) in zip(a, points))-b) % 2,
            (sum(z*y for z, (_, y) in zip(a, points))-2*b) % 4)


def compare(pair):
    u = coordinates(pair)
    v = coordinates((pair[0]+1, pair[1]+2))
    for a, b in reflections():
        value = evaluate(u, a, b)
        k = a[2]+a[3]+a[6]+a[7]-2*b
        transformed = ((value[0]+k) % 2, (value[1]+2*k) % 4)
        yield transformed == evaluate(v, a, b), value == evaluate(v, a, b)


def bounds(m):
    if m is None:
        return 1, 1
    if m < 2:
        raise ValueError("bundle difference must be nonzero")
    bundles = 2 if m % 2 == 0 and m > 2 else 1
    return bundles, 2*bundles


if __name__ == "__main__":
    tests = list(compare((1, 1)))
    print(len(tests), sum(a for a, _ in tests), sum(b for _, b in tests))
    print([bounds(m) for m in (None, 2, 3, 4)])
