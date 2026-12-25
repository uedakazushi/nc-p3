"""The constant and moving E7 roots for the two rank-three pencils."""
from collections import Counter
from itertools import combinations, permutations


def roots():
    """Coordinates are twice the usual vector in the sum-zero hyperplane."""
    for i, j in permutations(range(8), 2):
        yield tuple(2*(int(k == i)-int(k == j)) for k in range(8))
    for subset in combinations(range(8), 4):
        yield tuple(2*int(i in subset)-1 for i in range(8))


def product(v, w):
    return sum(x*y for x, y in zip(v, w))


def parts(sign):
    """Pairs move as (x_i, sign*x_i), with sum x_i constant."""
    vectors = list(roots())
    constant = [v for v in vectors
                if len({v[2*i]+sign*v[2*i+1] for i in range(4)}) == 1]
    moving = [v for v in vectors if all(product(v, a) == 0 for a in constant)]
    return constant, moving


def angles(axes):
    return Counter(product(v, w) for v in axes for w in axes)


if __name__ == "__main__":
    for s in (1, -1):
        const, perp = parts(s)
        print(s, len(const), len(perp), angles(const))
