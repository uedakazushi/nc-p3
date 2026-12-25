"""Pointwise kernels on the three moving axes of the octad lattice."""
from itertools import combinations
from math import prod

from reflection_three import parts, product, roots


def reflection(root, vector):
    # Both coordinates are doubled.
    numerators = [4*x-product(root, vector)*y for x, y in zip(vector, root)]
    assert all(x % 4 == 0 for x in numerators)
    return tuple(x//4 for x in numerators)


def axes(sign):
    constant, moving = parts(sign)
    return ([a for a in constant if a > tuple(-x for x in a)],
            [a for a in moving if a > tuple(-x for x in a)])


def kernel(sign):
    domain = list(roots())
    lookup = {v: i for i, v in enumerate(domain)}
    fixed, moving = axes(sign)
    generators = [tuple(lookup[reflection(r, v)] for v in domain) for r in fixed]
    identity = tuple(range(len(domain)))
    seen = {identity}
    stack = [identity]
    while stack:
        g = stack.pop()
        assert all(g[lookup[v]] == lookup[v] for v in moving)
        for s in generators:
            w = tuple(g[i] for i in s)
            if w not in seen:
                seen.add(w)
                stack.append(w)
    return len(seen)


def labels():
    constant, moving = axes(-1)
    result = {}
    for i, j in combinations(range(3), 2):
        good = []
        for a, b in combinations(range(4), 2):
            rows = moving[i], moving[j], constant[a], constant[b]
            signs = [prod(r) for r in zip(*rows)]
            if len(set(signs)) == 1:
                good.append((a, b))
        result[i, j] = good
    return result


if __name__ == "__main__":
    print("orders", kernel(1), kernel(-1))
    print("fixed pairs", labels())
