"""Simultaneous swaps of pairs on the projective line over Q."""
from fractions import Fraction
from itertools import product, permutations


def apply_swap(x, y, h, k, z):
    """The involution swapping x,y and h,k, with finite input points."""
    if len({x, y, h, k}) < 4:
        raise ValueError("the two pairs must be disjoint")
    n = (h-x)*(k-x)*(z-y)
    d = (h-y)*(k-y)*(z-x)
    # (j(z)-x)/(j(z)-y) = n/d
    return Fraction(d*x-n*y, d-n) if n != d else None


def candidates(first, second):
    for a, b in product(first, second):
        v, w = first-{a}, second-{b}
        if v == w:
            yield a, b, "family"
        elif v.isdisjoint(w):
            c = apply_swap(*v, *w, b)
            if c != b:
                yield a, b, c


def count(first, second):
    choices = list(candidates(first, second))
    families = sum(c == "family" for a, b, c in choices)
    return len(choices)-families, families


def action():
    pairs = list(product(range(3), repeat=2))
    return {tuple((g[i], h[j]) for i, j in pairs)
            for g, h in product(permutations(range(3)), repeat=2)}


if __name__ == "__main__":
    first = {0, 1, 3}
    for second in ({7, 12, 20}, {0, 12, 20}, {0, 1, 20}, first):
        print("finite and families", count(first, second))
    print("grid permutations", len(action()))
