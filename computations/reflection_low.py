"""Low-rank pencils: translation kernels and normalizations of the origin."""
from itertools import product

from reflection_three import product as inner, roots


def mul(n, point, modulus=8):
    return tuple(n*c % modulus for c in point)


def subgroups():
    two = frozenset(product((0, 4), repeat=2))
    four = {frozenset(mul(i, p) for i in range(4))
            for p in product(range(0, 8, 2), repeat=2)
            if mul(2, p) != (0, 0)}
    return two, sorted(four, key=sorted)


def origins(group):
    return {a for a in product(range(8), repeat=2) if mul(2, a) in group}


def constant_roots(rank):
    if rank == 1:
        vectors = [(1,)*4+(-1,)*4]
    elif rank == 2:
        vectors = [(1, 1, -1, -1, 0, 0, 0, 0),
                   (0, 0, 0, 0, 1, 1, -1, -1)]
    else:
        raise ValueError("expected rank one or two")
    return [a for a in roots() if all(inner(a, v) == 0 for v in vectors)]


if __name__ == "__main__":
    two, four = subgroups()
    print("order four subgroups", 1+len(four))
    for group in [two, four[0], frozenset([(0, 0), (4, 0)])]:
        choices = origins(group)
        print("group, choices, changes", sorted(group), len(choices),
              sorted({mul(4, a) for a in choices}))
    print("constant roots", [len(constant_roots(i)) for i in (1, 2)])
