"""Two markings of the one-node double plane, compared before and after contraction."""
from itertools import combinations
from math import comb
from plane_node_ruling import ALL, EVEN_SURFACE, ODD_SURFACE, SIX


def compatible(mask, value):
    return tuple(a for a in ODD_SURFACE if a & mask == value)


def cliques(mask, value, size):
    for group in combinations(compatible(mask, value), size):
        if all((a ^ b).bit_count() == 2 for a, b in combinations(group, 2)):
            yield group


def pencils(mask, value):
    return [a for a in EVEN_SURFACE if a & mask == value]


def double_from_center(i, center):
    return tuple(sorted(center ^ (1 << j) for j in SIX if j != i))


def counts():
    return tuple(sum(1 for m in ALL if m.bit_count() == k for value in range(64)
                     if value & m == value and value < m-value
                     for _ in cliques(m, value, 7-k if k == 3 else 5))
                 for k in (3, 1))


if __name__ == "__main__":
    print("markings modulo the covering involution", counts())
    print("prediction", comb(6, 3)*4, len(EVEN_SURFACE)*6//2)
