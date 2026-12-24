"""Four pairs on an elliptic curve and the three frames of short roots.

Roots are doubled. The first frame consists of the eight signed coordinate
vectors, the other two of the sign vectors of either parity. The five
defects test a putative identification with the even signed cover.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import lcm

from reflection_pencil_groups import cycle_type, generated, profiles

BASIS = tuple(tuple(2*(i == j) for i in range(4)) for j in range(4))
SHORT = (BASIS + tuple(tuple(-a for a in x) for x in BASIS)
         + tuple(sorted(product((-1, 1), repeat=4), key=lambda x: sum(x) % 4)))
IDENTITY = bytes(range(24))


def on_short_roots(transform):
    return bytes(SHORT.index(tuple(transform(x))) for x in SHORT)


TRIALITY = on_short_roots(lambda x: (v-sum(x)//2 for v in x))
FLIPS = tuple(on_short_roots(
    lambda x, k=k: (-v if i == k else v for i, v in enumerate(x)))
    for k in range(4))
SWAPS = tuple(on_short_roots(
    lambda x, k=k: x[:k]+(x[k+1], x[k])+x[k+2:]) for k in range(3))
OPPOSITE = on_short_roots(lambda x: (-v for v in x))
SIGNED = generated(FLIPS+SWAPS)
WEYL = generated(FLIPS+SWAPS+(TRIALITY,))
LINES = sorted({min(i, OPPOSITE[i]) for i in range(24)})


def line_action(p):
    return bytes(LINES.index(min(p[i], OPPOSITE[p[i]])) for i in LINES)


def order(p):
    return lcm(*cycle_type(p))


def index(p):
    return len(p)-len(cycle_type(p))


def triple(p):
    """Three partitions of four letters into pairs."""
    def label(a, b):
        a, b = sorted((a, b))
        return b-1 if a == 0 else 5-a-b
    return bytes(label(p[0], p[i]) for i in (1, 2, 3))


def defects(p):
    lines = line_action(p)
    return (order(p), index(p[:8]), index(bytes(i-8 for i in p[8:])),
            index(lines[:4]), index(bytes(i-4 for i in lines[4:])),
            int(p[8] >= 16))


def area(signature):
    return sum(1-Fraction(1, e) for e in signature)-2


def even_partner():
    groups = Counter(defects(p) for p in SIGNED if p != IDENTITY)
    rows = sorted(groups)
    nontrivial = {defects(p) for p in SIGNED if index(triple(line_action(p)))}
    feasible = []
    for indices in profiles(rows, (16, 32, 6, 14, 2)):
        orders = tuple(rows[i][0] for i in indices)
        if area(orders) <= 0:
            continue
        moved = sum(rows[i] in nontrivial for i in indices)
        feasible.append((tuple(i+1 for i in indices), moved))
    return groups, nontrivial, feasible


if __name__ == '__main__':
    print('Groups:', len(SIGNED), len(WEYL))
    counts, moves, possible = even_partner()
    for i, row in enumerate(sorted(counts), 1):
        print(i, row, int(row in moves), counts[row])
    for indices, n in possible:
        print('Profile:', indices, 'nonidentity images at most', n)
    assert len(possible) == 8 and max(n for _, n in possible) == 2
