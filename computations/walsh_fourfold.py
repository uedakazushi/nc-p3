"""Integral checks on cuts, duals and genus-one determinant degrees.

The cut basis uses subsets of the l-1 positions between successive inputs.
All computations are on free abelian groups or residue classes.
"""

from collections import Counter
from itertools import product


def differential(length, cuts):
    """Signed insertions of a single cut in a word of the given length."""
    return {cuts | (1 << i): (-1)**((cuts % (1 << i)).bit_count())
            for i in range(length - 1) if not cuts & (1 << i)}


def contraction(length, cuts):
    """Remove the first cut if present."""
    return {cuts - 1: 1} if cuts & 1 else {}


def composite(first, second, length, cuts):
    result = Counter()
    for mid, a in first(length, cuts).items():
        for end, b in second(length, mid).items():
            result[end] += a*b
    return {s: v for s, v in result.items() if v}


def check_cuts(max_length):
    n = 0
    for length in range(1, max_length + 1):
        for cuts in range(1 << (length - 1)):
            if composite(differential, differential, length, cuts):
                raise ArithmeticError('Nonzero double cut')
            dh = composite(contraction, differential, length, cuts)
            hd = composite(differential, contraction, length, cuts)
            total = Counter(dh)
            total.update(hd)
            if {s: v for s, v in total.items() if v} != ({cuts: 1} if length > 1 else {}):
                raise ArithmeticError('Incorrect homotopy')
            n += 1
    return n


def reversal(degree):
    return (-1)**(degree*(degree + 1)//2)


def picard(count=8):
    """Matrices preserving the degree subgroup and the possible point images."""
    degrees = Counter()
    for a, r, d in product(range(count), repeat=3):
        if a*d % count == 1:
            degrees[d] += 1
    return dict(sorted(degrees.items()))


if __name__ == '__main__':
    print('Cut basis elements checked:', check_cuts(10))
    print('Point degrees modulo eight:', picard())
