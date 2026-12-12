"""Elliptic quartic: four signs, Sklyanin identity and 148 sparse supports."""
from itertools import product

import sympy as sp

from verify_klein_three_lines import K, entry
from verify_klein_mixed_positive import bit
from verify_klein_two_doublet_supports import candidates


def possible(mask, position, matching):
    blocks = [[[bool(mask & bit(entry(position, color, x, y)))
                for y in K] for x in K] for color in K]
    for color in (2, 3):
        zeros = {x for x in K if not any(blocks[color][x])}
        if matching is None:
            if len(zeros) > 1:
                return False
        else:
            if len(zeros) not in (0, 2):
                return False
            if any((x ^ color ^ matching) not in zeros for x in zeros):
                return False
    for color in (0, 1):
        rows = blocks[color]
        if matching is not None and color != matching:
            if any(rows[x] != rows[x ^ 1] for x in K):
                return False
        elif any(sum(column) < 3 for column in zip(*rows)):
            return False
    return True


def support_test():
    masks = candidates(1)
    assert len(set(masks)) == len(masks) == 148
    result = {}
    for j, mask in enumerate(masks):
        options = [[m for m in (None, 0, 1) if possible(mask, i, m)] for i in K]
        if all(options):
            result[j] = list(product(*options))
    expected = {j: [(None,)*4] for j in (85, 142, 143, 144, 145, 146, 147)}
    expected[96] = [(1, 1, 0, 0)]
    assert result == expected
    print('PASS: parallel supports', result)


def skew_identity():
    r = sp.symbols('r0:4')
    numerators, denominators = [], []
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        numerators.append((r[i]-r[0])*(r[k]-r[j]))
        denominators.append((r[i]+r[0])*(r[k]+r[j]))
    f = sp.prod(numerators)
    for i in range(3):
        f += numerators[i]*denominators[i-1]*denominators[i-2]
    assert sp.Poly(f, *r, domain=sp.ZZ).is_zero
    print('PASS: cleared Sklyanin identity over ZZ')


if __name__ == '__main__':
    skew_identity()
    support_test()
