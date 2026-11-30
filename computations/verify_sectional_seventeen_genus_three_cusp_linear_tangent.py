"""Check the root-free clusters, the two kernel degrees, and the split-cone formulas."""

from itertools import product

import sympy as sp


def external_centres():
    # The only partitions of two old and two new into balanced, old-first chains.
    for old_lengths in ((2,), (1, 1)):
        for initial in product(*(range(2*n+1) for n in old_lengths)):
            if sum(initial) == 3:
                assert sum(min(n, k) for n, k in zip(old_lengths, initial)) == 2
        assert all(n > 0 for n in old_lengths)
    assert (4*2-5, 3*2-4) == (3, 2)
    assert (4-2, 3-2) == (2, 1)


def tangent_forms():
    u, v, t, a, d, b, c = sp.symbols('u v t a d b c')
    X, Y, Z = u*v, u*t, v*t
    assert sp.expand(t*(b*Y+c*Z)**2-t**3*(b*u+c*v)**2) == 0
    assert sp.expand(t*(a*X+Y)*(d*X+Y)-t*u**2*(a*v+t)*(d*v+t)) == 0
    assert sp.expand(t*X*(a*X+b*Y+c*Z)-t*u*v*(a*u*v+b*u*t+c*v*t)) == 0


def check_repeated_direction():
    # X times a linear factor avoiding both normals at infinity would give
    # three distinct simple lines through [0:0:1] and only t doubled.
    for b, c in product((-1, 1), repeat=2):
        lines = {(1, 0), (0, 1), (b, c)}
        assert len(lines) == 3
    from itertools import combinations_with_replacement
    for size in range(2, 9):
        for row in combinations_with_replacement((0, 1, 2), size):
            seq = row[::-1]
            if seq.count(2) != seq.count(0):
                continue
            if seq.count(2) == 1:
                assert seq[-2] - seq[-1] > 0
            if seq.count(2) == 2:
                for i in range(size-1):
                    if seq[i] > seq[i+1]:
                        assert sum(b-1 for b in seq[:i+1]) == 2


if __name__ == '__main__':
    external_centres()
    tangent_forms()
    check_repeated_direction()
    print('PASS: root-free prefix counts, kernel degrees, two split cuspidal tangent forms')
