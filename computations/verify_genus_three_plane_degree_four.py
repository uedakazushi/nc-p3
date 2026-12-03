#!/usr/bin/env python3
"""Numerical checks for the eight-simple-centre conic-bundle plane bound.

The intersection lattice uses total transforms. Nefness, finite comparison,
relative cohomology vanishing, the triple-fibre bound of eight, and the
geometric classification of the exceptional curves are proved in the text.
"""
from fractions import Fraction
from itertools import product


def intersection(n, x, y):
    a, b, *e = x
    c, d, *f = y
    assert len(e) == len(f)
    return -n*a*c + a*d + b*c - sum(i*j for i, j in zip(e, f))


def check_lattice(n):
    centres = 8
    untouched = (0,)*centres
    E = (1, 0, *untouched)
    f = (0, 1, *untouched)
    P = (1, (n+3)//2, *untouched)
    H = (2, n+4, *(-1,)*centres)
    K = (-2, -n-2, *(1,)*centres)
    pair = lambda x, y: intersection(n, x, y)
    assert tuple(a+b for a, b in zip(K, H)) == tuple(2*b for b in f)
    assert (pair(P, P), pair(P, H), pair(P, f)) == (3, 7, 1)
    assert (pair(H, H), pair(H, K), pair(H, f)) == (8, -4, 2)
    k_squared = pair(K, K)
    c2 = 4 + centres
    chi = Fraction(k_squared+c2, 12)
    assert (k_squared, c2, chi) == (0, 12, 1)
    genus = 1 + (pair(H, H) + pair(H, K))//2
    chi_h = chi + Fraction(pair(H, H)-pair(H, K), 2)
    relative_rank = 1 + pair(H, f)
    assert (genus, chi_h, relative_rank, chi_h-relative_rank) == (3, 7, 3, 4)
    # For a strict fibre carrying two successive simple base points.
    occupied_fibre = (0, 1, -1, -1, *(0,)*(centres-2))
    assert (pair(H, occupied_fibre), pair(P, occupied_fibre)) == (0, 1)
    # With four such distinct fibres a section meets at most one centre of
    # each pair. A section different from E has k>=n in its E+kf class.
    assert pair(H, E) == 4-n < 4
    axis_fixed = tuple(h - 4*v for h, v in zip(H, f))
    assert (pair(H, axis_fixed), pair(axis_fixed, f)) == (0, 2)
    assert pair(axis_fixed, E) == -n
    minimum_section = (1, n, *untouched)
    assert pair(H, minimum_section) == 4+n > centres//2
    assert pair(H, f) == 2  # H.(E+kf) increases by 2 with each k.
    fixed_axis = tuple(a-3*b for a, b in zip(H, f))
    assert pair(fixed_axis, f) == 2


def check_counts():
    marks = 20
    line_limit = 3
    degree, conic_degree = 3, 2
    divisor_base_degree = 8 - conic_degree*degree
    assert divisor_base_degree == 2
    assert (4-2, 4-3, 4-4) == (2, 1, 0)  # Evaluation defect lengths.
    # In degree two, the conductor line, at most two degenerate lines,
    # the plane family's common line, and the four exceptional values.
    assert (1+2+1)*line_limit + 4 == 16 < marks
    # Degree three. The geometric text supplies the incidence restrictions:
    # B uses two disjoint centres per fibre. In a pencil two contracted
    # sections cannot coexist with four such fibres, by check_lattice.
    for pencil in (False, True):
        allowed = [(b, h) for b, h in product(range(5), range(3))
                   if h <= (2 if pencil else 1) and (b, h) != (4, 2)]
        assert max(b+h for b, h in allowed) == 5
        assert max((1+1)*line_limit+b+h+8 for b, h in allowed) == 19 < marks


if __name__ == '__main__':
    for model in (1, 3):
        check_lattice(model)
    check_counts()
    print('F1/F3: H²=8, HK=-4, c2=12, chi(H)=7, deg(V)=4.')
    print('Under the geometric incidences: B+h<=5; mark bounds 16 and 19.')
