#!/usr/bin/env python3
"""Exclude the remaining 10311 and 11301 orbits on four planes."""

from itertools import combinations, combinations_with_replacement

from sympy import expand, symbols

from verify_fourteen_pendant_first_jet import coefficient_branch
from verify_fourteen_pendant_mark_placement import (
    A, B, BASIS, C, LAMBDA, excludes, plane_data, quotient_rows, square_images,
)
from verify_fourteen_pendant_single_plane import (
    anchor_constraints, check_fixed_scale_generic_mark, check_zero_generic_placements, square_difference,
)


def check_exceptional_mark(branch, chart, plane_indices):
    equations, units, values = branch
    scale = values[B[2]]
    a, d, c, e = (values[key] for key in (A[1], A[3], C[0], C[4]))
    coefficients = LAMBDA + A + B + C
    expected = (scale-2*a, scale-2*d, scale, scale-2*e, scale,
                0, a, a, d, 0, scale, scale, scale, scale, scale, c, 0, 0, 0, e)
    planes = plane_data(chart)
    preservation = [expand(p.subs(values, simultaneous=True))
                    for idx in plane_indices for p in planes[idx][1]]
    assert all(excludes(equations + preservation, units + [values[key]-target])
               for key, target in zip(coefficients, expected))
    assert excludes(equations + preservation + [a], units)

    # The outer rows in W=Z give rho=1 and identify the mark with its image.
    a, d, c, e, y, z = symbols('a d c e y z')
    normalized = dict(zip(coefficients, (
        1-2*a, 1-2*d, 1, 1-2*e, 1,
        0, a, a, d, 0, 1, 1, 1, 1, 1, c, 0, 0, 0, e,
    )))
    difference = square_difference(chart, normalized, 1, (y, z, z), (y, z, z))
    assert expand(difference[0, 0] + 2*a) == 0


def check_triple_tangency(branch, chart, plane_indices):
    equations, units, values = branch
    scale = values[B[2]]
    points, images = chart
    planes = plane_data(chart)
    preservation = [expand(p.subs(values, simultaneous=True))
                    for idx in plane_indices for p in planes[idx][1]]
    equations = equations + preservation
    anchors = anchor_constraints(chart)
    # G_X does not fix v2, and G_Y does not fix v1, so their factors lie in the cuts.
    for plane, vertex in ((0, 2), (1, 1)):
        minors = [p.subs(values, simultaneous=True) for p in anchors[plane][vertex]]
        assert excludes(equations + minors, units)
    assert excludes(equations + [values[LAMBDA[3]] - scale], units)
    for i, j in combinations_with_replacement(BASIS, 2):
        vi, vj = points[i], points[j]
        difference = images[i, j].subs(values, simultaneous=True) - scale*(vi*vj.T+vj*vi.T)/2
        for r, s in combinations(range(4), 2):
            assert excludes(equations, units + [expand(difference[r, s])])



def main():
    pattern = (1, 0, 3, 1, 1)
    chart = square_images()
    branch = coefficient_branch(pattern, quotient_rows())
    plane_indices = (0, 1, 2, 4)  # X=0, Y=0, Z=0, W=Z
    allowed = (tuple((idx, 1) for idx in plane_indices),)
    check_zero_generic_placements(pattern, branch, chart, (2,), allowed=allowed)
    check_fixed_scale_generic_mark(branch, chart)
    check_exceptional_mark(branch, chart, plane_indices)
    pattern = (1, 1, 3, 0, 1)
    branch = coefficient_branch(pattern, quotient_rows())
    check_zero_generic_placements(pattern, branch, chart, (4,), allowed=allowed)
    check_fixed_scale_generic_mark(branch, chart)
    check_triple_tangency(branch, chart, plane_indices)
    print('10311 triple 2 and 11301 triple 4 excluded; remaining marked orbits at most 47')


if __name__ == '__main__':
    main()
