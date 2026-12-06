#!/usr/bin/env python3
"""Exclude marked pendant orbits using plane contractions."""

from itertools import combinations, combinations_with_replacement, product

from sympy import Matrix, Poly, expand, factor, groebner, prod, symbols

from verify_fourteen_five_cycle_second_jet import factors
from verify_fourteen_pendant_first_jet import coefficient_branch
from verify_fourteen_pendant_quotient_gap import small_factors
from verify_fourteen_pendant_mark_placement import (
    A, B, BASIS, C, COORDINATES, LAMBDA, PLANES, VERTICES, excludes,
    extra_support_needs, placements, plane_data, quotient_rows, square_images,
)

PATTERN_10000 = (1, 0, 0, 0, 0)
PATTERN_10011 = (1, 0, 0, 1, 1)
FIXED_SCALE_EXCLUSIONS = (
    ((1, 0, 0, 2, 1), (5,)),
    ((1, 0, 3, 1, 1), (4, 5)),
    ((1, 1, 3, 0, 1), (2, 3, 5)),
    ((1, 1, 3, 1, 1), (2, 3, 4, 5)),
)


def anchor_constraints(chart):
    points, images = chart
    basis = Matrix.hstack(*(points[v] for v in BASIS))
    answer = []
    for form in PLANES:
        normal = Matrix([form.diff(c) for c in COORDINATES])
        heights = {v: (normal.T * points[v])[0] for v in VERTICES}
        pivot = next(v for v in BASIS if heights[v])
        pivot_image = images[pivot, pivot] * normal / heights[pivot]
        columns = [
            (2 * images[tuple(sorted((v, pivot)))] * normal
             - heights[v] * pivot_image) / heights[pivot]
            for v in BASIS
        ]
        contraction = Matrix.hstack(*columns) * basis.inv()
        rows = {}
        for v in VERTICES:
            if heights[v]:
                continue
            wedge = Matrix.hstack(contraction * points[v], points[v])
            equations = {expand(wedge.extract(pair, (0, 1)).det())
                         for pair in combinations(range(4), 2)}
            rows[v] = sorted(equations - {0}, key=str)
        answer.append(rows)
    return answer


def check_low_generic_placements(pattern, branch, chart, triples, *, allowed=(), factor=factors, generic_counts=(0,)):
    equations, units, values = branch
    planes = plane_data(chart)
    anchors = anchor_constraints(chart)
    substitutions = {}

    def substitute(poly):
        if poly not in substitutions:
            substitutions[poly] = expand(poly.subs(values, simultaneous=True))
        return substitutions[poly]

    for triple in triples:
        for generic, counts, outside in placements(pattern[0], extra_support_needs(chart[0], triple)):
            if generic > max(generic_counts):
                break
            if generic not in generic_counts:
                continue
            if counts in allowed:
                continue
            fixed, options = [], []
            for idx, count in counts:
                scale, preserve, saturated = planes[idx]
                if count == 2:
                    fixed.extend(saturated)
                    fixed.extend(B[q] - scale for q in outside)
                else:
                    fixed.extend(preserve)
                    rows = anchors[idx]
                    options.append([
                        (True, [p for polys in rows.values() for p in polys], []),
                        *((False, [p for v, polys in rows.items() if v != omit for p in polys], [unit])
                          for omit in rows if omit != triple for unit in rows[omit]),
                    ])
            for blocks in product(*options):
                scalar_count = sum(flag for flag, _, _ in blocks) + sum(n == 2 for _, n in counts)
                if pattern != PATTERN_10000 and scalar_count > 1:
                    continue
                extra = fixed + [p for _, block, _ in blocks for p in block]
                nonzero = units + [substitute(p) for _, _, block in blocks for p in block]
                assert excludes(equations + sorted(set(map(substitute, extra)) - {0}, key=str),
                                nonzero, factor=factor, step_limit=24)
        print(''.join(map(str, pattern)), 'triple', triple,
              'placements for generic counts', generic_counts, 'restricted to', allowed, flush=True)


def check_10000_generic_mark(branch, chart):
    equations, _, values = branch
    s, t, u, v, b, c = symbols('s t u v b c')
    y, z, w, d = symbols('y z w d')
    scale_values = dict(zip(LAMBDA + A + B + C, (
        s*s, u*u, t*t, 1, v*v,
        0, 0, 0, 0, 0,
        b, s, s*v, t*u, t,
        c, 0, 0, 0, 0,
    )))
    coefficient_values = {value: scale_values[key] for key, value in values.items() if value.is_Symbol}
    variables = (s, t, u, v, b, c)

    def monic(poly):
        return Poly(poly, *variables).monic().as_expr()

    leaf_equations = {monic(p.subs(coefficient_values, simultaneous=True)) for p in equations}
    for p in (
        (s+t)*(t-1)**2, t*(t-1)**2*(u+1), (t-1)*(c*t+c+t*u*u-t),
        (s-1)**2*(s+t), (b-t)*(s-1), (s-1)*(c*s-c+s*u*u-s),
        -b*t*u+b+s*t-s+t*u-t, 2*c*t*u-2*c+t*u**3-t*u*u-t*u+t,
    ):
        assert monic(p) in leaf_equations

    rho = v*v*b*s/(t*t*u)
    target_y, target_z = b*y/rho, s*z/rho
    target_w = target_y + t*u*(w-y)/s
    difference = square_difference(chart, scale_values, rho, (y, z, w), (target_y, target_z, target_w))
    unit_factors = (u, v, b, c, u*u-b*b, y, z, w-y, w-z)
    branches = (
        {s: 1, t: -1, u: -1},
        {s: -1, t: 1, b: 1, c: (1-u*u)/2},
        {s: 1, t: 1, u: 1},
        {s: 1, t: 1, b: 1, c: (1-u*u)/2},
    )
    check_unit_ideals(difference, branches, d, unit_factors)
    print('10000 generic mark excluded in all four multiplier branches')


def square_difference(chart, scale_values, rho, source_coordinates, target_coordinates):
    y, z, w = source_coordinates
    target_y, target_z, target_w = target_coordinates
    source = Matrix([1+w, y, z, w])
    target = Matrix([1+target_w, target_y, target_z, target_w])
    images = chart[1]
    image = sum((
        (1 if i == j else 2)*source[i]*source[j]*images[BASIS[i], BASIS[j]]
        for i, j in combinations_with_replacement(range(4), 2)
    ), Matrix.zeros(4)).subs(scale_values, simultaneous=True)
    return image - rho*target*target.T


def check_unit_ideals(difference, branches, d, unit_factors):
    for case in branches:
        specialized = difference.subs(case, simultaneous=True)
        rows = [factor(specialized[i, j].together().as_numer_denom()[0])
                for i, j in combinations_with_replacement(range(4), 2)]
        rows.append(expand(d*prod(unit_factors).subs(case, simultaneous=True)-1))
        variables = sorted(set().union(*(row.free_symbols for row in rows)), key=str)
        assert list(groebner(rows, *variables, order='grevlex')) == [1]


def check_10011_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    assert all(excludes(equations, units + [values[key]-scale])
               for key in (LAMBDA[3], B[1]))
    assert excludes(equations, units + [values[B[4]]**2-scale**2])
    assert all(values[key] == scale for key in (LAMBDA[1], LAMBDA[2], LAMBDA[4], B[3]))

    l, a, e, b, c, t, y, z, w, d = symbols('l a e b c t y z w d')
    scale_values = dict(zip(LAMBDA + A + B + C, (
        l, 1, 1, 1, 1,
        0, a, e, 0, 0,
        b, 1, 1, 1, t,
        c, 0, 0, 0, 0,
    )))
    rho = b*t
    target_y, target_z = b*y/rho, z/rho
    target_w = target_y + w-y
    assert expand((rho*(1+(1-t)*(w-z)/z)-b).subs(t, -1)*z + 2*b*w) == 0
    assert expand((rho*target_y*(target_w-target_z)-t*y*(w-z)).subs(t, 1)
                  - (b-1)*y*w) == 0
    difference = square_difference(chart, scale_values, rho, (y, z, w), (target_y, target_z, target_w))
    check_unit_ideals(difference, ({t: -1, w: 0}, {t: 1, w: 0}, {t: 1, b: 1}), d,
                      (l, a, e, b, c, l-b*b, l-1, y, z, w-y, w-z))
    print('10011 generic mark excluded in all three multiplier branches')


def check_fixed_scale_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    assert scale.is_Symbol and values[C[2]] == 0
    normalization = {scale: 1}
    normalized = {key: value.subs(normalization) for key, value in values.items()}
    b12, b14, _, b23, b34 = (normalized[key] for key in B)
    y, z, w = symbols('y z w')
    rho = normalized[LAMBDA[4]]*b12*b14/(b23*b34)
    target_y, target_z = b12*y/rho, b14*z/rho
    target_w = target_y + b23*(w-y)/b14
    difference = square_difference(chart, normalized, rho, (y, z, w), (target_y, target_z, target_w))
    rows = [factor(difference[i, j].together().as_numer_denom()[0])
            for i, j in combinations_with_replacement(range(4), 2)]
    assert excludes([p.subs(normalization) for p in equations] + rows,
                    [p.subs(normalization) for p in units] + [y, z, w-y, w-z],
                    factor=small_factors, step_limit=75)



def main():
    chart = square_images()
    rows = quotient_rows()
    for pattern, check in ((PATTERN_10000, check_10000_generic_mark),
                           (PATTERN_10011, check_10011_generic_mark)):
        branch = coefficient_branch(pattern, rows)
        check_low_generic_placements(pattern, branch, chart, (2, 3, 4, 5))
        check(branch, chart)
    for pattern, triples in FIXED_SCALE_EXCLUSIONS:
        branch = coefficient_branch(pattern, rows)
        check_low_generic_placements(pattern, branch, chart, triples)
        check_fixed_scale_generic_mark(branch, chart)
    print('remaining marked orbits at most 49')


if __name__ == '__main__':
    main()
