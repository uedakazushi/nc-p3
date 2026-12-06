#!/usr/bin/env python3
"""Require a generic extra mark in all 47 remaining pendant orbits."""

from collections import Counter
from itertools import combinations_with_replacement

from sympy import Matrix, cancel, expand, symbols

from verify_fourteen_pendant_mark_placement import (
    A, B, BASIS, C, COORDINATES, FIXED_SCALE_EXCLUSIONS, LAMBDA, P2_P4_EXCLUSIONS, PLANES,
    SCALAR_PLANE_EXCLUSIONS, excludes, plane_data, quotient_rows, square_images,
)
from verify_fourteen_pendant_quotient_gap import (
    ROLES, forced_scalar, remaining_marked_orbits, scalar_conditions, small_factors,
)
from verify_fourteen_pendant_single_plane import (
    square_difference,
    FIXED_SCALE_EXCLUSIONS as SINGLE_PLANE_EXCLUSIONS,
    PATTERN_10000, PATTERN_10011, check_zero_generic_placements,
)

# Plane indices are X=0, Y=0, Z=0, W=Y, W=Z, as in the placement verifier.
XY_WITH_Z_OR_WZ = (((0, 1), (1, 1), (2, 2)), ((0, 1), (1, 1), (4, 2)))
XZ_WITH_WZ = (((0, 1), (2, 1), (4, 2)),)
SATURATED_EXCEPTIONS = {
    ("10111", 3): XY_WITH_Z_OR_WZ,
    ("10111", 5): XY_WITH_Z_OR_WZ,
    ("12031", 5): XZ_WITH_WZ,
    ("12131", 5): XZ_WITH_WZ,
    ("40000", 2): (((0, 1), (1, 1), (2, 2)), ((0, 1), (1, 2), (2, 1))),
}


def prior_exclusions():
    # These exclusions are certified by the placement, single-plane and four-plane verifiers.
    placement = P2_P4_EXCLUSIONS | FIXED_SCALE_EXCLUSIONS | SCALAR_PLANE_EXCLUSIONS
    placement |= {(label, i) for label, indices in (
        ("40020", (4,)), ("40031", (4, 5)), ("43030", (2, 5)),
        ("40001", (2, 3, 5)), ("10001", (2, 3, 5)), ("10301", (5,)),
    ) for i in indices}
    single_plane = {
        ("".join(map(str, pattern)), i)
        for pattern, indices in (
            (PATTERN_10000, (2, 3, 4, 5)), (PATTERN_10011, (2, 3, 4, 5)),
            *SINGLE_PLANE_EXCLUSIONS,
        )
        for i in indices
    }
    assert len(placement) == 31 and len(single_plane) == 18
    result = placement | single_plane | {("10311", 2), ("11301", 4)}
    assert len(result) == 51
    return result


def scaled_square_defect(chart, point, normalized, scale):
    images = chart[1]
    image = sum((
        (1 if i == j else 2)*point[i]*point[j]*images[BASIS[i], BASIS[j]]
        for i, j in combinations_with_replacement(range(4), 2)
    ), Matrix.zeros(4))
    return image.subs(normalized, simultaneous=True) - scale*point*point.T


def check_saturated_exception(label, counts, branch, chart):
    equations, units, values = branch
    planes = plane_data(chart)
    saturated = next(i for i, n in counts if n == 2)
    b15 = values[B[2]]
    assert b15.is_Symbol
    normalized = {key: p.subs(b15, 1) for key, p in values.items()}
    scale = normalized[planes[saturated][0]]
    equations = [p.subs(b15, 1) for p in equations] + [
        expand(p.subs(normalized, simultaneous=True))
        for idx, n in counts for p in planes[idx][n]
    ]
    units = [p.subs(b15, 1) for p in units]
    y, z, w = symbols("y z w")
    if label == "40000":
        idx = next(i for i, n in counts if i != 0 and n == 1)
        point, support = (Matrix([1+w, 0, z, w]), (z, w)) if idx == 1 else (
            Matrix([1+w, y, 0, w]), (y, w)
        )
    else:
        point, support = Matrix([w, 1, z, w]), (z, w-1, w-z)
    height = PLANES[saturated].subs(dict(zip(COORDINATES, point)), simultaneous=True)
    units += list(support) + [height]
    if label != "12131":
        difference = scaled_square_defect(chart, point, normalized, scale)
        square_rows = [expand(difference[i, j])
                       for i, j in combinations_with_replacement(range(4), 2)]
        assert excludes(equations + square_rows, units, factor=small_factors, step_limit=100)
        return

    a, d, e, c, f = (normalized[key] for key in (A[1], A[3], A[4], C[0], C[3]))
    coefficients = LAMBDA + A + B + C
    expected = (1-2*a, 1-2*d, 1-2*e, 1, 1,
                0, a, a, d, e, 1, 1, 1, 1, 1, c, 0, 0, f, 0)
    identities = [normalized[key]-target for key, target in zip(coefficients, expected)]
    identities.extend((scale-1, (d-c)*(e-f)))
    assert all(excludes(equations, units + [expand(p)]) for p in identities)
    assert excludes(equations + [a*d*f], units)

    x, a, d, e, c, f = symbols("x a d e c f")
    local = dict(zip(coefficients, (
        1-2*a, 1-2*d, 1-2*e, 1, 1,
        0, a, a, d, e, 1, 1, 1, 1, 1, c, 0, 0, f, 0,
    )))
    leaf = scaled_square_defect(chart, Matrix([x, y, z, 1]), local, 1)
    assert expand(leaf[0, 1] + 2*z*(e-f+f*y)) == 0
    assert expand(leaf[0, 0].subs(z, 0) + 2*a*x*(x-1)) == 0
    assert expand(leaf[1, 1].subs({x: 0, z: 0, c: d}) + 2*d*y*y) == 0
    outside_mark = scaled_square_defect(chart, point, local, 1)
    assert expand(outside_mark[0, 1].subs(e, f) + 2*f*z) == 0


def check_10111_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    expected = (LAMBDA[2], LAMBDA[3], LAMBDA[4], B[0], B[1], B[3])
    assert all(excludes(equations, units + [values[key]-scale]) for key in expected)
    assert excludes(equations, units + [values[B[4]]**2-scale**2])
    t, y, z, w = symbols("t y z w")
    denominator = 1 + (1-t)*(w-z)/z
    assert cancel((denominator-t).subs(t, -1) - 2*w/z) == 0
    target_y, target_z = t*y, t*z
    target_w = target_y + w-y
    assert expand((target_y*(target_w-target_z)-y*(w-z)).subs({t: -1, w: 0})
                  - 2*y*y) == 0
    positive_branch = (equations + [values[B[4]]-scale], units, values)
    assert forced_scalar(positive_branch, scalar_conditions((1, 2), chart))



def check_10320_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    coefficients = LAMBDA + A + B + C
    d, a, c, e, t = (values[key] for key in (A[3], A[4], C[0], C[4], B[4]))
    expected = (scale, scale-2*d, scale, scale, scale,
                0, 0, 0, d, a, scale, scale, scale, scale, t, c, 0, 0, 0, e)
    assert all(excludes(equations, units + [expand(values[key]-target)])
               for key, target in zip(coefficients, expected))
    assert excludes(equations + [a], units)

    d, a, c, e, t, y, z, w = symbols("d a c e t y z w")
    normalized = dict(zip(coefficients, (
        1, 1-2*d, 1, 1, 1, 0, 0, 0, d, a,
        1, 1, 1, 1, t, c, 0, 0, 0, e,
    )))
    difference = square_difference(chart, normalized, 1/t, (y, z, w),
                                   (t*y, t*z, t*y + w-y))
    assert cancel(difference[0, 1]-difference[0, 2] - (t-1)*y*(w-y)) == 0
    assert cancel(difference[0, 1].subs(t, 1) - 2*a*y*(w-z)) == 0



def check_4001_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    b, r, t, c = (values[key] for key in (B[0], B[1], B[4], C[2]))
    identities = [values[key]-scale for key in (*LAMBDA[1:4], B[3])]
    identities.extend((values[LAMBDA[0]]*scale-b*b, values[LAMBDA[4]]-scale+2*c,
                       t*t-scale*scale))
    assert all(excludes(equations, units + [p]) for p in identities)
    assert excludes(equations + [t+scale], units + [r-scale])
    assert excludes(equations + [b*b-r*r], units)

    a, g, b, r, c, t, y, z, w = symbols("a g b r c t y z w")
    normalized = dict(zip(LAMBDA + A + B + C, (
        b*b, 1, 1, 1, 1-2*c, 0, a, g, 0, 0,
        b, r, 1, 1, t, 0, 0, c, 0, 0,
    )))
    denominator = 1 + (1-t)*(w-z)/z
    rho = b*r/denominator
    target_y, target_z = denominator*y/r, denominator*z/b
    target_w = target_y + (w-y)/r
    q34 = rho*target_y*(target_w-target_z) - t*y*(w-z)
    difference = square_difference(chart, normalized, rho, (y, z, w),
                                   (target_y, target_z, target_w))
    assert cancel(q34.subs(t, 1) - (b-r)*y*w/r) == 0
    assert cancel(difference[1, 1].subs({t: 1, w: 0}) - (r-b)*y*y/r) == 0

    negative = {t: -1, r: 1}
    assert cancel(difference[1, 1].subs(negative) - y*y*(1-b*(2*w/z-1))) == 0
    forced_w = (b+1)*z/(2*b)
    assert cancel(q34.subs(negative).subs(w, forced_w) - (b-1)*y*(forced_w-y)) == 0



def check_12000_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    identities = [values[key]-scale for key in (LAMBDA[0], *LAMBDA[2:], B[0], B[4])]
    identities.append(values[B[1]]**2-scale*scale)
    assert all(excludes(equations, units + [p]) for p in identities)
    assert excludes(equations + [values[C[3]]], units)
    u, c, f, p, r, y, z, w = symbols("u c f p r y z w")
    q34 = (r/p)*(p*y/r)*(p*w/r-p*z)-y*(w-z)
    assert cancel(q34.subs(r, 1) - (p-1)*y*(w-z)) == 0
    normalized = dict(zip(LAMBDA + A + B + C, (
        1, u, 1, 1, 1, 0, 0, 0, 0, 0,
        1, r, 1, p, 1, c, 0, 0, f, 0,
    )))
    difference = square_difference(chart, normalized, r/p, (y, z, w),
                                   (p*y/r, p*z, p*w/r))
    assert cancel(difference[0, 1].subs({r: 1, p: 1})-2*f*z*(w-y)) == 0
    negative = difference.subs(r, -1)
    assert cancel(negative[0, 2] - z*(2*f*(w-y)-(p-1)*w)) == 0
    assert cancel(negative[2, 2] - z*(2*f*(w-y)+(p+1)*z)) == 0
    assert cancel(negative[0, 3] - (2*f*z*(w-y)+(p+1)*w*w)) == 0



def check_outer_diagonal_generic_mark(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    e = values[C[4]]
    identities = [values[key]-scale for key in (*B, LAMBDA[4])]
    identities += [values[C[2]], values[LAMBDA[3]]-scale+2*e]
    assert all(excludes(equations, units + [p]) for p in identities)
    assert excludes(equations + [e], units)

    y, z, w = symbols("y z w")
    point = Matrix([1+w, y, z, w])
    normalized = {key: value.subs(scale, 1) for key, value in values.items()}
    # The generic mark and its image agree since all mixed scales and lambda5 are 1.
    difference = scaled_square_defect(chart, point, normalized, 1)
    assert expand(difference[2, 2]-difference[0, 1] - 2*normalized[C[4]]*z*(w-z)) == 0



def main():
    rows, chart = quotient_rows(), square_images()
    excluded = prior_exclusions()
    seen = set()
    counts = Counter()
    further_excluded = {}
    checks = {"10111": check_10111_generic_mark, "10320": check_10320_generic_mark,
              "40010": check_4001_generic_mark, "40011": check_4001_generic_mark,
              "12000": check_12000_generic_mark,
              **dict.fromkeys(("12331", "13321", "13331"), check_outer_diagonal_generic_mark)}
    for pattern, triple, branch in remaining_marked_orbits(rows, chart):
        label = "".join(map(str, pattern))
        key = (label, triple)
        if key in excluded:
            seen.add(key)
            continue
        allowed = SATURATED_EXCEPTIONS.get(key, ())
        check_zero_generic_placements(pattern, branch, chart, (triple,),
                                      allowed=allowed, factor=small_factors)
        for signature in allowed:
            check_saturated_exception(label, signature, branch, chart)
        counts[ROLES[triple]] += 1
        if label in checks:
            if label not in further_excluded:
                further_excluded[label] = []
                checks[label](branch, chart)
            further_excluded[label].append(triple)
        print(label, triple, "requires a generic extra mark", flush=True)
    assert seen == excluded
    assert counts == {"leaf": 19, "far": 7, "near": 21}
    print("all 47 incoming orbits require a generic extra mark")
    assert {label: sorted(sites) for label, sites in further_excluded.items()} == {
        "10111": [3, 4, 5], "10320": [3, 4, 5],
        "40010": [2, 3, 4, 5], "40011": [2, 3, 4, 5],
        "12000": [3, 5], "12331": [5], "13321": [5], "13331": [5],
    }
    print("nineteen further orbits excluded; remaining marked orbits at most 28")


if __name__ == "__main__":
    main()
