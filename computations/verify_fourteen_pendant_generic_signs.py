#!/usr/bin/env python3
"""Check twenty-four further exclusions among the 28 marked pendant orbits."""

from sympy import Matrix, Poly, cancel, expand, symbols

from verify_fourteen_pendant_first_jet import coefficient_branch
from verify_fourteen_pendant_generic_required import scaled_square_defect
from verify_fourteen_pendant_mark_placement import (
    A, B, C, LAMBDA, excludes, plane_data, quotient_rows, square_images,
)
from verify_fourteen_pendant_quotient_gap import forced_scalar, scalar_conditions, small_factors
from verify_fourteen_pendant_single_plane import (
    anchor_constraints, check_low_generic_placements, check_unit_ideals, square_difference,
)


def check_10331(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    q, v, d, u, c, e, t = (values[key] for key in (LAMBDA[2], LAMBDA[3], A[3], A[4], C[0], C[4], B[4]))
    identities = [values[key]-scale for key in (B[0], B[1], B[3], LAMBDA[4])]
    identities += [values[LAMBDA[0]]+values[A[1]]+values[A[2]]-scale, values[LAMBDA[1]]+2*d-scale]
    assert all(excludes(equations, units+[p]) for p in identities)
    assert all(values[key] == 0 for key in (A[0], C[1], C[2], C[3]))
    assert excludes(equations + [e*u*d], units)
    positive = equations + [t-scale]
    assert excludes(positive, units + [expand((v-scale)*(d-c))])
    assert excludes(positive, units + [expand((v-scale)*(q+u-scale)+e*(q-scale))])

    a, g, d, u, v, q, c, e, t, y, z, w, k = symbols("a g d u v q c e t y z w k")
    normalized = dict(zip(LAMBDA + A + B + C, (
        1-a-g, 1-2*d, q, v, 1, 0, a, g, d, u,
        1, 1, 1, 1, t, c, 0, 0, 0, e,
    )))
    defect = square_difference(chart, normalized, 1/t, (y, z, w), (t*y, t*z, t*y+w-y))
    assert expand(defect[0, 1]-defect[0, 2]-(t-1)*y*(w-y)) == 0
    positive_defect = defect.subs(t, 1)
    assert expand(positive_defect[2, 2]-positive_defect[0, 1]-(w-z)*((v-1)*(y-z)+2*e*y)) == 0
    assert expand((positive_defect[1, 1]-positive_defect[0, 1]).subs(c, d)-2*d*y*(w-y+1)) == 0
    row = positive_defect[0, 1].subs({w: y-1, z: k*y}, simultaneous=True)
    assert cancel(row/y-(((q-1)+2*u*(1-k))*y-(q-1)*(1+k)-2*u)) == 0
    assert expand(((q-1)+2*u*(1-k)).subs(u, -(q-1)*(1+k)/2)-(q-1)*k*k) == 0


def check_40000(branch, chart):
    equations, units, values = branch
    r, t, u, b, l, c, s = symbols("r t u b l c s")
    coefficients = LAMBDA + A + B + C
    normalized = dict(zip(coefficients, (
        r*r, u*u, t*t, 1, l, 0, 0, 0, 0, 0,
        b, r, s, t*u, t, 0, 0, c, 0, 0,
    )))
    parameter_values = {value: normalized[key] for key, value in values.items() if value.is_Symbol}
    variables = (r, t, u, b, l, c, s)

    def monic(poly):
        return Poly(poly, *variables).monic().as_expr()

    leaf_equations = {monic(p.subs(parameter_values, simultaneous=True)) for p in equations}
    for condition in (
        b*b-r*r*u*u, t*(u-1)**2*(u+1), t*(t-1)**2*(u+1),
        (r+t)*(t-1)**2, (b-t)*(r-1), (r-1)**2*(r+t),
        -b*t*u+b+r*t-r+t*u-t,
    ):
        assert monic(condition) in leaf_equations

    y, z, w, inverse = symbols("y z w inverse")
    denominator = t*t+(t*t-t*u)*(w-y)/y+(t*t-t)*(w-z)/z
    rho = b*r/denominator
    target_y, target_z = b*y/rho, r*z/rho
    target_w = target_y+t*u*(w-y)/r
    defect = square_difference(chart, normalized, rho, (y, z, w), (target_y, target_z, target_w))
    cases = (
        ({u: -1, r: 1, t: -1, b: 1}, ()),
        ({u: -1, r: 1, t: -1, b: -1}, ()),
        ({u: 1, r: -1, t: 1, b: 1}, ()),
        ({u: -1, r: -1, t: 1, b: 1}, ()),
        ({u: 1, r: 1, t: 1, b: -1}, ()),
        ({u: -1, r: 1, t: 1, b: 1}, ()),
    )
    q34 = rho*target_y*(target_w-target_z)-t*y*(w-z)
    outer_rows = Matrix.zeros(4)
    outer_rows[1, 1], outer_rows[2, 2], outer_rows[0, 1] = defect[1, 1], defect[2, 2], q34
    unit_factors = (r, t, b, y, z, w-y, w-z, denominator.together().as_numer_denom()[0])
    for case, extra in cases:
        check_unit_ideals(outer_rows, (case,), inverse, unit_factors + extra)

    # The continuous sign case is not empty at the level of a single extra mark.
    continuous = {u: -1, r: -t, b: t}
    relation = (t-1)*y+(t+1)*z
    mixed = -w*y-w*z+y*z
    assert cancel(q34.subs(continuous, simultaneous=True)-t*mixed*relation/z) == 0
    assert cancel(defect[2, 2].subs(continuous, simultaneous=True)
                  + relation*(t*mixed+y*(w-z))/y) == 0
    fixed_y = -(t+1)*z/(t-1)
    continuous_defect = defect.subs(continuous, simultaneous=True).subs(y, fixed_y)
    assert cancel(continuous_defect[0, 0]-(t*t-1)*(w-z+1)*(w-fixed_y+1)) == 0
    assert cancel(continuous_defect[0, 3].subs(w,z-1)+z*(s-t)*(t+1)/(t-1)) == 0
    assert cancel(continuous_defect[0, 3].subs(w,fixed_y-1)-z*(s+t)) == 0
    for fixed_w, fixed_s in ((z-1,t), (fixed_y-1,-t)):
        final_row = cancel(continuous_defect[3,3].subs({w:fixed_w,s:fixed_s},simultaneous=True))
        assert final_row.diff(z,2) == 0
        assert cancel(final_row.subs(z,0)-(l-1)) == 0

    # In the omitted all-positive case, the square defect is supported on v5².
    positive = {r: 1, t: 1, u: 1, b: 1}
    fixed = {key: value.subs(positive) if hasattr(value, "subs") else value
             for key, value in normalized.items()}
    for equation in scalar_conditions((1, 5), chart):
        assert expand(equation.subs(fixed, simultaneous=True)) == 0


def check_11131_line(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    coefficients = LAMBDA + A + B + C
    a, b, c, d, e = (values[key] for key in A)
    expected = (scale-a-b-c, scale-2*d, scale-2*e, scale, scale,
                a, b, c, d, e, scale, scale, scale, scale, scale, d, 0, 0, 0, 0)
    assert all(excludes(equations, units + [values[key]-target])
               for key, target in zip(coefficients, expected))
    assert excludes(equations + [b*d*e], units)

    a, b, c, d, e, x, y, z, w, eps = symbols("a b c d e x y z w eps")
    normalized = dict(zip(coefficients, (
        1-a-b-c, 1-2*d, 1-2*e, 1, 1, a, b, c, d, e,
        1, 1, 1, 1, 1, d, 0, 0, 0, 0,
    )))
    difference = square_difference(chart, normalized, 1, (y, z, w), (y, z, w))
    assert expand(difference[0, 1]+2*e*w*z) == 0
    assert expand(difference[1, 1]-difference[0, 1]+2*d*y*(y-w-1)) == 0
    assert expand(difference[0, 0].subs({w: 0, y: 1})+(z-1)*(a-b-c)) == 0
    # When a=b+c the generic marks lie on w=0, x1=y. The double at v4
    # is tangent to that line, as seen from transverse square coefficients.
    tangent_point = Matrix([eps*x, eps*y, 1, eps*w])
    leaf_defect = scaled_square_defect(chart, tangent_point, normalized, 1).subs(a, b+c)
    assert expand(leaf_defect[0, 1]).coeff(eps) == -2*e*w
    assert expand(expand(leaf_defect[0, 0].subs(w, 0)).coeff(eps) - 2*b*(x-y)) == 0


def check_11131_triple(chart):
    a, b, c, d, e, x, y, w = symbols("a b c d e x y w")
    normalized = dict(zip(LAMBDA + A + B + C, (
        1-a-b-c, 1-2*d, 1-2*e, 1, 1, a, b, c, d, e,
        1, 1, 1, 1, 1, d, 0, 0, 0, 0,
    )))
    defect = scaled_square_defect(chart, Matrix([x, y, 1, w]), normalized, 1)
    assert expand(defect[0,1]+2*e*w) == 0
    assert expand(defect[1,1].subs(w,0)-2*d*y*(x-y)) == 0
    first = -a*x*x+2*a*x*y-a*y-b*x*x+2*b*x-b*y-c*x*x+c*y
    assert expand(defect[0,0].subs(w,0)-first) == 0
    assert expand(first.subs(a,b+c)-2*(x-y)*(b-(b+c)*x)) == 0



def check_10031(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    assert all(excludes(equations, units+[values[key]-scale])
               for key in (LAMBDA[1], LAMBDA[2], LAMBDA[4], B[3]))
    assert excludes(equations + [values[A[4]]*values[C[0]]], units)
    l, v, a, g, u, b, r, t, c, y, z, w = symbols("l v a g u b r t c y z w")
    normalized = dict(zip(LAMBDA + A + B + C, (
        l, 1, 1, v, 1, 0, a, g, 0, u,
        b, r, 1, 1, t, c, 0, 0, 0, 0,
    )))
    rho = b*r/t
    target_y, target_z, target_w = t*y/r, t*z/b, (w+(t-1)*y)/r
    defect = square_difference(chart, normalized, rho, (y, z, w), (target_y, target_z, target_w))
    assert cancel(defect[1, 1]-defect[0, 1] - y*((b-r)*(w-y)+2*c*r)/r) == 0
    k = symbols("k")
    q34 = rho*target_y*(target_w-target_z)-t*y*(w-z)
    assert cancel((q34*r/y).subs(y,w-k) - ((b-r)*t*w + b*(1-t)*k)) == 0
    denominator = 1+(1+2*u-t)*(w-z)/z
    assert cancel(z*(denominator-t)-(2*u*(w-z)-(t-1)*w)) == 0



def check_unit_cycle_scales(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    identities = [values[key]-scale for key in (LAMBDA[1], LAMBDA[3], LAMBDA[4], B[1], B[3], B[4])]
    identities.extend((values[LAMBDA[2]]-scale+2*values[C[3]], values[C[2]], values[A[3]]))
    assert all(excludes(equations, units+[p]) for p in identities)
    assert excludes(equations + [values[A[4]]*values[C[0]]], units)
    l, a, g, h, u, b, c, f, y, z, w = symbols("l a g h u b c f y z w")
    normalized = dict(zip(LAMBDA + A + B + C, (
        l, 1, 1-2*f, 1, 1, a, g, h, 0, u,
        b, 1, 1, 1, 1, c, 0, 0, f, 0,
    )))
    rho = b
    target_y, target_z, target_w = y, z/b, w
    q34 = rho*target_y*(target_w-target_z)-y*(w-z)
    assert cancel(q34-(b-1)*y*w) == 0
    denominator = 1-2*f+2*(u-f)*(w-z)/z
    assert cancel(z*(denominator-1)-2*(u*(w-z)-f*w)) == 0
    defect = square_difference(chart, normalized, rho, (y,z,w),
                               (target_y,target_z,target_w)).subs(b,1)
    assert cancel(defect[1,1]-defect[0,1]-2*c*y) == 0



def check_13301(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    e = values[C[4]]
    identities = [values[key]-scale for key in (LAMBDA[2], LAMBDA[4], B[0], B[1], B[4])]
    identities += [values[LAMBDA[3]]-scale+2*e, values[C[2]]]
    assert all(excludes(equations, units+[p]) for p in identities)
    assert excludes(equations + [e], units)

    p, y, z, w = symbols("p y z w")
    q34 = (1/p)*(p*y)*(p*w-p*z)-y*(w-z)
    assert cancel(q34-(p-1)*y*(w-z)) == 0
    b23 = values[B[3]]
    normalized = {key: val.subs({scale:1,b23:1}, simultaneous=True) for key, val in values.items()}
    point = Matrix([1+w, y, z, w])
    difference = scaled_square_defect(chart, point, normalized, 1)
    assert expand(difference[2,2]-difference[0,1]-2*normalized[C[4]]*z*(w-z)) == 0



def check_12131(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    a, d, e, c, f, q = (values[key] for key in (A[1], A[3], A[4], C[0], C[3], LAMBDA[2]))
    coefficients = LAMBDA + A + B + C
    expected = (scale-2*a, scale-2*d, q, scale, scale,
                0, a, a, d, e, scale, scale, scale, scale, scale, c, 0, 0, f, 0)
    assert all(excludes(equations, units+[values[key]-target])
               for key,target in zip(coefficients,expected))
    assert excludes(equations, units+[expand((d-c)*(q-scale+2*f))])
    assert excludes(equations+[a*d*e*c*f],units)
    a, d, e, c, f, q, x, y, z, w = symbols("a d e c f q x y z w")
    normalized = dict(zip(coefficients, (
        1-2*a, 1-2*d, q, 1, 1, 0, a, a, d, e, 1, 1, 1, 1, 1, c, 0, 0, f, 0,
    )))
    defect = square_difference(chart, normalized, 1, (y,z,w), (y,z,w))
    assert expand(defect[0,0]-defect[0,1]-2*a*(z-w-1)) == 0
    assert expand(defect[1,1]-defect[0,1]-2*y*(c+d*(w-y))) == 0
    assert expand(defect[0,1].subs({q:1-2*f,w:z-1},simultaneous=True)+2*y*(f*z+e-f)) == 0
    assert expand(defect[0,1].subs({y:z,w:z-1},simultaneous=True)
                  - z*((q-1)*z-2*(q-1+e+f))) == 0
    planes = plane_data(chart)
    normal_rows = [expand(row.subs(normalized,simultaneous=True)) for row in planes[2][1]]
    assert normal_rows and all(expand(2*row-q-2*e+1)==0 for row in normal_rows)
    anchors = anchor_constraints(chart)[2]
    assert any(expand(row.subs(normalized,simultaneous=True).subs(q,1-2*e)+2*f)==0
               for row in anchors[2])
    assert any(expand(row.subs(normalized,simultaneous=True).subs(q,1-2*e)-2*(f-e))==0
               for row in anchors[5])
    assert expand(defect[0,1].subs({q:1-2*e,f:e},simultaneous=True)+2*e*y*z)==0
    assert all(expand(row.subs(normalized,simultaneous=True))==0 for row in planes[4][2])

    leaf = scaled_square_defect(chart, Matrix([x,y,z,1]), normalized, 1)
    assert expand(leaf[0,0]-leaf[0,1]+2*a*(x-1)*(x-z))==0
    assert expand((leaf[1,1]-leaf[0,1]).subs(x,z)-2*y*(d-c+c*z-d*y))==0
    assert expand(leaf[0,1]-((q-1+2*e)*y+(q-1+2*f)*z-(q-1+2*e+2*f)*y*z))==0
    line_mark = scaled_square_defect(chart, Matrix([x,0,z,0]), normalized, 1)
    assert expand(line_mark[0,2])==0 and expand(line_mark[2,2])==0
    assert expand(line_mark[0,0]+2*a*x*(x-z))==0



def main():
    rows, chart = quotient_rows(), square_images()
    check_10331(coefficient_branch((1, 0, 3, 3, 1), rows), chart)
    check_40000(coefficient_branch((4, 0, 0, 0, 0), rows), chart)
    print("10331 excluded; 40000 admits at most one generic mark", flush=True)
    pattern = (4, 0, 0, 0, 0)
    branch = coefficient_branch(pattern, rows)
    check_low_generic_placements(pattern, branch, chart, (3,), factor=small_factors, generic_counts=(1,))
    equations, units, values = branch
    # Only u=-1, r=-t, b=t with t != ±1 can contribute a generic mark.
    restricted = (
        equations + [values[B[1]]+values[B[0]], values[B[3]]+values[B[0]],
                     values[LAMBDA[1]]-values[LAMBDA[3]]],
        units + [values[B[3]]-values[LAMBDA[3]]],
        values,
    )
    check_low_generic_placements(pattern, restricted, chart, (2, 5), factor=small_factors,
                                 generic_counts=(1,))
    pattern = (1, 1, 1, 3, 1)
    branch = coefficient_branch(pattern, rows)
    check_low_generic_placements(pattern, branch, chart, (5,), factor=small_factors, generic_counts=(1,))
    check_11131_line(branch, chart)
    check_low_generic_placements(pattern, branch, chart, (4,), factor=small_factors,
                                 generic_counts=(1,), allowed=(((2,1),(4,2)),))
    check_11131_triple(chart)
    pattern = (1, 0, 0, 3, 1)
    branch = coefficient_branch(pattern, rows)
    check_10031(branch, chart)
    check_low_generic_placements(pattern, branch, chart, (2, 4, 5), factor=small_factors,
                                 generic_counts=(1,))
    for pattern in ((1, 2, 0, 3, 1), (1, 3, 0, 2, 0), (1, 3, 0, 3, 1)):
        check_unit_cycle_scales(coefficient_branch(pattern, rows), chart)
    check_13301(coefficient_branch((1, 3, 3, 0, 1), rows), chart)
    pattern = (1, 2, 1, 3, 1)
    branch = coefficient_branch(pattern, rows)
    check_12131(branch, chart)
    check_low_generic_placements(pattern, branch, chart, (4,), factor=small_factors,
                                 generic_counts=(1,), allowed=(((2,1),(4,2)),))
    check_low_generic_placements(pattern, branch, chart, (5,), factor=small_factors,
                                 generic_counts=(1,), allowed=(
        ((0,1),(2,1),(4,1)), ((0,1),(2,1),(4,2)), ((0,1),(4,2)),
        ((2,1),(4,2)),
    ))
    print("twenty-four further marked orbits excluded; remaining marked orbits at most 4")


if __name__ == "__main__":
    main()
