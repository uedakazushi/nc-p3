#!/usr/bin/env python3
"""Verify the square identities used to close the last four pendant orbits."""

from sympy import Matrix, cancel, expand, symbols

from verify_fourteen_pendant_first_jet import coefficient_branch
from verify_fourteen_pendant_generic_required import scaled_square_defect
from verify_fourteen_pendant_mark_placement import (
    A, B, C, LAMBDA, excludes, plane_data, quotient_rows, square_images,
)
from verify_fourteen_pendant_single_plane import square_difference


def check_10131(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    a, g, d, u, v, q, c, t = (values[key] for key in (A[1], A[2], A[3], A[4], LAMBDA[3],
                                                        LAMBDA[2], C[0], B[4]))
    coefficients = LAMBDA + A + B + C
    expected = (scale-a-g, scale-2*d, q, v, scale,
                0, a, g, d, u, scale, scale, scale, scale, t, c, 0, 0, 0, 0)
    assert all(excludes(equations, units + [values[key]-target])
               for key,target in zip(coefficients, expected))
    assert excludes(equations + [a*g*d*u*c], units)
    positive = equations + [t-scale]
    assert excludes(positive, units+[expand((v-scale)*(d-c))])
    assert excludes(positive, units+[expand((v-scale)*(q+u-scale))])

    a, g, d, u, v, q, c, t, x, y, z, w = symbols("a g d u v q c t x y z w")
    normalized = dict(zip(coefficients, (
        1-a-g, 1-2*d, q, v, 1, 0, a, g, d, u,
        1, 1, 1, 1, t, c, 0, 0, 0, 0,
    )))
    difference = square_difference(chart, normalized, 1/t, (y,z,w), (t*y,t*z,t*y+w-y))
    assert cancel(difference[0,1]-difference[0,2]-(t-1)*y*(w-y))==0
    positive_defect = difference.subs(t,1)
    assert cancel(positive_defect[2,2]-positive_defect[0,1]-(w-z)*(v-1)*(y-z))==0
    assert cancel(positive_defect[1,1]-positive_defect[0,1]-2*y*(c+d*(w-y)))==0
    assert cancel(positive_defect[0,1].subs({z:y,w:y-1,q:1-u},simultaneous=True)+u*y*y)==0

    normalized = {key: (value.subs({v:1,t:1}) if hasattr(value,'subs') else value)
                  for key,value in normalized.items()}
    assert all(expand(p.subs(normalized,simultaneous=True))==0 for p in plane_data(chart)[4][2])
    m = scaled_square_defect(chart, Matrix([x,y,z,w]), normalized, 1)
    X = x-w
    h = (q-1)*(w*y+w*z-y*z)+2*u*y*(w-z)
    top = (g-a)*(w-y)*(w-z)-2*a*X*(w-z)-(a+g)*X*X
    second = 2*y*(c*X+d*(w-y))
    assert expand(m[0,1]-h)==0
    assert expand(m[0,0]-m[0,1]-top)==0
    assert expand(m[1,1]-m[0,1]-second)==0
    assert expand(h.subs({x:1+w,z:y,w:y-1},simultaneous=True)
                  -((q-1)*y*y-2*(q-1+u)*y))==0


def check_13131(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    coefficients = LAMBDA + A + B + C
    a, b, g, d, e, c, f, q = (values[key] for key in (*A,C[0],C[3],LAMBDA[2]))
    expected = (scale-a-b-g, scale-2*d, q, scale, scale,
                a, b, g, d, e, scale, scale, scale, scale, scale, c, 0, 0, f, 0)
    assert all(excludes(equations, units + [values[key]-target])
               for key,target in zip(coefficients, expected))
    assert excludes(equations, units+[expand((d-c)*(q-scale+2*f))])
    assert excludes(equations+[a*b*g*d*e*c*f],units)

    a,b,g,d,e,c,f,q,x,y,z,w=symbols("a b g d e c f q x y z w")
    normalized = dict(zip(coefficients, (
        1-a-b-g, 1-2*d, q, 1, 1, a, b, g, d, e,
        1, 1, 1, 1, 1, c, 0, 0, f, 0,
    )))
    assert all(expand(p.subs(normalized,simultaneous=True))==0 for p in plane_data(chart)[4][2])
    m = scaled_square_defect(chart, Matrix([x,y,z,w]), normalized, 1)
    X = x-w
    h = (q-1)*(w*y+w*z-y*z)+2*e*y*(w-z)+2*f*z*(w-y)
    top = ((g-a-b)*(w-y)*(w-z)+2*a*y*X+2*b*z*X
           -2*(a+b)*w*X-(a+b+g)*X*X)
    second = 2*y*(c*X+d*(w-y))
    assert expand(m[0,1]-h)==0
    assert expand(m[0,0]-m[0,1]-top)==0
    assert expand(m[1,1]-m[0,1]-second)==0
    assert expand(h.subs(q,1-2*f)-2*y*((e-f)*w-e*z))==0
    assert expand(top.subs(x,y)-(y-w)*(y-z)*(a-b-g))==0
    assert expand(top.subs(g,a-b)+2*(x-y)*(-a*w+a*x+b*w-b*z))==0
    assert expand(second.subs(c,d)-2*d*y*(x-y))==0
    assert expand(h.subs({z:y,w:y-1},simultaneous=True)
                  -((q-1)*y*y-2*(q-1+e+f)*y))==0


def main():
    rows, chart = quotient_rows(), square_images()
    check_10131(coefficient_branch((1,0,1,3,1), rows), chart)
    check_13131(coefficient_branch((1,3,1,3,1), rows), chart)
    print("square and contraction identities verified for the final four pendant orbits")


if __name__ == '__main__':
    main()
