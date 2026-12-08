"""Verify the exceptional arithmetic rank-five reductions."""

from sympy import Matrix, Poly, expand, linsolve, symbols

from verify_central_pbw_commutative_arithmetic_weights import graph_coefficients, overlap_equations
from verify_central_pbw_commutative_jacobian_limits import brackets, PAIRS, SYMMETRIC_PAIRS, VARIABLES
from verify_central_pbw_commutative_rank_five_arithmetic import central_matrix, pivot_minor
from verify_central_pbw_commutative_rank_six_limit import transform


X,Y,Z,W = VARIABLES


def stages(coefficients, conditions, fixed=()):
    for loss, gauges, variables, answer in conditions:
        equations = overlap_equations(coefficients)[loss]
        equations += [symbols(name) for name in gauges]
        unknowns = [symbols(name) for name in variables]
        assert set(unknowns) == set().union(*(eq.free_symbols for eq in equations)) - set(fixed)
        renaming = {}
        if symbols("d") in answer:
            renaming[symbols("a2312")] = -symbols("d")
        if symbols("h") in answer:
            renaming[symbols("a1302")] = symbols("h")
        actual = [tuple(value.subs(renaming) for value in row)
                  for row in linsolve(equations, unknowns)]
        assert actual == [answer]
        subs = dict(zip(unknowns, answer))
        coefficients = {key: value.subs(subs) for key, value in coefficients.items()}
    assert not any(overlap_equations(coefficients).values())
    return coefficients


def coefficient_matrix(commutators):
    return {
        (pair, i, j): Poly(b, *VARIABLES).coeff_monomial(VARIABLES[i]*VARIABLES[j])
        for pair, b in zip(PAIRS, commutators)
        for i, j in SYMMETRIC_PAIRS
    }


def check_first_nonzero():
    c,d,h = symbols("c d h")
    leading = [X**2,0,c*X*Z,X*Z,X*W+c*Y*Z,-c*Z**2]
    coefficients = stages(graph_coefficients(leading), [
        (3, ("a0200",), ("a0200","a0301","a1201","a1311","a2303","a2312"),
         (0,d,0,0,0,-d)),
        (4, ("a0300","a1200"), ("a0300","a1200","a1301","a2302","a2311"), (0,)*5),
        (5, ("a1300",), ("a1300","a2301"), (0,0)),
        (6, (), ("a2300",), (0,)),
    ], (c,d))
    coefficients = {key: value.subs(symbols("a1302"),h) for key,value in coefficients.items()}
    result = [X**2,0,c*X*Z+d*X*Y,X*Z,X*W+c*Y*Z+h*X*Z,-c*Z**2-d*Y*Z]
    assert coefficients == coefficient_matrix(result)
    center = central_matrix(coefficients)
    assert pivot_minor(center, {c:0,d:1,h:1}) == -8*d**3*h

    # At rank four the lower xy coefficient in [x,w] is zero.
    assert pivot_minor(center.subs(d, 0), {c:1,h:1}) == 16*c**2*h
    assert [value.subs({d:0,h:0}) if hasattr(value, "subs") else value
            for value in result] == brackets(X*Z, X*W-c*Y*Z)

    # Scale to d=1; map the parameter-v normal form to this graph.
    change = Matrix([[0,0,1,0],[1,0,0,0],[0,-1,-c,0],[0,0,0,1]])
    original = [0,X*Y,X*Z,-Y**2,-Y*Z,-Y*W+c**2*X**2]
    assert transform(original,change) == [value.subs({d:1,h:0}) if hasattr(value,"subs")
                                          else value for value in result]


def check_first_two_zero():
    u,v,h,p = symbols("u v h p")
    graphs = (
        [0,X**2,X*Z,-X*Y,-Y*Z,X*W+v*X*Y+u*X**2+p*Y**2],
        [0,X**2,X*Z,X*Y+h*X**2,Y*Z+h*X*Z,-Z**2+3*X*W+v*X*Y+u*X**2+p*Y**2],
    )
    for g, result in zip((0,-1), graphs):
        coefficients = graph_coefficients([0,0,X*Z,0,-(1+2*g)*Y*Z,g*Z**2])
        coefficients = {key: value.subs(symbols("a0200"),1) for key,value in coefficients.items()}
        if g == 0:
            third = (3, ("a0301","a1302"), ("a0301","a1201","a1302","a1311","a2303","a2312"),
                     (0,-1,0,-symbols("a2312")/2,1,symbols("a2312")))
            fourth = (4, ("a0300",), ("a0300","a1200","a1301","a2302","a2312"),
                      (0,0,-symbols("a2302"),symbols("a2302"),0))
        else:
            third = (3, ("a0301",), ("a0301","a1201","a1311","a2303","a2312"),
                     (0,1,-symbols("a2312")/2,3,symbols("a2312")))
            fourth = (4, ("a0300",), ("a0300","a1200","a1301","a1302","a2302","a2312"),
                      (0,h,-symbols("a2302"),h,symbols("a2302"),0))
        coefficients = stages(coefficients, [
            third, fourth, (5, (), ("a2302",), (0,)), (6, (), ("a1300",), (0,)),
        ])
        coefficients = {key: value.subs({symbols("a2300"):u,symbols("a2301"):v,symbols("a2311"):p})
                        for key,value in coefficients.items()}
        assert coefficients == coefficient_matrix(result)
        center = central_matrix(coefficients)
        if g == 0:
            assert pivot_minor(center, {u:0,v:1,h:0,p:0}) == -8*v
            change = Matrix([[0,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,0,1]])
            assert transform([0,X*Y,X*Z,-Y**2,-Y*Z,-Y*W-p*X**2], change) == [
                value.subs({u:0,v:0}) if hasattr(value,"subs") else value for value in result
            ]
        else:
            assert pivot_minor(center, {u:0,v:0,h:0,p:0}) == 64


def check_sparse_leading_cases():
    d, f, g, e = symbols("d f g e")
    for leading in ((0,X*Y,0,-Y**2,0,-Y*W), (0,X*Y,d*Y**2,0,0,Y*W)):
        equations = overlap_equations(graph_coefficients(leading))[3]
        assert symbols("a1302") in equations
    for leading, required in (
        ((0,0,X*Z+d*Y**2,0,-(1+2*g)*Y*Z,g*Z**2), [-symbols("a1201")*d]),
        ((0,0,0,e*X*Z+f*Y**2,-e*X*W-2*g*Y*Z,2*f*Y*W+g*Z**2),
         [e, -symbols("a0301")*e-2*g]),
    ):
        coefficients = {
            key: value.subs(symbols("a0200"), 1)
            for key,value in graph_coefficients(leading).items()
        }
        equations = overlap_equations(coefficients)[3]
        assert all(item in equations or -item in equations for item in required)


if __name__ == "__main__":
    check_first_nonzero()
    check_first_two_zero()
    check_sparse_leading_cases()
    print("Exceptional arithmetic rank-five reductions and their central obstructions verified.")
