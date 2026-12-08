"""Check two arithmetic-weight rank-five charts and their central quadrics."""

from collections import defaultdict

from sympy import Matrix, Poly, Rational, diff, discriminant, expand, hessian, linsolve, symbols

from verify_central_pbw_commutative_arithmetic_weights import (
    graph_coefficients, normal_form_reductions, overlap_equations,
)
from verify_central_pbw_commutative_jacobian_limits import (
    PAIRS, SYMMETRIC_PAIRS, VARIABLES, brackets, initial_form, symmetric_words,
)
from verify_central_pbw_commutative_rank_six_limit import transform


X, Y, Z, W = VARIABLES
T, U, V = symbols("t u v")


def check_normalization(leading, targets, shifts):
    a, b, c = symbols("a b c")
    changes = (
        Matrix([[1,0,0,0],[a,1,0,0],[0,b,1,0],[0,0,c,1]]),
        Matrix([[1,0,0,0],[0,1,0,0],[a,0,1,0],[0,b,0,1]]),
        Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0],[a,0,0,1]]),
    )
    assert len(shifts) == len(targets)
    for change, selected, expected in zip(changes, targets, shifts):
        image = transform(leading, change)
        values = tuple(Poly(image[i], *VARIABLES).coeff_monomial(m) for i, m in selected)
        assert values == expected(a, b, c)


def check_lift(leading, gauges, solutions):
    coefficients = graph_coefficients(leading)
    for loss, expected in solutions.items():
        ordered_names, values = expected
        equations = overlap_equations(coefficients)[loss]
        equations += [symbols(name) for name in gauges.get(loss, ())]
        variables = [symbols(name) for name in ordered_names]
        assert set(variables) == set().union(*(eq.free_symbols for eq in equations)) - {T}
        if variables:
            actual = [tuple(value.subs(symbols("a2303"), T)
                            if T in values else value for value in row)
                      for row in linsolve(equations, variables)]
            assert actual == [values]
            substitutions = dict(zip(variables, values))
            coefficients = {key: value.subs(substitutions) for key, value in coefficients.items()}
        else:
            assert not equations
    return coefficients


def central_matrix(coefficients):
    _, normal_form = normal_form_reductions(coefficients)
    rows = []
    for a in range(4):
        columns = []
        for i, j in SYMMETRIC_PAIRS:
            column = defaultdict(lambda: 0)
            for word, coefficient in symmetric_words(VARIABLES[i]*VARIABLES[j]).items():
                for term, value in normal_form((a,) + word).items():
                    column[term] += coefficient*value
                for term, value in normal_form(word + (a,)).items():
                    column[term] -= coefficient*value
            columns.append(column)
        terms = sorted(set().union(*(column.keys() for column in columns)))
        rows.extend([[expand(column[term]) for column in columns] for term in terms])
    return Matrix(rows)


def pivot_minor(matrix, substitutions):
    sample = matrix.subs(substitutions)
    columns = sample.rref()[1]
    rows = sample[:, columns].T.rref()[1]
    return expand(matrix.extract(rows, columns).det())


def check():
    first_gauges = {
        3: ("a0200", "a0301"), 4: ("a0300", "a1200"), 5: ("a1300",),
    }
    first_solutions = {
        3: (("a0200","a0301","a1201","a1302","a1311","a2303","a2312"), (0,)*7),
        4: (("a0300","a1200","a1301","a2302","a2311"), (0,)*5),
        5: (("a1300","a2301"), (0,0)),
        6: (("a2300",), (0,)),
    }
    for f in (0, -Rational(1,2)):
        leading = (X**2, X*Y, 0, (1-2*f)*X*Z+f*Y**2, (1+2*f)*X*W, (1+2*f)*Y*W)
        check_normalization(leading, (
            ((1, X**2),(2, X*Y)), ((2, X**2),(3, X**2)), ((4, X**2),)),
            (lambda a,b,c: (a-b,-c), lambda a,b,c: (-b,2*(1-f)*a),
             lambda a,b,c: (2*(f+1)*a,)))
        coefficients = check_lift(leading, first_gauges, first_solutions)
        assert all(value == 0 for (pair,i,j), value in coefficients.items() if sum(pair)-i-j > 1)

    leading = (0, X*Y, X*Z, -Y**2, -Y*Z, -Y*W)
    permutation = Matrix([[0,0,0,1],[1,0,0,0],[0,-1,0,0],[0,0,1,0]])
    assert transform(leading, permutation) == [X**2, X*Y, 0, X*Z, X*W, Y*W]
    check_normalization(leading, (((1,X**2),(2,X*Y)), ((2,X**2),(5,Y**2))),
                        (lambda a,b,c: (a,b-c), lambda a,b,c: (a,-2*b)))
    coefficients = check_lift(leading, {3: ("a0200","a0301"), 4: ("a0300","a2311")}, {
        3: (("a0200","a0301","a1201","a1302","a1311","a2303","a2312"), (0,0,T,T,0,T,0)),
        4: (("a0300","a1200","a1301","a2302","a2311"), (0,)*5),
        5: (("a1300",), (0,)),
    })
    coefficients = {key: value.subs({symbols("a2301"): U, symbols("a2300"): V})
                    for key, value in coefficients.items()}
    central = central_matrix(coefficients)
    assert pivot_minor(central, {T:0,U:1,V:0}) == 8*U
    assert pivot_minor(central.subs(U, 0), {T:0,V:0}) == 4
    center = (X*Y-T*X**2/2, -V*X**2-2*W*Y+Y**2/4+Z**2)
    for element in center:
        polynomial = Poly(element, *VARIABLES)
        vector = Matrix([polynomial.coeff_monomial(VARIABLES[i]*VARIABLES[j])
                         for i,j in SYMMETRIC_PAIRS])
        assert all(expand(value) == 0 for value in central.subs(U,0)*vector)
    a,b = symbols("a b")
    assert expand(hessian(a*center[0]+b*center[1], VARIABLES).det()) == expand(8*b**3*(a*T+2*b*V))

    for weights, first, second, t, v in (
        ((0,0,1,2), X*Y-X**2/2+Z**2+W**2, Z**2/2-Y*W, 1,0),
        ((0,-1,0,1), X*Y+Z**2+W**2, Z**2/2-Y*W-X**2/2, 0,1),
    ):
        determinant = Poly(hessian(first+a*second, VARIABLES).det(), a)
        assert determinant.degree() in (3,4) and discriminant(determinant) != 0
        wa, fa = initial_form(first, weights)
        wb, gb = initial_form(second, weights)
        m = sum(weights)-wa-wb
        assert m > 0 and 5*m > max(weights[i]+weights[j] for i,j in PAIRS)-2*min(weights)
        assert brackets(fa,gb) == [0,X*Y,X*Z,-Y**2+t*X*Y,-Y*Z+t*X*Z,-Y*W+t*X*W+v*X**2]


if __name__ == "__main__":
    check()
    print("Arithmetic rank-five normal forms, central quadrics, and Jacobian realizations verified.")
