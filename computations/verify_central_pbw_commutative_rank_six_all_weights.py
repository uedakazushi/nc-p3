"""Eliminate non-arithmetic support patterns at full commutator rank."""

from sympy import I, Matrix, Poly, Rational, expand, groebner, hessian, linsolve, simplify, sqrt, symbols, sympify

from verify_central_pbw_commutative_arithmetic_weights import overlap_equations
from verify_central_pbw_commutative_jacobian_limits import (
    PAIRS, SYMMETRIC_PAIRS, VARIABLES, brackets, quadratic_center,
)
from verify_central_pbw_commutative_rank_six_limit import substitute, transform


a, b, c, d, e, f, g, l, n, r = symbols("a b c d e f g l n r")
alpha, beta, gamma, delta, epsilon = symbols("alpha beta gamma delta epsilon")
s, h = symbols("s h")

NAMES = {
    "0100": a, "0201": b, "0211": alpha,
    "0302": c, "0311": d, "0312": beta, "0322": gamma, "0301": s,
    "1202": e, "1211": f, "1203": delta,
    "1303": l, "1312": n, "1322": epsilon, "1302": h,
    "2313": r, "2322": g,
}
TRACE = {l: 2*a-e, n: -c-2*g, r: b+2*f}


def graph(weights):
    result = {}
    for pair in PAIRS:
        for i, j in SYMMETRIC_PAIRS:
            name = "".join(map(str, pair + (i, j)))
            weight = sum(weights[k] for k in pair) - weights[i] - weights[j]
            result[pair, i, j] = (
                NAMES.get(name, symbols("a"+name)) if weight > 0 else sympify(0)
            )
    return result


def equations(coefficients, assumptions, losses, weights=(0, 1, 2, 3)):
    coefficients = {
        key: value.subs(TRACE, simultaneous=True).subs(assumptions, simultaneous=True)
        for key, value in coefficients.items()
    }
    grouped = overlap_equations(coefficients, weights)
    return [equation for loss in losses for equation in grouped[loss]]


def contains(eqs, consequences):
    variables = sorted(set().union(*(expr.free_symbols for expr in eqs + consequences)), key=str)
    ideal = groebner(eqs, *variables)
    assert all(ideal.reduce(expr.expand())[1] == 0 for expr in consequences)


def check_support_conditions():
    gap_weights = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))
    expected = {
        "0211": (-1, 1, 0), "0312": (-1, 0, 1), "0322": (-1, -1, 1),
        "1203": (1, 0, -1), "1322": (0, -1, 1),
    }
    found = {}
    for pair in PAIRS:
        for i, j in SYMMETRIC_PAIRS:
            difference = tuple(gap_weights[pair[0]][k] + gap_weights[pair[1]][k]
                               - gap_weights[i][k] - gap_weights[j][k] for k in range(3))
            if sum(difference) <= 0 and max(difference) > 0:
                found["".join(map(str, pair + (i, j)))] = difference
    assert found == expected


def check_left_chambers():
    both = graph((0, 4, 6, 9))
    contains(equations(both, {}, (1,)), [b*epsilon])
    both = graph((0, 2, 5, 6))
    contains(equations(both, {}, (1,)), [
        c*delta, alpha*(-c-2*g),
        alpha*(e-2*a)+d*delta,
    ])
    normalized = {a: 1, alpha: 1, delta: 1, c: 0, g: 0, d: 2-e}
    contains(equations(both, normalized, (2,)), [s+2*f+b*e-b, h+e**2-2*e])


def check_right_chambers():
    all_extras = graph((0, 1, 3, 8))
    contains(equations(all_extras, {}, (0, 1)), [gamma*e, alpha*(e-2*a)])
    contains(equations(all_extras, {alpha: 0, e: 0}, (0, 1)), [gamma*f])
    contains(equations(all_extras, {gamma: 0}, (0, 1)), [
        alpha*epsilon, alpha*(e-2*a), beta*e-b*epsilon,
    ])
    contains(equations(all_extras, {gamma: 0, alpha: 0}, (1,)), [beta*f])
    contains(equations(all_extras, {gamma: 0, beta: 0, epsilon: 0}, (1,)), [
        alpha*(2*a-e), alpha*(-c-2*g),
    ])

    right = graph((0, 1, 2, 4))
    normalized = {a: 1, b: 1, beta: 1, f: 0, epsilon: e}
    contains(equations(right, normalized, (2,), (0, 1, 2, 4)), [e-1])

def check_second_lift():
    x, y, z, w = VARIABLES
    weights = (0, 1, 2, 4)
    leading = [x*x, x*y, y*z, x*z, x*w+z*z, y*w]
    q, p = symbols("q p")
    changes = (
        Matrix([[1,0,0,0],[q,1,0,0],[0,p,1,0],[0,0,0,1]]),
        Matrix([[1,0,0,0],[0,1,0,0],[q,0,1,0],[0,0,p,1]]),
        Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,q,0,1]]),
        Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0],[q,0,0,1]]),
    )
    targets = (
        ((5, x*w), (5, z*z)), ((2, x*y), (3, x*x)),
        ((2, x*x),), ((4, x*x),),
    )
    shifts = ((q-p, -p), (q-p, 2*q), (-q,), (2*q,))
    for change, entries, expected in zip(changes, targets, shifts):
        image = transform(leading, change)
        assert tuple(Poly(image[row], *VARIABLES).coeff_monomial(term)
                     for row, term in entries) == expected

    coefficients = {}
    for pair, polynomial in zip(PAIRS, leading):
        for i, j in SYMMETRIC_PAIRS:
            name = "a" + "".join(map(str, pair + (i, j)))
            loss = sum(weights[k] for k in pair) - weights[i] - weights[j]
            if loss > 1:
                value = symbols(name)
            elif loss == 1:
                value = Poly(polynomial, *VARIABLES).coeff_monomial(VARIABLES[i]*VARIABLES[j])
            else:
                value = sympify(0)
            coefficients[pair, i, j] = value
    gauges = {
        3: ("a2303", "a2322"), 4: ("a0301", "a1200"),
        5: ("a0300",), 6: ("a1300",),
    }
    expected = {3: (0,)*7, 4: (0,)*5, 5: (0,)*4, 6: (0, -Rational(1,16)), 7: (0,)}
    for loss, solution in expected.items():
        eqs = overlap_equations(coefficients, weights)[loss]
        eqs += [symbols(name) for name in gauges.get(loss, ())]
        unknowns = sorted(set().union(*(eq.free_symbols for eq in eqs)), key=str)
        assert len(unknowns) == len(solution)
        assert list(linsolve(eqs, unknowns)) == [solution]
        substitutions = dict(zip(unknowns, solution))
        coefficients = {key: value.subs(substitutions) for key, value in coefficients.items()}
    assert not any(overlap_equations(coefficients, weights).values())

    first = y*y - 2*x*z + w*w
    second = z*z - 2*x*w
    root = (-1+I*sqrt(3))/2
    change = Matrix.hstack(
        Matrix([0,1,0,0]), *(Matrix([1,0,-rho,-rho**2]) for rho in (1, root, root**2)),
    ).applyfunc(expand)
    diagonal = [
        simplify(q/(4*change.det())).expand()
        for q in brackets(substitute(first, change), substitute(second, change))
    ]
    inverse = change.inv().applyfunc(simplify)
    assert all(simplify(q-r/4) == 0 for q, r in
               zip(transform(diagonal, inverse), brackets(first, second)))
    squares = []
    for i, j, k in ((1,2,3), (2,3,1), (3,1,2)):
        p, q = (0, i), tuple(sorted((j, k)))
        value = diagonal[PAIRS.index(p)].coeff(VARIABLES[j]*VARIABLES[k])
        other = diagonal[PAIRS.index(q)].coeff(x*VARIABLES[i])
        squares.append(expand(value*other*(1 if j < k else -1)/4))
    assert expand(sum(squares)) == 0 and all(squares)
    third = transform([v if p in ((0,3), (1,2)) else 0
                       for p, v in zip(PAIRS, diagonal)], inverse)
    multiplier = -squares[0]*squares[1]/2
    assert simplify(third[5].coeff(x,2)) == 0
    assert simplify(multiplier*third[4].coeff(x,2)) == Rational(1,32)
    assert simplify(multiplier*third[5].coeff(x*y)) == -Rational(1,32)

    graph = leading.copy()
    graph[5] -= x*y/16
    center = quadratic_center(graph)
    assert center == [x*x/4-2*x*z+y*y, -2*w*x+x*z/2+z*z]
    u, v = symbols("u v")
    assert expand(hessian(u*center[0]+v*center[1], VARIABLES).det()) == -16*u*v**3


if __name__ == "__main__":
    check_support_conditions()
    check_left_chambers()
    check_right_chambers()
    check_second_lift()
    print("Rank-six Sklyanin attraction has two weighted normal forms.")
