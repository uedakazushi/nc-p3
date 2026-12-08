"""Check the fifth-order correction in the rank-six Sklyanin limit."""

from sympy import I, Integer, Matrix, Poly, Rational, diff, expand, hessian, symbols, sympify

from verify_central_pbw_commutative_jacobian_limits import (
    PAIRS, SYMMETRIC_PAIRS, VARIABLES, brackets, cubic_relations, quadratic_center,
)


def substitute(polynomial, change):
    substitution = dict(zip(VARIABLES, change * Matrix(VARIABLES)))
    return expand(sympify(polynomial).xreplace(substitution))


def transform(graph, change):
    inverse = change.inv()
    return [
        expand(sum(
            inverse.extract(pair, source).det() * substitute(coefficient, change)
            for source, coefficient in zip(PAIRS, graph)
        ))
        for pair in PAIRS
    ]


def check():
    x, y, z, w = VARIABLES
    first = 2*x*w + 2*y*z
    initial_second = 2*x*z + y*y
    lifted_second = initial_second + w*w
    gram_first = hessian(first, VARIABLES) / 2
    gram_second = hessian(lifted_second, VARIABLES) / 2
    q = symbols("q")
    assert (gram_first.inv()*gram_second).charpoly(q).as_expr() == q**4 - 1

    change = Matrix([[root**(-i) for root in (Integer(1), I, Integer(-1), -I)]
                     for i in range(4)])
    diagonal = [
        expand(value / change.det())
        for value in brackets(substitute(first, change), substitute(lifted_second, change))
    ]
    assert transform(diagonal, change.inv()) == brackets(first, lifted_second)

    squares = []
    for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        first_value = diagonal[PAIRS.index((0, i))].coeff(VARIABLES[j]*VARIABLES[k])
        second_value = diagonal[PAIRS.index(tuple(sorted((j, k))))].coeff(x*VARIABLES[i])
        squares.append(expand(first_value*second_value*(1 if j < k else -1) / 4))
    assert squares == [8*I, -16*I, 8*I]

    third_pair = [value if pair in ((0, 3), (1, 2)) else 0
                  for pair, value in zip(PAIRS, diagonal)]
    unbalanced = transform(third_pair, change.inv())
    correction = expand(-squares[0]*squares[1]*unbalanced[-1].coeff(x, 2) / 2)
    assert correction == -64

    graph = brackets(first, initial_second)
    graph[-1] += correction*x*x
    assert graph == [-4*x*x, 4*x*y, 4*x*z-4*y*y, -4*x*z,
                     -4*w*x+4*y*z, 4*w*y-4*z*z-64*x*x]
    assert Matrix([
        [Poly(value, *VARIABLES).coeff_monomial(VARIABLES[i]*VARIABLES[j])
         for i, j in SYMMETRIC_PAIRS]
        for value in graph
    ]).rank() == 6
    assert quadratic_center(graph) == [4*x*x+2*x*z+y*y, w*x-4*x*y+y*z]

    brackets_by_pair = dict(zip(PAIRS, graph))
    def adjoint(i, polynomial):
        return expand(sum(
            (brackets_by_pair.get((i, j), 0) - brackets_by_pair.get((j, i), 0))
            * diff(polynomial, v)
            for j, v in enumerate(VARIABLES)
        ))

    assert adjoint(1, graph[-1]) - adjoint(2, graph[-2]) + adjoint(3, graph[3]) == -1024*x**3

    pencil = brackets(first, initial_second)
    pencil[-1] += q*x*x
    relations = cubic_relations(pencil)
    sample = relations.subs(q, 0)
    columns = sample.rref()[1]
    rows = sample[:, columns].T.rref()[1]
    assert len(columns) == len(rows) == 45
    minor = relations.extract(rows, columns).det(method="domain-ge")
    assert expand(minor - 2**29*(q+64)*(q+128)*(3*q+320)) == 0
    for exceptional in (-128, -Rational(320, 3)):
        assert relations.subs(q, exceptional).rank() >= 45
    assert relations.subs(q, -64).rank() == 44


if __name__ == "__main__":
    check()
    print("The rank-six limit, its Jacobi defect and its unique cubic-flat correction verified.")
