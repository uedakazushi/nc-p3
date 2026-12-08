"""Verify the Jacobian limit pencils, commutator ranks, and quadratic centers."""

from itertools import combinations, combinations_with_replacement, product

from sympy import Matrix, Poly, diff, discriminant, expand, hessian, symbols, zeros


VARIABLES = symbols("x y z w")
PAIRS = tuple(combinations(range(4), 2))
SYMMETRIC_PAIRS = tuple(combinations_with_replacement(range(4), 2))


def brackets(first, second):
    grad_first = [diff(first, v) for v in VARIABLES]
    grad_second = [diff(second, v) for v in VARIABLES]
    result = []
    for i, j in PAIRS:
        k, l = sorted(set(range(4)) - {i, j})
        result.append(expand((-1)**(i+j+1) * (
            grad_first[k]*grad_second[l] - grad_first[l]*grad_second[k]
        )))
    return result


def symmetric_words(quadratic):
    words = {}
    for powers, coefficient in Poly(quadratic, *VARIABLES).terms():
        if coefficient == 0:
            continue
        i, j = (i for i, power in enumerate(powers) for _ in range(power))
        if i == j:
            words[i, j] = coefficient
        else:
            words[i, j] = words[j, i] = coefficient / 2
    return words


def cubic_relations(commutators):
    words = tuple(product(range(4), repeat=3))
    index = {word: i for i, word in enumerate(words)}
    relation_rows = []
    for (i, j), commutator in zip(PAIRS, commutators):
        relation = {word: -value for word, value in symmetric_words(commutator).items()}
        relation[i, j] = relation.get((i, j), 0) + 1
        relation[j, i] = relation.get((j, i), 0) - 1
        for a in range(4):
            left = [0] * len(words)
            right = [0] * len(words)
            for word, coefficient in relation.items():
                left[index[(a,) + word]] = coefficient
                right[index[word + (a,)]] = coefficient
            relation_rows.extend((left, right))

    return Matrix(relation_rows)


def quadratic_center(commutators):
    words = tuple(product(range(4), repeat=3))
    index = {word: i for i, word in enumerate(words)}
    quotient = Matrix.hstack(*cubic_relations(commutators).nullspace()).T
    assert quotient.rows == 20
    monomials = tuple(VARIABLES[i]*VARIABLES[j] for i, j in SYMMETRIC_PAIRS)
    commutator_blocks = []
    for a in range(4):
        columns = []
        for monomial in monomials:
            vector = zeros(len(words), 1)
            for word, coefficient in symmetric_words(monomial).items():
                vector[index[(a,) + word]] += coefficient
                vector[index[word + (a,)]] -= coefficient
            columns.append(quotient * vector)
        commutator_blocks.append(Matrix.hstack(*columns))
    return [
        sum(c*m for c, m in zip(vector, monomials))
        for vector in Matrix.vstack(*commutator_blocks).nullspace()
    ]


def initial_form(polynomial, weights):
    terms = Poly(polynomial, *VARIABLES).terms()
    degrees = [sum(a*b for a, b in zip(power, weights)) for power, _ in terms]
    degree = min(degrees)
    result = Poly.from_dict(
        {power: coefficient for (power, coefficient), weight in zip(terms, degrees)
         if weight == degree}, VARIABLES
    )
    return degree, result.as_expr()


def check():
    x, y, z, w = VARIABLES
    a, b = symbols("a b")
    cases = (
        ((0, 0, 1, 1), x*x+y*y+z*z+w*w, x*z+2*y*w,
         4, (x*x+y*y, x*z+2*y*w), False),
        ((0, 1, 1, 2), x*y+y*y+z*z+w*w, x*w+z*z,
         5, (x*y, x*w+x*x/4+z*z), True),
        ((0, 1, 1, 2), x*y+y*y+z*z+w*w, x*w+y*y+z*z,
         5, (x*y, x*w+x*x/4+y*y+z*z), False),
    )
    for weights, first, second, rank, central_basis, singular_pencil in cases:
        determinant = Poly(hessian(first+b*second, VARIABLES).det(), b)
        assert determinant.degree() in (3, 4)
        assert discriminant(determinant) != 0

        degree_first, initial_first = initial_form(first, weights)
        degree_second, initial_second = initial_form(second, weights)
        m = sum(weights) - degree_first - degree_second
        loss = max(weights[i]+weights[j] for i, j in PAIRS) - 2*min(weights)
        assert m > 0 and 5*m > loss

        commutators = brackets(initial_first, initial_second)
        coefficients = Matrix([
            [Poly(bracket, *VARIABLES).coeff_monomial(VARIABLES[i]*VARIABLES[j])
             for bracket in commutators]
            for i, j in SYMMETRIC_PAIRS
        ])
        assert coefficients.rank() == rank
        center = quadratic_center(commutators)
        assert len(center) == 2
        center_rows = Matrix([
            [Poly(q, *VARIABLES).coeff_monomial(VARIABLES[i]*VARIABLES[j])
             for i, j in SYMMETRIC_PAIRS]
            for q in center + list(central_basis)
        ])
        assert center_rows.rank() == 2
        assert (expand(hessian(a*center[0]+b*center[1], VARIABLES).det()) == 0) == singular_pencil


if __name__ == "__main__":
    check()
    print("Jacobian limits of ranks four and five and their quadratic centers verified.")
