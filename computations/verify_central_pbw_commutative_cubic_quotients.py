"""Compute the degree-two centers of the six unstable ternary cubic graphs."""

from itertools import combinations_with_replacement, product

from sympy import Matrix, Poly, diff, symbols, zeros


VARIABLES = symbols("x y z")
CYCLIC_PAIRS = ((1, 2), (2, 0), (0, 1))


def symmetric_words(quadratic):
    words = {}
    for powers, coefficient in Poly(quadratic, *VARIABLES).terms():
        if coefficient == 0:
            continue
        a, b = (i for i, power in enumerate(powers) for _ in range(power))
        if a == b:
            words[a, b] = coefficient
        else:
            words[a, b] = words[b, a] = coefficient / 2
    return words


def center_dimension(cubic):
    words = tuple(product(range(3), repeat=3))
    index = {word: i for i, word in enumerate(words)}
    relation_rows = []
    for i, (a, b) in enumerate(CYCLIC_PAIRS):
        relation = {word: -value for word, value in
                    symmetric_words(diff(cubic, VARIABLES[i])).items()}
        relation[a, b] = relation.get((a, b), 0) + 1
        relation[b, a] = relation.get((b, a), 0) - 1
        for c in range(3):
            left = [0] * len(words)
            right = [0] * len(words)
            for word, coefficient in relation.items():
                left[index[(c,) + word]] = coefficient
                right[index[word + (c,)]] = coefficient
            relation_rows.extend((left, right))

    quotient = Matrix.hstack(*Matrix(relation_rows).nullspace()).T
    assert quotient.rows == 10
    commutator_blocks = []
    for a in range(3):
        columns = []
        for b, c in combinations_with_replacement(range(3), 2):
            vector = zeros(len(words), 1)
            for word, coefficient in symmetric_words(VARIABLES[b]*VARIABLES[c]).items():
                vector[index[(a,) + word]] += coefficient
                vector[index[word + (a,)]] -= coefficient
            columns.append(quotient * vector)
        commutator_blocks.append(Matrix.hstack(*columns))
    return 6 - Matrix.vstack(*commutator_blocks).rank()


if __name__ == "__main__":
    x, y, z = VARIABLES
    cubics = (0, z**3, y*z**2, y*z*(y+z), x*z**2+y**3, z*(x*z+y**2))
    assert [center_dimension(cubic) for cubic in cubics] == [6, 1, 0, 0, 0, 0]
    print("Degree-two center dimensions of the six ternary cubic graphs verified.")
