"""Check the rank-four slice support and rank-six non-AS limits in its fiber."""

import sympy as sp

from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def limit_tensor(classes, torus, orders, values):
    assert all(sum(row[letter] for row in torus) == 0 for letter in range(4))
    tensor = {}
    for word, label in classes.items():
        valuation = orders[label] + sum(row[letter] for row, letter in zip(torus, word))
        assert valuation >= 0
        if valuation == 0:
            tensor[word] = values[label]
    return tensor


def relation_spaces(tensor):
    relations = []
    for position in range(4):
        flattening = sp.zeros(16)
        for word, value in tensor.items():
            a, b, c, d = word[position:] + word[:position]
            flattening[4*a+b, 4*c+d] = value
        basis = sp.Matrix.hstack(*flattening.columnspace())
        assert basis.cols == 6
        relations.append(basis)
    return relations


def extend(spaces):
    intersections = []
    for position in range(4):
        left = sp.kronecker_product(spaces[position], sp.eye(4))
        right = sp.kronecker_product(sp.eye(4), spaces[(position+1) % 4])
        kernel = left.row_join(-right).nullspace()
        intersections.append(
            left * sp.Matrix.hstack(*(v[:left.cols, 0] for v in kernel))
            if kernel else sp.zeros(left.rows, 0)
        )
    return intersections


def check():
    classes = {tuple((letter-j) % 4 for j, letter in enumerate(word)): label
               for word, label in CLASSES.items()}
    diagonal = {(letter,)*4 for letter in range(4)}
    assert {word for word, label in classes.items() if label == 4} == diagonal
    for word in classes.keys() - diagonal:
        assert max(word.count(letter) for letter in range(4)) <= 2

    torus = ((0, 0, -1, 0), (0, 1, 1, 0), (-2, 0, 0, 0), (2, -1, 0, 0))
    orders = (3, 2, 6, 4, 0, 4)
    values = (1, 1, 2, 1, 1, 1)
    tensor = limit_tensor(classes, torus, orders, values)
    assert tensor == {word: 1 for word in diagonal | {
        (0, 3, 0, 1), (2, 1, 0, 1), (2, 3, 0, 3), (1, 0, 0, 3),
    }}

    assert [space.cols for space in extend(relation_spaces(tensor))] == [8, 12, 9, 6]

    torus = ((0, -1, 0, 0), (1, 2, 1, 0), (1, 2, 1, 0), (-2, -3, -2, 0))
    tensor = limit_tensor(classes, torus, (2, 2, 4, 2, 0, 4), (1, 1, 2, 1, 1, 2))
    expected_words = "0301 2321 1030 1232 0332 0031 1021 1322 1331 1201 2330 2231 1300"
    expected = {tuple(map(int, word)): 1 for word in expected_words.split()}
    expected.update(dict.fromkeys(diagonal, 1))
    expected[(1, 3, 3, 1)] = 2
    assert tensor == expected
    cubic = extend(relation_spaces(tensor))
    assert [space.cols for space in cubic] == [4, 4, 4, 4]
    assert [space.cols for space in extend(cubic)] == [2, 1, 2, 1]


if __name__ == "__main__":
    check()
    print("Rank-four diagonal slice support and rank-six non-AS limits verified.")
