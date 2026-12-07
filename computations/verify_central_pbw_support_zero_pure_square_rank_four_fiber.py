"""Check the rank-four slice support and a rank-six non-AS limit in its fiber."""

import sympy as sp

from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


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
    assert all(sum(row[letter] for row in torus) == 0 for letter in range(4))
    tensor = {}
    for word, label in classes.items():
        valuation = orders[label] + sum(row[letter] for row, letter in zip(torus, word))
        assert valuation >= 0
        if valuation == 0:
            tensor[word] = values[label]
    assert tensor == {word: 1 for word in diagonal | {
        (0, 3, 0, 1), (2, 1, 0, 1), (2, 3, 0, 3), (1, 0, 0, 3),
    }}

    relations = []
    for position in range(4):
        flattening = sp.zeros(16)
        for word, value in tensor.items():
            a, b, c, d = word[position:] + word[:position]
            flattening[4*a+b, 4*c+d] = value
        basis = sp.Matrix.hstack(*flattening.columnspace())
        assert basis.cols == 6
        relations.append(basis)
    counts = []
    for i in range(4):
        left = sp.kronecker_product(relations[i], sp.eye(4))
        right = sp.kronecker_product(sp.eye(4), relations[(i+1) % 4])
        counts.append(left.cols + right.cols - left.row_join(right).rank())
    assert counts == [8, 12, 9, 6]


if __name__ == "__main__":
    check()
    print("Rank-four diagonal slice support and a rank-six non-AS limit verified.")
