"""Check the rank-four diagonal representative and its diagonal stabilizer lattice."""

from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def check():
    support = {word for word, label in CLASSES.items() if label == 4}
    diagonal = {tuple((letter-j) % 4 for j, letter in enumerate(word)) for word in support}
    assert diagonal == {(letter,)*4 for letter in range(4)}
    pairs = list(product(range(4), repeat=2))
    for split in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        cut = sp.zeros(16)
        for word in diagonal:
            a, b, c, d = (word[j] for j in split)
            cut[pairs.index((a, b)), pairs.index((c, d))] = 1
        assert cut.rank() == 4

    # Divide each position's diagonal by its last entry before taking products.
    product_weights = sp.Matrix([[int(letter == coordinate)
                                 for _, coordinate in product(range(4), range(3))]
                                for letter in range(3)])
    normal_form = smith_normal_form(product_weights, domain=sp.ZZ)
    assert [normal_form[j, j] for j in range(3)] == [1, 1, 1]


if __name__ == "__main__":
    check()
    print("The rank-four tensor has all two-by-two cutting ranks four and split diagonal kernel T^9.")
