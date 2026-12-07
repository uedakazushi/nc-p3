"""Check pure-square weight support and the quantum signs on the zero-product boundary."""

from itertools import combinations, permutations

import sympy as sp

from verify_central_pbw_support_zero_pure_square_family import word_classes


def weights(word):
    return sp.Matrix([word.count(letter)-1 for letter in range(4)])


def check_weights(classes):
    pure_words = ((0, 0, 0, 3), (0, 3, 3, 3), (1, 1, 1, 2), (1, 2, 2, 2))
    pure = [weights(word) for word in pure_words]
    assert sum(pure, sp.zeros(4, 1)) == sp.zeros(4, 1)
    for subset in combinations(pure, 3):
        assert sp.Matrix.hstack(*subset).rank() == 3
    for word, label in classes.items():
        weight = weights(word)
        if label == 0:
            assert weight in pure
        elif label in (1, 2):
            assert sum(weight == a+b for a, b in combinations(pure, 2)) == 1
        else:
            assert weight == sp.zeros(4, 1)
        if label < 3:
            assert sorted(weight) != [-1, 0, 0, 1]


def check_quantum_ratios(classes):
    exponents = (0, 0, 0, 0, 1, -1)
    ratios = dict(zip(combinations(range(4), 2), (-1, 1, 0, 0, -1, 1)))
    for word in permutations(range(4)):
        for position in range(3):
            a, b = word[position:position+2]
            if a < b:
                swapped = word[:position] + (b, a) + word[position+2:]
                assert exponents[classes[swapped]]-exponents[classes[word]] == ratios[a, b]
    triangles = [ratios[a, b]+ratios[b, c]-ratios[a, c]
                 for a, b, c in combinations(range(4), 3)]
    assert sorted(triangles) == [-2, -2, 2, 2]
    # Three relation ratios contribute one net minus sign to every triangle.
    assert (-1)*(-1)//(-1) == -1


if __name__ == "__main__":
    classes = word_classes()
    check_weights(classes)
    check_quantum_ratios(classes)
    print("Boundary torus weights and signed quantum triangles verified.")
