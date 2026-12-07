"""Check the Lie stabilizer and Fourier reduction on the rank-eight pure-square locus."""

from collections import defaultdict
from itertools import product

import sympy as sp

from verify_central_pbw_support_zero_pure_square_family import word_classes


ORDER = (0, 1, 3, 2)
WORDS = {tuple(ORDER.index(j) for j in word): label
         for word, label in word_classes().items()}
I = sp.I


def check_lie_characters():
    h, d, e, r, p, q, x = sp.symbols("h d e r p q x")
    variables = (h, d, e, r, p, q)
    certainly_nonzero = (h, d, e, r, p+q, p-q, d+r, d-r)
    special = dict(zip(variables, (x, x*x, x, 1, x+I*(x*x-1), x-I*(x*x-1))))
    special_kernel = set()
    for a, b, c in product(range(4), repeat=3):
        if a == b == 0:
            continue
        image = defaultdict(lambda: 0)
        for word, label in WORDS.items():
            for position, source in enumerate(word):
                target = (source+b) % 4
                changed = word[:position] + (target,) + word[position+1:]
                image[changed] += I**((a*target+c*position) % 4) * variables[label]
        coefficients = [sp.expand(value) for value in image.values()]
        matrix, _ = sp.linear_eq_to_matrix(list(set(coefficients)-{0}), variables)
        basis, pivots = matrix.rref()

        def eliminates(form):
            row = sp.linear_eq_to_matrix([form], variables)[0]
            for index, pivot in enumerate(pivots):
                row -= row[pivot] * basis[index, :]
            return row.applyfunc(sp.expand).is_zero_matrix

        assert any(eliminates(form) for form in certainly_nonzero +
                   (e-(p+q)/2, e+(p+q)/2))
        if all(sp.expand(value.subs(special)) == 0 for value in coefficients):
            special_kernel.add((a, b, c))
    assert len(special_kernel) == 3


def check_fourier_reduction():
    x = sp.symbols("x")
    weights = (x, x*x, x, 1, x+I*(x*x-1), x-I*(x*x-1))
    new_weights = (x*x-1, (x+1)**2, (x-1)**2)
    signs = ((-1, 1, 1, -1), (1, 1, 1, 1), (1, -1, -1, 1), (1, 1, 1, 1))
    for target in product(range(4), repeat=4):
        k = tuple((entry-j) % 4 for j, entry in enumerate(target))
        value = sum(weights[label] * I**(sum(a*b for a, b in zip(word, k)) % 4)
                    for word, label in WORDS.items())
        if len(set(target)) != 4:
            assert sp.expand(value) == 0
            continue
        letters = tuple(ORDER[j] for j in target)
        inversions = sum(a > b for index, a in enumerate(letters) for b in letters[index+1:])
        correction = (-1)**inversions * sp.prod(signs[j][a] for j, a in enumerate(letters))
        assert sp.expand(value - 16*correction*new_weights[WORDS[target]-3]) == 0


if __name__ == "__main__":
    check_lie_characters()
    check_fourier_reduction()
    print("Rank-eight positive-dimensional stabilizers and quantum reductions verified.")
