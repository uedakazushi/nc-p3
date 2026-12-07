"""Certify low-degree Koszul exactness on the exceptional pure-square orbit."""

from itertools import product
from math import comb, gcd

import numpy as np

from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


PRIME = 193
ROOT = 81
COEFFICIENTS = (68, 185, 77, 1, 178, 95)
TRACE = {word: COEFFICIENTS[label] for word, label in CLASSES.items()}
LETTERS = range(4)
PAIRS = list(product(LETTERS, repeat=2))
CUTS = {
    source: [(word[2:], value) for word, value in TRACE.items() if word[:2] == source]
    for source in PAIRS
}
INDEPENDENT = [PAIRS[index] for index in (2, 7, 1, 4, 3, 6)]


def echelon(matrix):
    matrix = matrix.copy()
    pivots = []
    for column in range(matrix.shape[1]):
        index = len(pivots)
        active = np.flatnonzero(matrix[index:, column])
        if not active.size:
            continue
        row = int(active[0])+index
        matrix[[index, row]] = matrix[[row, index]]
        matrix[index] = matrix[index] * pow(int(matrix[index, column]), -1, PRIME) % PRIME
        matrix[index+1:] = (matrix[index+1:] -
                           matrix[index+1:, column, None]*matrix[index]) % PRIME
        pivots.append(column)
        if len(pivots) == matrix.shape[0]:
            break
    return matrix[:len(pivots)], pivots


def relation_matrix(degree, weight, step=4, character=1, generators=None):
    words = [word for word in product(LETTERS, repeat=degree)
             if sum(word) % 4 == weight and word[0] < step]
    index = {word: j for j, word in enumerate(words)}
    matrix = []
    if generators is None:
        sources = PAIRS if step != 4 else INDEPENDENT
        generators = [((2-sum(source)) % 4, CUTS[source]) for source in sources]
    prefixes = list(product(range(step), *([LETTERS]*(degree-4)))) if degree >= 4 else [()]
    for position in range(degree-1):
        for relation_weight, relation in generators:
            for prefix in prefixes:
                last = (weight-relation_weight-sum(prefix)) % 4
                if degree == 3 and last >= step:
                    continue
                outside = prefix+(last,)
                row = np.zeros(len(words), dtype=np.int64)
                for pair, value in relation:
                    word = outside[:position]+pair+outside[position:]
                    shift = word[0]//step
                    representative = tuple((letter-step*shift) % 4 for letter in word)
                    column = index[representative]
                    row[column] = (row[column]+pow(character, shift, PRIME)*value) % PRIME
                matrix.append(row)
    return words, np.array(matrix, dtype=np.int64)


def quotient(degree):
    if degree < 2:
        words = list(product(LETTERS, repeat=degree))
        return words, {word: np.eye(len(words), dtype=np.int64)[j]
                       for j, word in enumerate(words)}
    if degree == 2:
        words = PAIRS
        rows = [[dict(CUTS[source]).get(word, 0) for word in words] for source in INDEPENDENT]
        return quotient_from_blocks([(words, np.array(rows, dtype=np.int64))])
    return quotient_from_blocks([relation_matrix(degree, weight) for weight in LETTERS])


def quotient_from_blocks(blocks):
    basis = []
    local_reductions = []
    for words, relations in blocks:
        reduced, pivots = echelon(relations)
        free = [j for j in range(len(words)) if j not in pivots]
        normals = np.zeros((len(words), len(free)), dtype=np.int64)
        normals[free] = np.eye(len(free), dtype=np.int64)
        for row, pivot in reversed(list(zip(reduced, pivots))):
            normals[pivot] = -row @ normals % PRIME
        local_reductions.append((words, normals, len(basis)))
        basis.extend(words[j] for j in free)
    reductions = {}
    for words, normals, start in local_reductions:
        for word, normal in zip(words, normals):
            full = np.zeros(len(basis), dtype=np.int64)
            full[start:start+len(normal)] = normal
            reductions[word] = full
    return basis, reductions


def cutting_coefficients():
    rows = np.array([[dict(CUTS[source]).get(word, 0) for word in PAIRS]
                     for source in INDEPENDENT], dtype=np.int64)
    _, pivots = echelon(rows)
    inverse = np.hstack([rows[:, pivots], np.eye(6, dtype=np.int64)])
    inverse, _ = echelon(inverse)
    for j in range(5, -1, -1):
        inverse[:j] = (inverse[:j]-inverse[:j, j, None]*inverse[j]) % PRIME
    result = []
    for first, last in PAIRS:
        row = np.array([TRACE.get((first, *tail, last), 0) for tail in PAIRS], dtype=np.int64)
        coordinates = row[pivots] @ inverse[:, 6:] % PRIME
        assert np.all((coordinates @ rows-row) % PRIME == 0)
        result.append(coordinates)
    return np.array(result).reshape(4, 4, 6)


def check_internal_degrees():
    quotients = [quotient(degree) for degree in range(5)]
    assert [len(basis) for basis, _ in quotients] == [1, 4, 10, 20, 35]
    cuts = cutting_coefficients()
    for degree in (4, 5, 6):
        step = 4//gcd(degree, 4)
        dimensions = []
        for weight in (0, 1) if degree % 4 == 2 else ((0,) if degree % 2 else LETTERS):
            for exponent in range(4//step):
                character = pow(ROOT, step*exponent, PRIME)
                words, relations = relation_matrix(degree, weight, step, character)
                dimensions.append(len(words)-len(echelon(relations)[1]))
        multiplier = 4 if degree % 2 else (2 if degree % 4 == 2 else 1)
        assert sum(dimensions)*multiplier == comb(degree+3, 3)

        basis2, normal2 = quotients[degree-2]
        basis3, normal3 = quotients[degree-3]
        basis4, _ = quotients[degree-4]
        differential3 = [sum((np.outer(normal2[word+(first,)], cuts[first, last])
                              for first in LETTERS), np.zeros((len(basis2), 6), dtype=np.int64)).ravel()
                         for word in basis3 for last in LETTERS]
        differential4 = [np.column_stack([normal3[word+(first,)] for first in LETTERS]).ravel()
                         for word in basis4]
        assert len(echelon(np.array(differential4) % PRIME)[1]) == len(basis4)
        assert len(echelon(np.array(differential3) % PRIME)[1]) == 4*len(basis3)-len(basis4)


if __name__ == "__main__":
    check_internal_degrees()
    print("Koszul complex exact through internal degree six on the exceptional orbit (modular certificate).")
