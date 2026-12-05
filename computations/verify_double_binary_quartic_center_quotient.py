"""Compute the quotient by all five quartic centers at the double binary sample."""

from functools import cache
from itertools import product

from flint import nmod_mat
import numpy as np

from verify_binary_component_crossing import PRIME, mod_kernel, reduced, sample
from verify_double_binary_quartic_center_second_order import center, reduce_units
from verify_double_binary_transversal import OCTAVIC


def central_quotient_dimensions(tensor, bound):
    equations, pivots, words = center(tensor[None, ...], with_words=True)
    sections = mod_kernel(equations[0])
    assert len(pivots) == 135 and sections.shape == (140, 5)
    rules = {}
    for start in range(4):
        axes = tuple((start + j) % 4 for j in range(4))
        cut = tensor.reshape((4,) * 4).transpose(axes).reshape(16, 16)
        rows, pivots = reduce_units(cut.T[None, ...])
        assert len(pivots) == 6
        rules[start] = [
            {divmod(j, 4): int(value) for j, value in enumerate(row) if value}
            for row in rows[0, :6]
        ]
        for section in sections.T:
            rules[start].append({
                word: int(value)
                for word, value in zip(words[start, 4], section[35 * start : 35 * (start + 1)])
                if value
            })
        rules[start] = [rule for rule in rules[start] if rule]

    basis = {(start, 0): [()] for start in range(4)}
    prefix = {}

    @cache
    def image(start, word):
        if not word:
            return np.ones(1, dtype=np.int64)
        mat = prefix[start, len(word), word[0]]
        return mat @ image((start + 1) % 4, word[1:]) % PRIME

    for degree, start in product(range(1, bound + 1), range(4)):
        next_start = (start + 1) % 4
        tails = basis[next_start, degree - 1]
        width = len(tails)
        columns = [(letter,) + tail for letter in range(4) for tail in tails]
        equations = []
        for rule in rules[start]:
            size = len(next(iter(rule)))
            if size > degree:
                continue
            for tail in basis[(start + size) % 4, degree - size]:
                row = np.zeros((1, len(columns)), dtype=np.int64)
                for word, coeff in rule.items():
                    letter = word[0]
                    row[0, letter * width : (letter + 1) * width] += coeff * image(
                        next_start, word[1:] + tail)
                equations.append(row % PRIME)
        if equations:
            matrix = nmod_mat(np.concatenate(equations, axis=0).tolist(), PRIME)
            echelon, rank = matrix.rref()
            rows = np.array(echelon.tolist(), dtype=np.int64)[:rank]
            pivots = [int(np.flatnonzero(row)[0]) for row in rows]
        else:
            rows = np.zeros((0, len(columns)), dtype=np.int64)
            pivots = []
        free = sorted(set(range(len(columns))) - set(pivots))
        projection = np.zeros((len(free), len(columns)), dtype=np.int64)
        projection[:, free] = np.eye(len(free), dtype=np.int64)
        projection[:, pivots] = -rows[:, free].T % PRIME
        basis[start, degree] = [columns[j] for j in free]
        for letter in range(4):
            prefix[start, degree, letter] = projection[:, letter * width : (letter + 1) * width]
    return [
        tuple(len(basis[start, degree]) for start in range(4))
        for degree in range(bound + 1)
    ]


def main():
    tensor, _, _, _ = sample(OCTAVIC, 1)
    dimensions = central_quotient_dimensions(reduced(tensor), 9)
    expected = (1, 4, 10, 20, 30, 40, 59, 93, 148, 237)
    assert dimensions == [(n,) * 4 for n in expected]
    print("Central quotient dimensions through degree nine, at each start:", expected)


if __name__ == "__main__":
    main()
