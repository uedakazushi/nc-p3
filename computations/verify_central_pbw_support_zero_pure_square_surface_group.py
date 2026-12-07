"""Verify the 192 projective transformations preserving the normalized surface."""

from itertools import product

import numpy as np
import sympy as sp

from verify_central_pbw_support_zero_pure_square_conic import (
    cyclotomic_product, exact_lift, modular_normalizer_lifts,
)
from verify_central_pbw_support_zero_pure_square_family import word_classes


ORDER = (0, 1, 3, 2)
CLASSES = {tuple(ORDER.index(letter) for letter in word): label
           for word, label in word_classes().items()}
PIVOTS = [next(word for word, label in CLASSES.items() if label == index)
          for index in range(6)]


def apply_in_positions(matrices, tensor, multiply):
    for position, matrix in enumerate(matrices):
        tensor = np.moveaxis(tensor, position, 0)
        tensor = multiply(matrix, tensor)
        tensor = np.moveaxis(tensor, 0, position)
    return tensor


def check_generators():
    h, d, e, r, p, q = values = sp.symbols("h d e r p q")
    relations = (h*h-d*r, e*(p+q)-2*d*r, p*q+e*e-r*r-d*d)
    ideal = sp.groebner(relations, *values, extension=sp.I)
    generators = (
        ("D", [(0, 0)]*4, (-h, sp.I*d, sp.I*e, -sp.I*r, -sp.I*p, -sp.I*q), 1),
        ("F", [(j, j) for j in range(4)],
         (p+q-2*e, 2*sp.I*(r-d)+q-p, p+q+2*e-4*h,
          2*sp.I*(d-r)+q-p, p+q+2*e+4*(h-d-r), p+q+2*e+4*(h+d+r)), 4),
        ("", [(0, 0), (2, 0), (0, 0), (2, 0)], (h, -d, e, -r, p, q), 1),
        ("", [(0, 0), (0, 2), (0, 0), (0, 2)], (h, r, e, d, q, p), 1),
    )
    unit = np.concatenate((np.eye(4, dtype=np.int64), -np.eye(4, dtype=np.int64)))
    tensor = np.zeros((4, 4, 4, 4, 6, 4), dtype=np.int64)
    for word, label in CLASSES.items():
        tensor[word + (label, 0)] = 1
    for name, relative, action, scale in generators:
        matrices = []
        common = exact_lift(name)
        for a, b in relative:
            clock_shift = np.zeros((4, 4, 4), dtype=np.int64)
            for source in range(4):
                target = (source+b) % 4
                clock_shift[target, source] = unit[2*a*target % 8]
            matrices.append(cyclotomic_product(common, clock_shift, np.matmul))
        image = apply_in_positions(matrices, tensor, lambda m, v: cyclotomic_product(
            m, v, lambda a, b: np.tensordot(a, b, axes=1)))
        for word in product(range(4), repeat=4):
            label = CLASSES.get(word)
            assert np.all(image[word] == (image[PIVOTS[label]] if label is not None else 0))
        for word, polynomial in zip(PIVOTS, action):
            assert not np.any(image[word][:, (1, 3)])
            actual = sum((int(a)+sp.I*int(b))*var
                         for (a, _, b, _), var in zip(image[word], values))
            assert sp.expand(actual-scale*polynomial) == 0
        substitution = dict(zip(values, action))
        assert all(ideal.reduce(sp.expand(rel.xreplace(substitution)))[1] == 0
                   for rel in relations)


def modular_upper_bound():
    prime, zeta = 97, 33
    root = zeta*zeta % prime
    assert pow(zeta, 4, prime) == prime-1
    identity = np.eye(4, dtype=np.int64)
    clock = np.diag([pow(root, j, prime) for j in range(4)])
    shift = np.roll(identity, 1, axis=0)
    clock_powers = [np.linalg.matrix_power(clock, a) % prime for a in range(4)]
    shift_powers = [np.linalg.matrix_power(shift, b) for b in range(4)]
    lifts = {(a, b): clock_powers[a] @ shift_powers[b] % prime
             for a, b in product(range(4), repeat=2)}
    tensor = np.zeros((4, 4, 4, 4, 6), dtype=np.int64)
    for word, label in CLASSES.items():
        tensor[word + (label,)] = 1
    span = tensor.reshape((256, 6))
    pivots = [np.ravel_multi_index(word, (4,)*4) for word in PIVOTS]

    def scalar_factor(left, right):
        row, col = np.argwhere(right != 0)[0]
        return int(left[row, col]) * pow(int(right[row, col]), -1, prime) % prime

    for label, (_, common) in modular_normalizer_lifts(prime, zeta).items():
        a, b, c, d = map(int, label)
        sa = scalar_factor(common @ clock % prime, lifts[a, c] @ common % prime)
        sb = scalar_factor(common @ shift % prime, lifts[b, d] @ common % prime)
        sum_shift = next(j for j in range(4)
                         if pow(root, j+2, prime) == pow(sa, 4, prime)*pow(root, 2*a, prime) % prime)
        sum_clock = next(j for j in range(4)
                         if pow(root, -j, prime) == pow(sb, 4, prime)*pow(root, 2*b, prime) % prime)
        after_common = {key: common @ matrix % prime for key, matrix in lifts.items()}
        count = 0
        for u, v in product(lifts, repeat=2):
            w = ((sum_clock-u[0]-v[0]) % 4, (sum_shift-u[1]-v[1]) % 4)
            matrices = [common, after_common[u], after_common[v], after_common[w]]
            image = apply_in_positions(matrices, tensor, lambda m, t:
                                       np.tensordot(m, t, axes=1) % prime).reshape((256, 6))
            if not np.any((image-span @ image[pivots]) % prime):
                count += 1
        assert count == 4


def check_rank_eight_relative_cosets():
    h, d, e, r, p, q = coefficients = sp.symbols("h d e r p q")
    allowed = {
        ((0, j, 0, j), (0, k, 0, k))
        for j, k in product((0, 2), repeat=2)
    }
    for missing, expected_shift_count in ((None, 16), (4, 2), (5, 2)):
        values = tuple(0 if index == missing else val for index, val in enumerate(coefficients))
        forced_nonzero = [val for val in values if val != 0] + [values[4]-values[5]]
        support = {word: label for word, label in CLASSES.items() if label != missing}
        free = set()
        shift_count = 0
        for b, c in product(range(4), repeat=2):
            shifts = (0, b, c, (-b-c) % 4)
            shifted = {tuple((letter+step) % 4 for letter, step in zip(word, shifts)): label
                       for word, label in support.items()}
            if not shifted.keys() <= CLASSES.keys():
                continue
            image_labels = {CLASSES[word] for word in shifted}
            if set(shifted) != {word for word, label in CLASSES.items() if label in image_labels}:
                continue
            shift_count += 1
            for a, d_power in product(range(4), repeat=2):
                powers = (0, a, d_power, (-a-d_power) % 4)
                anchors = {}
                equations = set()
                for word, source in shifted.items():
                    phase = sp.I**(sum(letter*power for letter, power in zip(word, powers)) % 4)
                    target = CLASSES[word]
                    value = phase * values[source]
                    equations.add(value - anchors.setdefault(target, value))
                equations.discard(0)
                if not equations:
                    free.add((shifts, powers))
                    continue
                matrix, _ = sp.linear_eq_to_matrix(list(equations), coefficients)
                basis, pivots = matrix.rref()
                eliminated = False
                for condition in forced_nonzero:
                    row = sp.linear_eq_to_matrix([condition], coefficients)[0]
                    for index, pivot in enumerate(pivots):
                        row -= row[pivot] * basis[index, :]
                    if row.applyfunc(sp.expand).is_zero_matrix:
                        eliminated = True
                        break
                assert eliminated
        assert shift_count == expected_shift_count
        assert free == allowed


if __name__ == "__main__":
    check_generators()
    modular_upper_bound()
    check_rank_eight_relative_cosets()
    print("Exactly 192 surface-preserving transformations modulo diagonal K.")
