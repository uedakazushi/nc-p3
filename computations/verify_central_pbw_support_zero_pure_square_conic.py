"""Certify the generic parameter identifications on the diagonal pure-square curve."""

from collections import defaultdict
from itertools import product

import numpy as np
import sympy as sp

from verify_central_pbw_support_zero_pure_square_family import word_classes


def conic_coefficients():
    order = (0, 1, 3, 2)
    degrees = (1, 2, 2, 0, 0, 0)
    return {
        tuple(order.index(letter) for letter in word): degrees[label]
        for word, label in word_classes().items()
    }


def check_explicit_generators(coefficients):
    # D = diag(zeta^(j^2)), with zeta a primitive eighth root.
    exponents = {0: 6, 1: 4, 2: 2}
    for word, degree in coefficients.items():
        assert sum(j*j for j in word) % 8 == exponents[degree]

    # M = (1+i)I + (1-i)B^2 acts in all four positions.
    transformed = defaultdict(lambda: 0)
    for word, degree in coefficients.items():
        for mask in product(range(2), repeat=4):
            target = tuple((j + 2*bit) % 4 for j, bit in zip(word, mask))
            count = sum(mask)
            transformed[target, degree] += (1+sp.I)**(4-count) * (1-sp.I)**count
    for word in product(range(4), repeat=4):
        for degree in range(3):
            expected = 16 if coefficients.get(word) == 2-degree else 0
            assert sp.expand(transformed[word, degree]) == expected


def modular_representatives(prime, zeta):
    identity = np.eye(4, dtype=np.int64)
    root = zeta*zeta % prime
    fourier = np.array([[pow(root, j*k, prime) for k in range(4)] for j in range(4)])
    phase = np.diag([pow(zeta, j*j, prime) for j in range(4)])
    generators = (
        ("F", np.array([[0, 1], [-1, 0]]), fourier),
        ("D", np.array([[1, 1], [0, 1]]), phase),
    )

    def key(matrix):
        return tuple((matrix % 4).flat)

    representatives = {key(np.eye(2, dtype=np.int64)): ("", identity)}
    queue = list(representatives)
    for label in queue:
        word, matrix = representatives[label]
        for name, action, lift in generators:
            image = key(action @ np.array(label).reshape((2, 2)))
            if image not in representatives:
                representatives[image] = (name + word, lift @ matrix % prime)
                queue.append(image)
    assert len(representatives) == 48
    return [
        representative for label, representative in representatives.items()
        if label < tuple(-entry % 4 for entry in label)
    ]


def modular_upper_bound(coefficients):
    prime, zeta = 97, 33
    assert pow(zeta, 4, prime) == prime - 1
    representatives = modular_representatives(prime, zeta)
    assert len(representatives) == 24
    identity = np.eye(4, dtype=np.int64)
    clock_squared = np.diag([1, -1, 1, -1])
    shift_squared = np.roll(identity, 2, axis=0)
    centralizer = (identity, clock_squared, shift_squared, clock_squared @ shift_squared)
    conic = np.zeros((4, 4, 4, 4, 3), dtype=np.int64)
    for word, degree in coefficients.items():
        conic[word + (degree,)] = 1
    flat = conic.reshape((256, 3))
    pivots = [np.flatnonzero(flat[:, degree])[0] for degree in range(3)]
    preserving = set()
    for word, matrix in representatives:
        for indices in product(range(4), repeat=3):
            lifts = [matrix] + [matrix @ centralizer[index] % prime for index in indices]
            image = np.einsum("ai,bj,ck,dl,ijklm->abcdm", *lifts, conic,
                              optimize=True).reshape((256, 3)) % prime
            action = image[pivots]
            if np.any((image - flat @ action) % prime):
                continue
            # Degree at most four, so five distinct values detect the zero polynomial.
            for h in range(5):
                a, b, c = action @ np.array([1, h, h*h]) % prime
                if (a*c - b*b) % prime:
                    break
            else:
                preserving.add((word, indices))
    assert preserving == {
        (word, (0, 0, 0)) for word in
        ("", "D", "DD", "DDD", "DFDDF", "FDDFFF", "FDDFDFF", "DDFDDFFF")
    }


if __name__ == "__main__":
    coefficients = conic_coefficients()
    check_explicit_generators(coefficients)
    modular_upper_bound(coefficients)
    print("Eight conic-preserving candidates; parameter group h -> i^j h or i^j/h.")
