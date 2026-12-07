"""Exact generic normality certificate, over the function field of the surface."""

from itertools import product

import numpy as np

from sympy.polys.domains import QQ
from sympy.polys.fields import field

from verify_central_pbw_support_zero_pure_square_exception_koszul import (
    LETTERS, PRIME, echelon, quotient,
)
from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES


def check():
    base, h, x = field("h x", QQ)
    discriminant = (x*x-1)*(x*x-h**4)/(x*x)
    zero = (base.zero, base.zero)

    # Pairs encode a + b*y with y^2 = discriminant.
    def constant(a):
        return base(a), base.zero

    def add(a, b):
        return a[0]+b[0], a[1]+b[1]

    def subtract(a, b):
        return a[0]-b[0], a[1]-b[1]

    def multiply(a, b):
        return a[0]*b[0]+discriminant*a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    def inverse(a):
        norm = a[0]*a[0]-discriminant*a[1]*a[1]
        return a[0]/norm, -a[1]/norm

    coefficients = (constant(h), constant(h*h), constant(h*h/x), constant(1),
                    (x, base.one), (x, -base.one))
    trace = {word: coefficients[label] for word, label in CLASSES.items()}
    words = [word for word in product(range(4), repeat=3) if sum(word) % 4 == 0]
    index = {word: j for j, word in enumerate(words)}
    representatives = [divmod(row, 4) for row in (2, 7, 1, 4, 3, 6)]
    matrix = [[zero]*16 for _ in words]
    for i, (a, b, c) in enumerate(words):
        for j, (u, v) in enumerate(representatives):
            remaining = (u+v-2) % 4
            if c == remaining:
                matrix[i][j] = trace.get((u, v, a, b), zero)
            if a == remaining:
                matrix[i][6+j] = trace.get((u, v, b, c), zero)

    alpha = ((2*x*x-1-h**4)/(h**4-1), -2*x/(h**4-1))
    beta = multiply(constant(h), add(alpha, constant(1)))
    terms = (((1, 3), alpha), ((2, 2), beta), ((3, 1), constant(1)))
    for letter in range(4):
        for word, coefficient in terms:
            # Translation by the letter carries degree-three weight "letter" to zero.
            left = tuple((j+letter) % 4 for j in word+(letter,))
            right = tuple((j+letter) % 4 for j in (letter,)+word)
            matrix[index[left]][12+letter] = add(matrix[index[left]][12+letter], coefficient)
            matrix[index[right]][12+letter] = subtract(
                matrix[index[right]][12+letter], multiply(constant((-1)**letter), coefficient))

    active = set(range(12))
    rank = 0
    while active:
        candidates = [(row, col) for row in range(rank, len(matrix))
                      for col in sorted(active) if matrix[row][col] != zero]
        if not candidates:
            break
        row, col = min(candidates, key=lambda pair: sum(len(v.numer)+len(v.denom)
                       for v in matrix[pair[0]][pair[1]]))
        active.remove(col)
        matrix[rank], matrix[row] = matrix[row], matrix[rank]
        unit = inverse(matrix[rank][col])
        matrix[rank] = [multiply(v, unit) for v in matrix[rank]]
        for j in range(rank+1, len(matrix)):
            coefficient = matrix[j][col]
            if coefficient != zero:
                matrix[j] = [subtract(a, multiply(coefficient, b))
                             for a, b in zip(matrix[j], matrix[rank])]
        rank += 1
    assert rank == 11
    assert all(value == zero for row in matrix[rank:] for value in row)


def check_exceptional_center():
    words, _ = quotient(2)
    _, normal = quotient(3)
    commutators = np.array([
        np.concatenate([normal[word+(letter,)] - normal[(letter,)+word] for letter in LETTERS])
        for word in words
    ]) % PRIME
    assert len(echelon(commutators)[1]) == len(words) == 10


if __name__ == "__main__":
    check()
    check_exceptional_center()
    print("Two explicit commuting twisted-normal quadrics on the rank-eight surface.")
