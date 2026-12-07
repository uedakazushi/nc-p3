"""Check the concrete inputs to the isolated split graded-fibre theorem.

The Bell group, defining polynomial, spectrum, and representative are reused
from the existing verifiers.  SymPy and python-flint suffice; the Singular
primary decomposition in verify_split_bell_locus.verify is not invoked.

The exact spectral checks and the good-reduction orbit rank do not replace
the written proof of the full stabilizer or the all-integer root comparison.
"""

from itertools import product

import sympy as sp
from flint import nmod_mat

from verify_isolated_split_component import (
    PRIME,
    WORDS,
    certificate,
    polynomials,
    spectrum_at,
)
from verify_split_bell_locus import GROUP
from verify_split_inverse_windows import BITS, bell, bell_coordinates


def exact_spectral_checks():
    d, modulus = polynomials()
    spectrum = spectrum_at(d)

    def remainder(value):
        return sp.rem(sp.expand(value), modulus, d, domain=sp.QQ)

    assert sp.Poly(modulus, d).is_irreducible
    assert sp.gcd(modulus, sp.diff(modulus, d)) == 1
    assert all(
        remainder(spectrum[i] ** 2 - spectrum[j] ** 2) != 0
        for i in range(4)
        for j in range(i)
    )
    assert remainder(sum(value**2 for value in spectrum)) != 0
    reciprocal = bell([sp.invert(value, modulus, d) for value in spectrum])
    rotated = bell_coordinates({q: reciprocal[q[1:] + q[:1]] for q in BITS})
    stabilizers, exchanges, rotations = [], [], []
    for permutation, signs in GROUP:
        first = spectrum[permutation[0]]
        if all(
            remainder(signs[i] * spectrum[permutation[i]] - first * spectrum[i]) == 0
            for i in (1, 2, 3)
        ):
            stabilizers.append((permutation, signs))
        if all(
            remainder(signs[i] * spectrum[i] * spectrum[permutation[i]] - first) == 0
            for i in (1, 2, 3)
        ):
            exchanges.append((permutation, signs))
        if all(
            remainder(first * rotated[i] - rotated[0] * spectrum[permutation[i]] * signs[i]) == 0
            for i in (1, 2, 3)
        ):
            rotations.append((permutation, signs))
    assert stabilizers == [(tuple(range(4)), (1, 1, 1, 1))]
    assert exchanges == []
    assert rotations == [((3, 0, 2, 1), (1, 1, -1, -1))]

    # A three-cycle on the nonidentity elements of the Klein group has no
    # nonidentity fixed point.  This is the centralizer calculation used in
    # the manuscript; it is not the whole stabilizer proof.
    vectors = list(product(range(2), repeat=2))

    def order_three(vector):
        return vector[1], (vector[0] + vector[1]) % 2

    assert [v for v in vectors if order_three(v) == v] == [(0, 0)]
    assert all(order_three(order_three(order_three(v))) == v for v in vectors)
    return len(stabilizers), len(exchanges), len(rotations)


def infinitesimal_check():
    tensor = certificate()
    assert all(sum(letter // 2 for letter in word) == 2
               for word, value in tensor.items() if value)
    columns = []
    # A trace-zero basis in each of the four gl_4 factors.
    for position in range(4):
        for row, column in product(range(4), repeat=2):
            if row != column:
                columns.append([
                    tensor.get(word[:position] + (column,) + word[position + 1:], 0)
                    if word[position] == row else 0
                    for word in WORDS
                ])
        for row in range(3):
            columns.append([
                (int(word[position] == row) - int(word[position] == 3))
                * tensor.get(word, 0)
                for word in WORDS
            ])
    action = nmod_mat(256, 60, [columns[j][r] for r in range(256) for j in range(60)], PRIME)
    augmented = nmod_mat(256, 61, [
        value
        for r, word in enumerate(WORDS)
        for value in ([columns[j][r] for j in range(60)] + [tensor.get(word, 0)])
    ], PRIME)
    assert action.rank() == 59
    assert augmented.rank() == 60
    return action.rank(), augmented.rank()


def verify():
    counts = exact_spectral_checks()
    ranks = infinitesimal_check()
    print("Exact sextic-field comparison counts (stabilizer, exchange, one-shift):", counts)
    print("Good-reduction orbit ranks at p=109 (SL4^4, with radial direction):", ranks)


if __name__ == "__main__":
    verify()
