"""Character and degree-seven lifting checks for the support-zero socle."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from functools import lru_cache

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_low_degree_initial import (
    RationalEchelon, monomials, schur_jets, shifted,
)
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_quartic_algebra import presentation
from verify_central_pbw_support_zero_reversible import signed_frame


def check_character():
    _, _, directions, _ = slice_data()
    tangent = sp.Matrix.hstack(*directions)
    symmetric = sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS])
    orbit = schur.orbit_matrix(signed_frame(symmetric))
    frame = orbit.row_join(tangent)
    pivot_rows = list(frame.T.rref()[1])
    inverse = frame[pivot_rows, :].inv()
    signed = signed_frame(tangent)
    x, _, _, quadrics, quartics, _ = presentation()
    basis = [x[0]*x[18]*x[1]**2, x[0]*x[5]*x[14]**2]
    ideal = sp.groebner(quadrics+quartics, *x, order="grevlex", domain=sp.QQ)
    for permutation, expected in (
        ((0, 2, 3, 1), sp.Matrix([[0, 1], [-1, -1]])),
        ((0, 2, 1, 3), sp.Matrix([[1, 1], [0, -1]])),
    ):
        inverse_permutation = [permutation.index(i) for i in range(4)]
        indices = [base.INDEX[tuple(inverse_permutation[i] for i in word)]
                   for word in base.WORDS]
        transformed = signed_frame(signed[indices, :])
        coordinates = inverse*transformed[pivot_rows, :]
        assert frame*coordinates == transformed
        pullback = dict(zip(x, coordinates[-21:, :]*sp.Matrix(x)))
        for j, element in enumerate(basis):
            image = element.subs(pullback, simultaneous=True)
            assert ideal.reduce(sp.expand(image-(sp.Matrix([basis])*expected[:, j])[0]))[1] == 0


def exponent(*indices):
    powers = [0]*21
    for i in indices:
        powers[i] += 1
    return tuple(powers)


def character_sum(first, second, sign=1):
    return tuple(a+sign*b for a, b in zip(first, second))


def check_lifting(jets, weights, bound=7):
    @lru_cache(None)
    def character(monomial):
        return tuple(sum(power*weight[i] for power, weight in zip(monomial, weights))
                     for i in range(3))

    groups = defaultdict(list)
    candidates = [exponent(0, mixed, pure, pure)
                  for _, _, mixed, squares in presentation()[-1] for pure in squares][:8]
    for candidate in candidates:
        groups[character(candidate)].append(candidate)
    assert len(groups) == 4 and all(len(group) == 2 for group in groups.values())
    needed = set(groups)
    needed.update(character_sum(key, weight) for key in groups for weight in weights)

    multiplier_groups = defaultdict(list)
    for degree in range(bound-1):
        for monomial in monomials(degree):
            multiplier_groups[degree, character(monomial)].append(monomial)
    ideal = {key: RationalEchelon() for key in needed}
    equations = [
        {exponent: coefficient for degree in range(2, bound+1)
         for exponent, coefficient in jets[degree][j].items()}
        for j in range(23)
    ]
    for equation in equations:
        if not equation:
            continue
        weight, = {character(monomial) for monomial in equation}
        for key, rows in ideal.items():
            difference = character_sum(key, weight, -1)
            for degree in range(bound-1):
                truncated = {m: c for m, c in equation.items() if sum(m)+degree <= bound}
                for monomial in multiplier_groups.get((degree, difference), ()):
                    rows.insert(shifted(truncated, monomial))

    for key, initial_terms in groups.items():
        corrections = [
            monomial for degree in range(5, bound) for monomial in monomials(degree)
            if character(monomial) == key and (degree, monomial) not in ideal[key].rows
        ]
        assert len(corrections) == {6: 45, 7: 188}[bound]
        multiplication = RationalEchelon()
        for term in corrections+initial_terms:
            column = {}
            for i, weight in enumerate(weights):
                target = character_sum(key, weight)
                product = shifted({term: Fraction(1)}, exponent(i))
                column.update({(i, degree, monomial): coefficient
                               for (degree, monomial), coefficient in
                               ideal[target].normal_form(product).items()})
            independent = multiplication.insert(column)
            if term in initial_terms:
                assert not independent


def check_detector_characters(weights):
    """Test the possible monomials, ignoring the weight-zero parameter."""
    from verify_central_pbw_support_zero_branch_weights import ROWS, four_character

    def monomials_of_character(active, square_zero, target):
        # Sum the two weights on the active letter pair: active parameters
        # contribute 2 and square-zero parameters contribute -2 each.
        active_pair = [i for i, value in enumerate(four_character(weights[active[1]]))
                       if value >= 0]
        total = sum(four_character(target)[i] for i in active_pair)
        if total % 2:
            return set()
        answer = set()
        for nil in product(range(2), repeat=2):
            degree = total//2+sum(nil)
            if degree < 0:
                continue
            for first in range(degree+1):
                for second in range(degree-first+1):
                    powers = nil+(first, second, degree-first-second)
                    indices = square_zero+active
                    found = tuple(sum(p*weights[i][j] for p,i in zip(powers,indices))
                                  for j in range(3))
                    if found == target:
                        answer.add(powers)
        return answer

    opposites = (5, 3, 4, 1, 2, 0)
    for row, opposite in enumerate(opposites):
        active = ROWS[row]
        opposite_pure = (ROWS[opposite][0], ROWS[opposite][2])
        expected = {
            0: {(0, 0, 1, 0, 0), (1, 1, 2, 0, 1), (1, 1, 1, 2, 0)},
            5: {(1, 0, 0, 0, 0)},
        }.get(row, set())
        assert monomials_of_character(active, opposite_pure, weights[1]) == expected
    active, opposite_pure = ROWS[0], (17, 20)
    for j, powers in {
        17: (1, 0, 0, 0, 0),
        20: (0, 1, 0, 0, 0),
        18: (1, 1, 0, 1, 0),
    }.items():
        assert monomials_of_character(active, opposite_pure, weights[j]) == {powers}
    assert {m for m in monomials_of_character(active, opposite_pure, weights[4])
            if sum(m[:2]) == 0} == {(0, 0, 0, 1, 0)}
    assert monomials_of_character(active, opposite_pure, weights[0]) == {
        (0, 0, 0, 0, 0), (1, 1, 0, 2, 0), (1, 1, 1, 0, 1),
    }


if __name__ == "__main__":
    check_character()
    check_detector_characters(slice_data()[3])
    check_lifting(schur_jets(7), slice_data()[3])
    print("The tangent socle is irreducible, and all eight leading terms lift modulo degree eight.")
