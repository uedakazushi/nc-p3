"""Contract the exact support-one Ore nil-family to the support-zero tangent cone.

The input family is exact over alpha^2=beta^2=0.  This certificate verifies
the absence of contraction poles and the complete leading tangent map.
The manuscript supplies the formal/Rees argument; this is not a finite-jet
substitute for the all-order family.
"""

from itertools import combinations

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as schur
import verify_central_pbw_support_one_ore_nilpotent as ore
from verify_central_pbw_bisymmetric import gamma
from verify_central_pbw_support_zero_obstructions import slice_data


def compute():
    a, s, h = sp.symbols("a s h")
    data = ore.analyze_mixed()
    directions = {
        key: sp.Matrix([
            sp.sympify(data[key].get("".join(map(str, word)), "0"))
            for word in base.WORDS
        ]) for key in ("plus_direction", "minus_direction", "mixed_correction")
    }
    tensor = ore.ore_tensor(a, -1/a, s, h)
    zero = base.potential([
        {((i + 1) % 3, (i + 2) % 3): 1,
         ((i + 2) % 3, (i + 1) % 3): 1} for i in range(3)
    ])
    # Normalized diagonal character lambda_0=1,
    # lambda_1=lambda_2=t^(-1/2), lambda_3=1.
    # Its exponent on a normalized trace word is 1-(n_1+n_2)/2.
    exponents = [sp.Rational(2-word.count(1)-word.count(2), 2)
                 for word in base.WORDS]
    for vector, shift in [(tensor, 0), (directions["plus_direction"], 2),
                          (directions["minus_direction"], 2),
                          (directions["mixed_correction"], 4)]:
        for value, exponent in zip(vector, exponents):
            if value:
                assert exponent.q == 1
                assert exponent + shift >= 0
                assert sp.denom(sp.cancel(value)).subs(a, -1) != 0
    # For the base, exponent-zero terms specialize to the support-zero trace.
    constant = sp.Matrix([
        value.subs(a, -1) if exponent == 0 else 0
        for value, exponent in zip(tensor, exponents)
    ])
    assert (constant-zero).applyfunc(sp.expand).is_zero_matrix
    # Put a=-1+t*c, alpha=t^2*A, beta=t^2*B.
    # Mixed correction has order at least three, so it does not affect the map.
    assert all(not value or exponent+4 >= 3
               for value, exponent in zip(directions["mixed_correction"], exponents))
    c, A, B = sp.symbols("c A B")
    leading = sp.zeros(256, 1)
    for index, (value, exponent) in enumerate(zip(tensor, exponents)):
        if exponent == 0:
            leading[index] += c*sp.diff(value, a).subs(a, -1)
        elif exponent == 1:
            leading[index] += value.subs(a, -1)
    for name, parameter in [("plus_direction", A), ("minus_direction", B)]:
        for index, (value, exponent) in enumerate(zip(directions[name], exponents)):
            if exponent == -1:
                leading[index] += parameter*value.subs(a, -1)
    cuts, linear, basis, _ = slice_data()
    assert (linear*leading).applyfunc(sp.expand).is_zero_matrix
    orbit = schur.orbit_matrix(zero)
    frame = orbit.row_join(sp.Matrix.hstack(*basis))
    coefficients, free = frame.gauss_jordan_solve(leading)
    assert not free.rows
    transverse = coefficients[orbit.cols:, :].applyfunc(sp.factor)
    expected = {0: -c/3, 1: s, 4: h, 9: sp.Integer(1),
                13: 8*c/3, 16: 4*c/3, 17: -A, 20: -B}
    assert {index: value for index, value in enumerate(transverse) if value} == expected

    # The symmetric trace at support zero is invariant under letter S4.
    symmetric = gamma(zero)
    assert len(set(value for value in symmetric if value)) == 1
    assert all(bool(value) == (len(set(word)) == 4)
               for word, value in zip(base.WORDS, symmetric))
    pivot_rows = list(frame.T.rref()[1])
    inverse = frame[pivot_rows, :].inv()
    groups = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
              (14, 15, 19), (10, 11, 12), (17, 18, 20)]
    opposite = {0: 5, 5: 0, 1: 3, 3: 1, 2: 4, 4: 2}
    normals = sp.Matrix([[0, 1, -2], [0, 1, 1], [0, 2, -1],
                         [8, -1, 1], [8, 0, -1], [8, 1, 0]])
    found = set()
    for pair in combinations(range(4), 2):
        permutation = list(pair) + [i for i in range(4) if i not in pair]
        permutation = [permutation[0], permutation[2], permutation[3], permutation[1]]
        inverse_permutation = [permutation.index(i) for i in range(4)]
        indices = [base.INDEX[tuple(inverse_permutation[i] for i in word)]
                   for word in base.WORDS]
        moved = gamma(gamma(leading)[indices, :])
        coordinates = inverse*moved[pivot_rows, :]
        assert (frame*coordinates-moved).applyfunc(sp.expand).is_zero_matrix
        image = coordinates[-21:, :].applyfunc(sp.factor)
        reduced = image.subs({A: 0, B: 0})
        active = [i for i, group in enumerate(groups)
                  if not reduced[list(group), :].is_zero_matrix]
        (row,) = active
        other = opposite[row]
        assert (normals[[row, other], :]*image[[0, 13, 16], :]).is_zero_matrix
        assert image[groups[row][1]] != 0
        assert image[groups[other][1]] == 0
        assert not image[groups[row][1]].has(A, B)
        nil_images = image[[groups[other][0], groups[other][2]], :]
        assert nil_images.jacobian([A, B]).det() != 0
        assert nil_images.subs({A: 0, B: 0}).is_zero_matrix
        assert all(image[j] == 0 for i, group in enumerate(groups)
                   if i not in (row, other) for j in group)
        # Exactly one active pure coordinate is a nonzero constant; the
        # other three reduced cone coordinates vary independently.
        parameters = image[[0, *groups[row]], :]
        assert parameters.jacobian([c, s, h]).rank() == 3
        assert any(value.is_number and value != 0 for value in parameters)
        found.add(row)
    assert found == set(range(6))
    print("Transverse leading coefficients:")
    print({index: str(value) for index, value in expected.items()})
    print("Exact Ore nil-family contraction has no pole; mixed correction starts in order three.")
    print("Letter permutations realize independent square-zero pairs over all six resonant cones.")


if __name__ == "__main__":
    compute()
