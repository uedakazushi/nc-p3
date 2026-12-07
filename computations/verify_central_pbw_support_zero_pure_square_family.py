"""Check the rank blocks and tangent of the full pure-square trace family."""

from itertools import product

import sympy as sp

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data
from verify_central_pbw_support_zero_reversible import signed_frame


def word_classes():
    cycle = (1, 3, 0, 2)
    representatives = [(0, 0, 0, 3), (0, 0, 1, 1), (0, 1, 0, 1),
                       (0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1)]
    coefficients = {}
    for index, word in enumerate(representatives):
        for _ in range(4):
            for shift in range(4):
                rotated = word[shift:] + word[:shift]
                assert rotated not in coefficients or coefficients[rotated] == index
                coefficients[rotated] = index
            word = tuple(cycle[i] for i in word)
    return coefficients


def check_balanced_support():
    support = set(word_classes())
    assert len(support) == 64
    for position in range(4):
        assert len({word[:position] + word[position+1:] for word in support}) == len(support)
        assert [sum(word[position] == letter for word in support)
                for letter in range(4)] == [16] * 4

    classes = word_classes()
    for label in range(6):
        words = [word for word, orbit in classes.items() if orbit == label]
        for position in range(4):
            assert len({sum(word[position] == letter for word in words)
                        for letter in range(4)}) == 1


def check_opposite_cut(h, d, e, p, q):
    weights = (h, d, e, 1, p, q)
    matrix = sp.zeros(16)
    classes = word_classes()
    for (a, b, c, f), label in classes.items():
        matrix[4*a+c, 4*b+f] = weights[label]
    even = [0, 15, 6, 9, 3, 12, 5, 10]
    odd = ([1, 4, 11, 14], [2, 8, 7, 13])
    for group in [even, *odd]:
        complement = sorted(set(range(16)) - set(group))
        assert matrix[group, complement].is_zero_matrix
    duplicate_block = sp.Matrix([[d, d, 1, 1], [d, d, 1, 1],
                                 [1, 1, d, d], [1, 1, d, d]])
    for group in odd:
        assert matrix[group, group] == duplicate_block
    identity = sp.eye(16)
    pairs = list(zip(even[::2], even[1::2]))
    basis = sp.Matrix.hstack(*[identity[:, a] + sign*identity[:, b]
                              for sign in (1, -1) for a, b in pairs])
    block = sp.Matrix([[2*h, 2*e], [p+q, 2*h]])
    even_sum = sp.BlockMatrix([[sp.zeros(2), block], [block.T, sp.zeros(2)]]).as_explicit()
    even_difference = sp.zeros(4)
    even_difference[1, 2], even_difference[2, 1] = q-p, p-q
    assert basis.T * matrix * basis / 2 == sp.diag(even_sum, even_difference)

    identity_letters = (0, 1, 2, 3)
    paired_letters = (3, 2, 1, 0)
    identity_signs = (1, 1, 1, 1)
    signs = (1, -1, -1, 1)
    for r, permutation, diagonal, expected in (
        (-1, identity_letters, signs, (h, -h*h, -h*h, -1, -1, -1)),
        (h*h, paired_letters, identity_signs, (h, 1, 1, h*h, h*h, h*h)),
        (-h*h, paired_letters, signs, (h, -1, -1, -h*h, -h*h, -h*h)),
    ):
        coefficients = (h, h*h, h*h/r, 1, r, r)
        image = {(a, permutation[b], c, permutation[f]): diagonal[b]*diagonal[f]*coefficients[label]
                 for (a, b, c, f), label in classes.items()}
        assert image == {word: expected[label] for word, label in classes.items()}


def check_rank_six_special_branch():
    x = sp.symbols("x", nonzero=True)
    cycle = (0, 1, 3, 2)
    weights = (1, 1, 1/x, 1, 2*x-1/x, 1/x)
    image = {tuple(cycle[(cycle.index(letter)-position) % 4]
                   for position, letter in enumerate(word)): weights[label]
             for word, label in word_classes().items()}
    expected = {
        **{(j,)*4: 2*x-1/x for j in range(4)},
        (0, 0, 3, 3): 1/x, (1, 1, 2, 2): 1/x,
        (0, 0, 1, 2): 1, (1, 2, 3, 3): 1,
        (0, 1, 1, 3): 1, (0, 2, 2, 3): 1,
    }
    for word in product(range(4), repeat=4):
        assert image.get(word, 0) == expected.get(tuple(sorted(word)), 0)

    a, b, c, d = sp.symbols("a b c d")
    zeta = (1+sp.I)/sp.sqrt(2)
    variables = (a+c, zeta*b+d/zeta, d/zeta-zeta*b, a-c)
    image_quartic = sum(value * sp.prod(variables[j] for j in word)
                        for word, value in image.items())
    left, right = x+sp.I, x-sp.I
    diagonal = (8*left*right*(a**4-b**4+c**4-d**4) +
                24*(left**2+right**2)*(a*a*c*c+b*b*d*d) +
                24*(right**2-left**2)*(a*a*d*d+b*b*c*c))
    assert sp.expand(2*x*image_quartic-diagonal) == 0


def compute():
    check_balanced_support()
    check_rank_six_special_branch()
    h, d, e, p, q = sp.symbols("h d e p q")
    check_opposite_cut(h, d, e, p, q)
    values = (h, d, e, 1, p, q)
    coefficients = {word: values[index] for word, index in word_classes().items()}
    vector = sp.Matrix([coefficients.get(word, 0) for word in base.WORDS])
    matrix = base.flatten(vector, (0, 1), (2, 3))

    # The even sector has four repeated rows and columns.
    odd_blocks = [[1, 4, 11, 14], [2, 8, 7, 13]]
    odd = set(sum(odd_blocks, []))
    even = sorted(set(range(16)) - odd)
    assert matrix[even, sorted(odd)].is_zero_matrix
    assert matrix[sorted(odd), even].is_zero_matrix
    assert matrix[odd_blocks[0], odd_blocks[1]].is_zero_matrix
    assert matrix[odd_blocks[1], odd_blocks[0]].is_zero_matrix
    reduced = [0, 6, 3, 5]
    duplicate = {15: 0, 9: 6, 12: 3, 10: 5}
    for row, representative in duplicate.items():
        assert matrix[row, even] == matrix[representative, even]
        assert matrix[even, row] == matrix[even, representative]
    block = sp.Matrix([[h, d], [1, h]])
    assert matrix[reduced, reduced] == sp.BlockMatrix(
        [[sp.zeros(2), block], [block.T, sp.zeros(2)]]).as_explicit()

    plus_minus = sp.Matrix([[1, 0, 1, 0], [0, 1, 0, 1],
                            [0, 1, 0, -1], [1, 0, -1, 0]])
    for indices, (a, b) in zip(odd_blocks, [(p, q), (q, p)]):
        transformed = plus_minus.inv() * matrix[indices, indices] * plus_minus
        assert transformed == sp.diag(
            sp.Matrix([[e + a, d + 1], [d + 1, e + b]]),
            sp.Matrix([[e - a, d - 1], [d - 1, e - b]]),
        )

    x, z = sp.symbols("x z")
    covering = (x*x-1)*(x*x-h**4)
    for sign in (-1, 1):
        left = h*h/x + sign*(x + z/x)
        right = h*h/x + sign*(x - z/x)
        determinant = sp.expand(x*x*(left*right - (h*h+sign)**2))
        assert determinant == sp.expand(covering-z*z)

    # The four pure-square coefficients and the p-q direction are independent
    # after the orbit directions have been removed.
    _, _, directions, _ = slice_data()
    point = signed_frame(vector.subs({h: 0, d: 0, e: 0, p: 1, q: 1}))
    frame = schur.orbit_matrix(point).row_join(sp.Matrix.hstack(*directions))
    rows = list(frame.T.rref()[1])
    pure_indices = (1, 9, 17, 20)
    pure_words = [(0, 0, 0, 3), (0, 3, 3, 3), (1, 1, 1, 2), (1, 2, 2, 2)]
    pure = [sp.Matrix([int(tuple(sorted(word)) == letters) for word in base.WORDS])
            for letters in pure_words]
    tangents = signed_frame(sp.Matrix.hstack(vector.diff(p) - vector.diff(q), *pure))
    coordinates = frame[rows, :].inv() * tangents[rows, :]
    assert frame * coordinates == tangents
    torus = sp.zeros(21, 1)
    torus[0], torus[13], torus[16] = 1, -8, -4
    expected = torus.row_join(sp.eye(21)[:, pure_indices])
    transverse = coordinates[-21:, :]
    assert transverse.rank() == expected.row_join(transverse).rank() == 5
    print("Pure-square trace blocks and five independent transverse directions verified.")


if __name__ == "__main__":
    compute()
