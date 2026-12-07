"""Check generic quadratic-dual dimensions of the maximal rank-four supports."""

from collections import Counter

from sympy import I, QQ, sqrt, symbols, sympify
from sympy.polys.matrices import DomainMatrix

from verify_central_pbw_pure_square_rank_four_maximal_supports import WORDS, maximal_supports


def coefficients(regime, specialize=False):
    d, h, q = symbols("d h q")
    if regime == "cancel":
        root = (1 + I) / sqrt(2)
        number_field = QQ.algebraic_field(root)
        field = number_field if specialize else number_field.frac_field(q)
        # A valuation witness lets a torus action normalize d to one.
        d, h, r = 1, root, root**2
        if specialize:
            q = 1
    else:
        field = QQ.frac_field(d, h)
        r = h**2 / d
        q = {"a_lt_b": d**2, "b_lt_a": r**2, "equal": d**2 + r**2}[regime]
    return field, tuple(field.from_sympy(sympify(value)) for value in (h, d, 2*d*r, r, 1, q))


def flattenings(tensor, field):
    matrices = []
    for position in range(4):
        entries = {}
        for word, coefficient in tensor.items():
            a, b, c, d = word[position:] + word[:position]
            entries.setdefault(4*a+b, {})[4*c+d] = coefficient
        matrices.append(DomainMatrix.from_dod(entries, (16, 16), field))
    return matrices


def tensor_blocks(left, right):
    """Form the two inclusions L tensor V and V tensor R in a common ambient space."""
    rows = {}
    left_rows = {}
    left_size, left_dim = left.shape
    right_size, right_dim = right.shape
    assert left_size == right_size and left.domain == right.domain
    for (row, col), coefficient in left.iter_items():
        for i in range(4):
            rows.setdefault(4*row+i, {})[4*col+i] = coefficient
            left_rows.setdefault(4*row+i, {})[4*col+i] = coefficient
    for (row, col), coefficient in right.iter_items():
        for i in range(4):
            rows.setdefault(i*right_size+row, {})[4*left_dim+i*right_dim+col] = -coefficient
    joined = DomainMatrix.from_dod(rows, (4*left_size, 4*(left_dim+right_dim)), left.domain)
    left_block = DomainMatrix.from_dod(left_rows, (4*left_size, 4*left_dim), left.domain)
    return left_block, joined


def cubic_blocks(support, field, values, use_column_bases):
    tensor = {(i,)*4: field.one for i in range(4)}
    tensor.update({word: values[WORDS[word]] for word in support})
    relations = flattenings(tensor, field)
    assert all(matrix.rank() == 6 for matrix in relations)
    if use_column_bases:
        relations = [matrix.columnspace() for matrix in relations]
    return [tensor_blocks(relations[i], relations[(i+1) % 4]) for i in range(4)]


def generic_dimensions(regime):
    field, values = coefficients(regime)
    counts = Counter()
    for support in maximal_supports(regime)[1]:
        blocks = cubic_blocks(support, field, values, use_column_bases=regime != "cancel")
        cubic_dimensions = [48 - joined.rank() for _, joined in blocks]
        if cubic_dimensions != [4]*4:
            assert max(cubic_dimensions) > 4
            counts["cubic obstruction"] += 1
            continue

        if regime == "cancel":
            # Quartic dimension one at q=1 implies generic dimension one by
            # upper semicontinuity on the locus with standard lower dimensions.
            sample_field, sample_values = coefficients(regime, specialize=True)
            blocks = cubic_blocks(support, sample_field, sample_values, use_column_bases=True)
            assert all(joined.rank() == 44 for _, joined in blocks)

        cubic = []
        for left, joined in blocks:
            kernel = joined.nullspace(divide_last=True).transpose()
            cubic.append(left.matmul(kernel.extract(range(left.shape[1]), range(kernel.shape[1]))))
        quartic_dimensions = [
            32 - tensor_blocks(cubic[i], cubic[(i+1) % 4])[1].rank()
            for i in range(4)
        ]
        assert quartic_dimensions == [1]*4
        counts["standard through degree four"] += 1
    return counts


if __name__ == "__main__":
    for regime, expected in (
        ("a_lt_b", (128, 64)), ("b_lt_a", (128, 64)),
        ("equal", (56, 36)), ("cancel", (56, 36)),
    ):
        counts = generic_dimensions(regime)
        assert (counts["cubic obstruction"], counts["standard through degree four"]) == expected
        print(regime, dict(counts), flush=True)
