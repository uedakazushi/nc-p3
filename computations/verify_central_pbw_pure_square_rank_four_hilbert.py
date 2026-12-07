"""Exclude maximal rank-four supports via generic Hilbert dimensions."""

from collections import Counter
from itertools import product

from sympy import GF, I, QQ, sqrt, symbols, sympify
from sympy.polys.matrices import DomainMatrix

from verify_central_pbw_pure_square_rank_four_generic_duals import flattenings, tensor_blocks
from verify_central_pbw_pure_square_rank_four_maximal_supports import WORDS, maximal_supports

PRIME = 193


def coefficients(regime, modular=False):
    h, q = symbols("h q")
    if modular:
        field = GF(PRIME)
        if regime == "cancel":
            h = next(x for x in range(PRIME) if (x**4+1) % PRIME == 0)
        else:
            h = 2
        q = 1
    elif regime == "cancel":
        h = (1+I)/sqrt(2)
        field = QQ.algebraic_field(h).frac_field(q)
    else:
        field = QQ.frac_field(h)
    r = h**2
    q = {"a_lt_b": 1, "b_lt_a": r*r, "equal": 1+r*r, "cancel": q}[regime]
    return field, tuple(field.from_sympy(sympify(x)) for x in (h, 1, 2*r, r, 1, q))


def relation_matrices(support, field, values):
    tensor = {(i,)*4: field.one for i in range(4)}
    tensor.update({w: values[WORDS[w]] for w in support})
    return flattenings(tensor, field)


def cubic_standard_modular(matrices):
    # Column spaces of the cuts are the primal relation spaces.
    relations = [matrix.columnspace() for matrix in matrices]
    return all(space.shape[1] == 6 for space in relations) and all(
        tensor_blocks(relations[i], relations[(i+1) % 4])[1].rank() == 44
        for i in range(4)
    )


def hilbert_dimension(relations, degree, start, field):
    """Rank the inserted relation matrix in disjoint blocks of word columns."""
    width = 4**degree
    components = list(range(width))

    def root(i):
        while components[i] != i:
            components[i] = components[components[i]]
            i = components[i]
        return i

    rows = []
    for pos in range(degree - 1):
        tail = 4**(degree - pos - 2)
        for prefix, suffix in product(range(4**pos), range(tail)):
            for relation in relations[(start + pos) % 4]:
                row = {tail*(16*prefix+col)+suffix: c for col, c in relation.items()}
                rows.append(row)
                entries = iter(row)
                rep = next(entries)
                for col in entries:
                    components[root(col)] = root(rep)
    blocks = {}
    for row in rows:
        blocks.setdefault(root(next(iter(row))), []).append(row)
    rank = 0
    for block in blocks.values():
        columns = sorted({col for row in block for col in row})
        index = {col: i for i, col in enumerate(columns)}
        entries = {i: {index[j]: c for j, c in row.items()} for i, row in enumerate(block)}
        rank += DomainMatrix.from_dod(entries, (len(block), len(columns)), field).rank()
    return width - rank


def check_regime(regime):
    field, values = coefficients(regime)
    finite_field, finite_values = coefficients(regime, modular=True)
    counts = Counter()
    fifth_profiles = Counter()
    for support in maximal_supports(regime)[1]:
        sample = relation_matrices(support, finite_field, finite_values)
        if not cubic_standard_modular(sample):
            continue

        matrices = relation_matrices(support, field, values)
        # Keep all nonzero cut columns as generators; no basis choice is needed.
        relations = [list(matrix.transpose().to_dod().values()) for matrix in matrices]
        fourth = tuple(hilbert_dimension(relations, 4, start, field) for start in range(4))
        if fourth != (35,)*4:
            assert max(fourth) > 35
            counts["degree four"] += 1
            continue
        fifth = tuple(hilbert_dimension(relations, 5, start, field) for start in range(4))
        assert max(fifth) > 56
        counts["degree five"] += 1
        fifth_profiles[fifth] += 1
    return counts, fifth_profiles


if __name__ == "__main__":
    for regime, expected_fourth in (
        ("a_lt_b", 56), ("b_lt_a", 56), ("equal", 28), ("cancel", 28),
    ):
        counts, fifth_profiles = check_regime(regime)
        assert counts == {"degree four": expected_fourth, "degree five": 8}
        assert fifth_profiles == {(63, 64, 63, 64): 4, (64, 63, 64, 63): 4}
        print(regime, dict(counts), dict(fifth_profiles), flush=True)
