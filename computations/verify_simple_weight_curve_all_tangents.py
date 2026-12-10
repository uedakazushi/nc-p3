"""Exact unrestricted tangent ranks on the entire simple-weight period-one curve.

Work over Q[b,1/(b(b-1))], not at sampled parameter values.  The old public
monomial chart supplies every tensor coefficient.  Weight blocks exhaust all
256 variations; a full-rank minor in each block controls every specialization.
Only b=1/2 is exceptional, and it is checked over Q.  The surface point (2,1)
also supplies an exact rank-ten symmetric, smooth witness for its component.
AS regularity is an input
from the existing PBW theorem, not a conclusion from these tangent ranks.
"""
import json
from functools import lru_cache
from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_simple_weight_torus import B, C, monomial_chart, rotate, solve_chart

WORDS = tuple(product(range(4), repeat=4))
PAIRS = tuple(product(range(4), repeat=2))
INDEX = {q: i for i, q in enumerate(PAIRS)}
ROWS = [INDEX[q] for q in ((0, 1), (0, 2), (0, 3), (3, 0), (1, 3), (2, 3))]
COLS = [INDEX[q] for q in ((2, 3), (1, 3), (0, 3), (3, 0), (0, 2), (0, 1))]
OTHER_ROWS = [i for i in range(16) if i not in ROWS]
OTHER_COLS = [i for i in range(16) if i not in COLS]


def is_unit(p):
    for part in sp.fraction(sp.cancel(p)):
        assert part != 0
        for factor, _ in sp.factor_list(part, B)[1]:
            assert sp.Poly(factor, B).monic().as_expr() in (B, B - 1)


def tangent_blocks(tensor):
    blocks = {d: [] for d in range(13)}
    for cut in (0, 1):
        matrix = sp.Matrix(16, 16, lambda i, j:
                           tensor.get(rotate(PAIRS[i] + PAIRS[j], (-cut) % 4), 0))
        pivot = matrix.extract(ROWS, COLS)
        is_unit(pivot.det())
        inverse = pivot.inv()
        assert (matrix.extract(OTHER_ROWS, OTHER_COLS)
                - matrix.extract(OTHER_ROWS, COLS) * inverse
                * matrix.extract(ROWS, OTHER_COLS)).applyfunc(sp.factor) == sp.zeros(10)
        left, right = sp.zeros(10, 16), sp.zeros(16, 10)
        a = -(matrix.extract(OTHER_ROWS, COLS) * inverse).applyfunc(sp.factor)
        b = -(inverse * matrix.extract(ROWS, OTHER_COLS)).applyfunc(sp.factor)
        for i, row in enumerate(OTHER_ROWS):
            left[i, row] = 1
            for j, col in enumerate(ROWS):
                left[i, col] = a[i, j]
        for i, col in enumerate(OTHER_COLS):
            right[col, i] = 1
            for j, row in enumerate(COLS):
                right[row, i] = b[j, i]
        assert left * matrix == sp.zeros(10, 16)
        assert (matrix * right).applyfunc(sp.factor) == sp.zeros(16, 10)
        for i, n in enumerate(OTHER_ROWS):
            for j, t in enumerate(OTHER_COLS):
                degree = sum(PAIRS[n]) + sum(PAIRS[t])
                row = []
                for q in WORDS:
                    z = rotate(q, cut)
                    value = sp.factor(left[i, INDEX[z[:2]]] * right[INDEX[z[2:]], j])
                    if sum(q) == degree:
                        row.append(value)
                    else:
                        assert value == 0
                denominator = sp.lcm([sp.denom(x) for x in row])
                is_unit(denominator)
                row = [sp.cancel(x * denominator) for x in row]
                divisor = sp.gcd_list(row)
                is_unit(divisor)
                blocks[degree].append([sp.cancel(x / divisor) for x in row])
    return {d: sp.Matrix(rows) for d, rows in blocks.items()}


def surface_center_witness():
    """Degree-four center at (b,c)=(2,3); this does not identify its component."""
    main, _ = solve_chart(monomial_chart()[0])
    tensor = {q: v.subs({B: 2, C: 3}) for q, v in main.items()}
    descending = [j for j, q in enumerate(PAIRS) if q[0] > q[1]]
    rules = []
    for cut in range(4):
        matrix = sp.Matrix(16, 16, lambda i, j:
                           tensor.get(rotate(PAIRS[i] + PAIRS[j], (-cut) % 4), 0))
        columns = sp.Matrix.hstack(*matrix.columnspace())
        assert columns.cols == 6
        columns = columns * columns.extract(descending, list(range(6))).inv()
        rewrite = {}
        for j, index in enumerate(descending):
            rewrite[PAIRS[index]] = {q: -columns[k, j] for k, q in enumerate(PAIRS)
                                    if k not in descending and columns[k, j] != 0}
            assert all(q < PAIRS[index] and sum(q) == sum(PAIRS[index])
                       for q in rewrite[PAIRS[index]])
        rules.append(rewrite)

    @lru_cache(None)
    def normal(word, start):
        for i in range(len(word) - 1):
            if word[i] > word[i + 1]:
                answer = {}
                for pair, a in rules[(start + i) % 4][word[i:i + 2]].items():
                    for q, b in normal(word[:i] + pair + word[i + 2:], start).items():
                        answer[q] = answer.get(q, 0) + a * b
                return {q: a for q, a in answer.items() if a != 0}
        return {word: sp.Integer(1)}

    # Check both reductions at every indexed quadratic overlap.
    for start in range(4):
        for word in product(range(4), repeat=3):
            if word[0] > word[1] > word[2]:
                other = {}
                for pair, a in rules[(start + 1) % 4][word[1:]].items():
                    for q, b in normal(word[:1] + pair, start).items():
                        other[q] = other.get(q, 0) + a * b
                assert {q: a for q, a in other.items() if a != 0} == normal(word, start)

    basis = tuple(combinations_with_replacement(range(4), 4))
    dimensions = []
    for weight in range(13):
        columns = [(i, q) for i in range(4) for q in basis if sum(q) == weight]
        rows = {}
        for col, (i, q) in enumerate(columns):
            for x in range(4):
                for key, value in normal(q + (x,), i).items():
                    rows.setdefault((i, x, key), [0] * len(columns))[col] += value
                for key, value in normal((x,) + q, (i - 1) % 4).items():
                    rows.setdefault(((i - 1) % 4, x, key), [0] * len(columns))[col] -= value
        matrix = sp.Matrix(list(rows.values()))
        dimensions.append(len(columns) - matrix.rank())
    assert dimensions == [int(i in (0, 4, 6, 8, 12)) for i in range(13)]
    return {'parameters': [2, 3], 'degree4_center_by_weight': dimensions,
            'component_identification': 'not established by this necessary test'}


def surface_walsh_witness():
    """Exact hypotheses for the geometric Walsh-containment argument, over Q."""
    main, _ = solve_chart(monomial_chart()[0])
    tensor = {q: v.subs({B: 2, C: 1}) for q, v in main.items()}
    opposite = sp.Matrix(16, 16, lambda i, j:
                         tensor.get((PAIRS[i][0], PAIRS[j][0],
                                     PAIRS[i][1], PAIRS[j][1]), 0))
    assert opposite.rank() == 10
    diagonal = (2, 1, 1, 1)
    for q in WORDS:
        exchanged = (q[2], q[1], q[0], q[3])
        assert diagonal[q[0]] * tensor.get(q, 0) == (
            diagonal[q[2]] * tensor.get(exchanged, 0))
    # Existing all-parameter finite-edge criterion, u=b, v=1-b/c.
    u, v = sp.Integer(2), sp.Integer(-1)
    discriminant = 4*u*u-4*u+4*v*v-4*v+1
    assert discriminant == 17
    blocks = tangent_blocks(tensor)
    dimensions = [m.cols - m.rank() for m in blocks.values()]
    assert sum(m.cols for m in blocks.values()) == 256
    assert sum(m.rows for m in blocks.values()) == 200
    assert dimensions == [0, 1, 2, 6, 9, 13, 14, 13, 9, 6, 2, 1, 0]
    assert sum(dimensions) == 76
    return {'parameters': [2, 1], 'opposite_rank': 10,
            'position_zero_symmetrizer': list(diagonal),
            'finite_edge_discriminant': int(discriminant),
            'tangent_by_weight': dimensions, 'affine_tangent': 76,
            'proof_inputs': 'Existing PBW AS theorem, rank-ten irreducible closure '
                            'in Walsh, and independent finite-edge dimension bound'}


def verify():
    _, tensor = solve_chart(monomial_chart()[0])
    blocks = tangent_blocks(tensor)
    expected = [0, 1, 2, 6, 9, 13, 13, 13, 9, 6, 2, 1, 0]
    minors = [1, -B, B**3, B**6*(B-1), -B**8*(B-1), -B**9*(B-1)**2,
              -B**6*(B-1)*(2*B-1)**2, -B**5*(B-1)**2, -B**4*(B-1),
              -B*(B-1), 1, 1, 1]
    output = []
    for degree, matrix in blocks.items():
        # Rational-function rank proves that all larger minors vanish identically.
        _, columns = DomainMatrix.from_Matrix(matrix).to_field().rref()
        _, rows = DomainMatrix.from_Matrix(matrix[:, list(columns)].T).to_field().rref()
        minor = sp.factor(matrix.extract(list(rows), list(columns)).det(method='domain-ge'))
        assert sp.expand(minor - minors[degree]) == 0
        dimension = matrix.cols - len(columns)
        assert dimension == expected[degree]
        special_dimension = matrix.cols - matrix.subs(B, sp.Rational(1, 2)).rank()
        assert special_dimension == dimension + (2 if degree == 6 else 0)
        output.append({'weight': degree, 'variables': matrix.cols, 'rank': len(columns),
                       'tangent': dimension, 'minor': str(minor),
                       'half_tangent': special_dimension})
    assert sum(m.cols for m in blocks.values()) == 256
    assert sum(m.rows for m in blocks.values()) == 200
    assert sum(expected) == 75
    return {'field': 'Q(b); specialization over Q', 'domain': 'b*(b-1) != 0',
            'blocks': output, 'affine_tangent': 75, 'exceptional_b': '1/2',
            'exceptional_affine_tangent': 77, 'cyclic_degree4': [19, 21],
            'surface_center_witness': surface_center_witness(),
            'surface_walsh_witness': surface_walsh_witness()}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
