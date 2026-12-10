"""All-parameter ambient tangents on the two remaining finite torus families.

Exact coefficients over Q(b,c) and Q(a).  Schur charts and every row scaling
use only specified units.  Maximal minors, not parameter sampling, cover the
whole domain.  AS regularity and component dimensions are separate inputs.
"""
import json
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_finite_torus_slices import double_middle
from verify_simple_weight_torus import B, C, monomial_chart, rotate, solve_chart
from verify_simple_weight_curve_all_tangents import ROWS, COLS

WORDS = tuple(product(range(4), repeat=4))
PAIRS = tuple(product(range(4), repeat=2))
INDEX = {q: i for i, q in enumerate(PAIRS)}


def unit_part_removed(value, symbols, units):
    numerator, denominator = sp.fraction(sp.cancel(value))
    assert numerator != 0
    allowed = {sp.Poly(x, *symbols).monic().as_expr() for x in units}
    for factor, _ in sp.factor_list(denominator, *symbols)[1]:
        assert sp.Poly(factor, *symbols).monic().as_expr() in allowed
    remaining = sp.Integer(1)
    for factor, exponent in sp.factor_list(numerator, *symbols)[1]:
        if sp.Poly(factor, *symbols).monic().as_expr() not in allowed:
            remaining *= factor**exponent
    return sp.expand(remaining)


def schur_blocks(tensor, weights, symbols, units, rows, cols):
    def degree(q):
        return sum(weights[j] for j in q)

    def is_unit(value):
        return unit_part_removed(value, symbols, units) == 1

    other_rows = [i for i in range(16) if i not in rows]
    other_cols = [i for i in range(16) if i not in cols]
    blocks = {d: [] for d in range(4 * max(weights) + 1)}
    pivots = []
    for cut in (0, 1):
        matrix = sp.Matrix(16, 16, lambda i, j:
                           tensor.get(rotate(PAIRS[i]+PAIRS[j], (-cut) % 4), 0))
        pivot = matrix.extract(rows, cols)
        determinant = sp.factor(pivot.det())
        assert is_unit(determinant)
        pivots.append(str(determinant))
        inverse = pivot.inv()
        left, right = sp.zeros(10, 16), sp.zeros(16, 10)
        a = -(matrix.extract(other_rows, cols)*inverse).applyfunc(sp.factor)
        b = -(inverse*matrix.extract(rows, other_cols)).applyfunc(sp.factor)
        for i, row in enumerate(other_rows):
            left[i, row] = 1
            for j, col in enumerate(rows):
                left[i, col] = a[i, j]
        for i, col in enumerate(other_cols):
            right[col, i] = 1
            for j, row in enumerate(cols):
                right[row, i] = b[j, i]
        assert (left*matrix).applyfunc(sp.factor) == sp.zeros(10, 16)
        assert (matrix*right).applyfunc(sp.factor) == sp.zeros(16, 10)
        for i, n in enumerate(other_rows):
            for j, t in enumerate(other_cols):
                total = degree(PAIRS[n])+degree(PAIRS[t])
                row = []
                for q in WORDS:
                    z = rotate(q, cut)
                    value = sp.factor(left[i, INDEX[z[:2]]]*right[INDEX[z[2:]], j])
                    if degree(q) == total:
                        row.append(value)
                    else:
                        assert value == 0
                denominator = sp.lcm([sp.denom(x) for x in row])
                assert is_unit(denominator)
                row = [sp.cancel(x*denominator) for x in row]
                divisor = sp.gcd_list(row)
                if not is_unit(divisor):
                    divisor = 1
                blocks[total].append([sp.cancel(x/divisor) for x in row])
    blocks = {d: sp.Matrix(r) for d, r in blocks.items()}
    assert sum(m.rows for m in blocks.values()) == 200
    assert sum(m.cols for m in blocks.values()) == 256
    return blocks, pivots


def rank_chart(matrix):
    _, cols = DomainMatrix.from_Matrix(matrix).to_field().rref()
    _, rows = DomainMatrix.from_Matrix(matrix[:, list(cols)].T).to_field().rref()
    return list(rows), list(cols)


def surface_reversal(tensor, normalized_words):
    incidence = sp.Matrix([[int(q[i] == j) for i, j in product(range(4), repeat=2)]
                           for q in normalized_words])
    columns = incidence.rref()[1]
    square = incidence[:, list(columns)]
    assert square.det() in (1, -1)
    inverse = square.inv()
    diagonal = [sp.Integer(1)]*16
    for k, j in enumerate(columns):
        diagonal[j] = sp.factor(sp.prod(
            tensor[tuple(3-v for v in q)]**(-inverse[k, l])
            for l, q in enumerate(normalized_words)))
        assert unit_part_removed(diagonal[j], (B, C), (B, C, B-1, B-C)) == 1
    for q in WORDS:
        assert sp.factor(sp.prod(diagonal[4*i+q[i]] for i in range(4))
                         * tensor.get(tuple(3-v for v in q), 0)-tensor.get(q, 0)) == 0
    return list(map(str, diagonal))


def verify_surface():
    chart, normalized_words, _ = monomial_chart()
    tensor, _ = solve_chart(chart)
    units = (B, C, B-1, B-C)
    blocks, pivots = schur_blocks(tensor, (0, 1, 2, 3), (B, C), units, ROWS, COLS)
    reversal = surface_reversal(tensor, normalized_words)
    expected = [0, 1, 2, 6, 9, 13, 14]
    certificates = []
    for degree in range(7):
        matrix = blocks[degree]
        rows, cols = rank_chart(matrix)
        assert matrix.cols-len(cols) == expected[degree]

        def minor(exchange=None):
            selected = list(rows)
            if exchange:
                selected[exchange[0]] = exchange[1]
                assert len(set(selected)) == len(rows)
            return sp.factor(matrix.extract(selected, cols).det(method='domain-ge'))

        exchanges = {4: [(3, 22)], 5: [None, (0, 27), (1, 27)],
                     6: [(1, 31), (2, 30)]}.get(degree, [None])
        minors = [minor(x) for x in exchanges]
        reduced = [unit_part_removed(x, (B, C), units) for x in minors]
        ideal = sp.groebner(reduced, B, C)
        assert list(ideal) == ([2*B-1, C-1] if degree == 6 else [1])
        certificates.append({'weight': degree, 'tangent': expected[degree],
                             'rows': rows, 'columns': cols, 'row_replacements': exchanges,
                             'minors': list(map(str, minors)),
                             'minors_modulo_units': list(map(str, reduced)),
                             'groebner_basis': list(map(str, ideal))})
    full = expected + expected[-2::-1]
    assert sum(full) == 76
    special = [m.cols-m.subs({B: sp.Rational(1, 2), C: 1}).rank() for m in blocks.values()]
    assert special == full[:6]+[15]+full[7:]
    return {'field': 'Q(b,c)', 'domain': 'b*c*(b-1)*(b-c) != 0',
            'schur_pivots': pivots, 'reversal_diagonals': reversal,
            'certificates': certificates, 'generic_tangent_by_weight': full,
            'affine_tangent': 76, 'only_exception': ['1/2', '1'],
            'exceptional_affine_tangent': sum(special)}


def verify_middle():
    a = sp.Symbol('a')
    indices = [1, 2, 3, 5, 7, 11]
    blocks, pivots = schur_blocks(double_middle(a), (0, 1, 1, 2), (a,),
                                  (a, a-1), indices, indices)
    expected = [0, 2, 7, 18, 21, 18, 7, 2, 0]
    output = []
    for degree, matrix in blocks.items():
        rows, cols = rank_chart(matrix)
        value = sp.factor(matrix.extract(rows, cols).det(method='domain-ge'))
        reduced = unit_part_removed(value, (a,), (a, a-1))
        assert reduced == (sp.expand((a+1)**3) if degree == 4 else 1)
        assert matrix.cols-len(cols) == expected[degree]
        special = matrix.cols-matrix.subs(a, -1).rank()
        assert special == expected[degree]+(3 if degree == 4 else 0)
        output.append({'weight': degree, 'tangent': expected[degree], 'minor': str(value),
                       'minus_one_tangent': special})
    assert sum(expected) == 75
    return {'field': 'Q(a)', 'domain': 'a*(a-1) != 0', 'schur_pivots': pivots,
            'blocks': output, 'affine_tangent': 75, 'exceptional_a': -1,
            'exceptional_affine_tangent': 78}


if __name__ == '__main__':
    print(json.dumps({'surface': verify_surface(), 'double_middle': verify_middle()}, indent=2))
