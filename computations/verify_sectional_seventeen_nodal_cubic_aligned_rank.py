"""Resolve the six residual Koszul coordinates on the whole aligned branch."""
from itertools import combinations, product

from sympy import Poly, QQ, symbols
from sympy.polys.rings import ring
from verify_sectional_seventeen_nodal_cubic_intrinsic_relations import (
    PolynomialElimination, contractions, koszul_rows, pencils, systems,
)
from verify_sectional_seventeen_nodal_cubic_smooth_direction_cover import ONE, T, Chart

INDICES = list(product(range(2), repeat=3))


def multilinear(blocks, n):
    rows = []
    for axis, block in enumerate(blocks):
        for idx in INDICES:
            if idx[axis]:
                continue
            target = list(idx)
            target[axis] = 1
            offsets = [n*INDICES.index(idx), n*INDICES.index(tuple(target))]
            rows.extend({offsets[k//n]+k % n: v for k, v in line.items()} for line in block)
    return rows


def residual_space(blocks, n, t, second_scale, algebra):
    # Evaluate the two degree-(1,1,1) multiples of each constant covector against dual relations.
    dual = algebra.kernel(multilinear(blocks, n), 8*n)
    rows = []
    one, zero = algebra.one, algebra.zero
    for v in dual:
        for i in (0, 1):
            row = {j: sum((a*b*v.get(n*INDICES.index((i, p, q))+j, zero)
                           for p, a in enumerate((-t, one))
                           for q, b in enumerate((-one, second_scale))), zero) for j in range(n)}
            rows.append(row)
    result = [row for row, _ in algebra.echelon(rows)]
    assert len(result) == 6
    return result


def exterior_block(block, vectors, size, algebra):
    triples = list(combinations(range(6), 3))
    rows = []
    for source in block:
        restricted = [[sum((entry*source.get(side*size+j, algebra.zero) for j, entry in v.items()),
                           algebra.zero) for v in vectors] for side in range(2)]
        for pair in combinations(range(6), 2):
            row = {}
            for k, tri in enumerate(triples):
                if set(pair).issubset(tri):
                    j = next(j for j in tri if j not in pair)
                    for side in range(2):
                        row[side*20+k] = (-1)**tri.index(j)*restricted[side][j]
            rows.append(row)
    return [row for row, _ in algebra.echelon(rows)]


def aligned_certificate(cone, t, algebra):
    one = algebra.one
    scale = one if cone else t
    h, y = systems(cone, t, one, scale)
    full = algebra.kernel(koszul_rows(h, y), 144)
    assert len(full) == 19
    blocks = pencils(h, contractions(h, cone, t, one, scale), full, algebra)
    residual = residual_space(blocks, len(full), t, scale, algebra)
    wedge = [exterior_block(block, residual, len(full), algebra) for block in blocks]
    assert len(algebra.echelon(multilinear(wedge, 20))) == 160


def verify():
    aligned_certificate(True, ONE, PolynomialElimination(one=ONE))
    guards = []
    for seed in (1, 2, 3):
        chart = Chart(seed)
        aligned_certificate(False, T, chart)
        guards.append(chart.factors)
    z = symbols("z")
    for f in set.intersection(*guards):
        modulus = Poly(sum(c*z**i for (i, j), c in f), z)
        if modulus.degree() == 1:
            value = QQ(-int(modulus.TC()), int(modulus.LC()))
            if value in (0, 1):
                continue
            field = QQ
        else:
            field = QQ.alg_field_from_poly(modulus, alias="a")
            value = field.unit
        constants, _ = ring("dummy", field)
        aligned_certificate(False, constants.ground_new(value), PolynomialElimination(one=constants.one))
    print("Every aligned smooth and cone datum has intrinsic dimension two; exterior cube vanishes everywhere.")


if __name__ == "__main__":
    verify()
