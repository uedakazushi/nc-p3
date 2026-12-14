"""Exact controls on Artin models and traces. No assertion that models are AS graphs."""
from itertools import combinations, product

import sympy as sp


def artin(variables, generators):
    ideal = sp.groebner(generators, *variables, domain=sp.QQ)
    leading = [g.LM(order=ideal.order).exponents for g in ideal.polys]
    bounds = [min(p[i] for p in leading if p[i] == sum(p)) for i in range(len(variables))]
    mons = [sp.prod(a**e for a, e in zip(variables, powers))
            for powers in product(*map(range, bounds))
            if not any(all(x >= y for x, y in zip(powers, p)) for p in leading)]
    columns = []
    for mon in mons:
        column = []
        for t in variables:
            f = sp.Poly(ideal.reduce(t*mon)[1], *variables)
            column.extend(f.coeff_monomial(b) for b in mons)
        columns.append(column)
    return len(mons), len(mons)-sp.Matrix(columns).rank()


def local():
    x, y, z = sp.symbols("x y z")
    # Both modules cyclic, supports meeting. Two residual ideals in a surface.
    for eq, a, b, expected in [
            (z, [x, y], [x, y], 3),
            (z, [x, y], [x, y**2], 4),
            (z, [x, y**2], [x**2, y], 5),
            (z, [x, y**2], [x, y**2], 6),
            (x**2+z**2, [x, y], [y, z], 5),
            (x**2+z**2, [x, y], [x, y], 6)]:
        generators = [eq]+[u*v for u in a for v in b]
        assert artin((x, y, z), generators) == (expected, 2)
    # The comparison column (-v,u) has u linear, v of order two.
    # Its residue on the fixed scheme cuts the length from four to three.
    matrix = sp.Matrix([[-y**2, x, y, z], [x, y, z, 0]])
    minors = [matrix[:, pair].det() for pair in combinations(range(4), 2)]
    # Use the component at the origin, forcing all products of degree three to vanish.
    truncation = list(sp.itermonomials([x, y, z], 3, 3))
    assert artin((x, y, z), minors+truncation) == (4, 3)
    assert artin((x, y, z), minors+truncation+[x, y**2]) == (3, 2)
    assert artin((x, y, z), [x, y**2, z**2]) == (4, 1)
    print("PASS: local QQ models of socle dimensions one, two and three")


def traces():
    # Coefficients ordered by increasing degrees, component by component.
    for q in (-1, 1):
        nodal = sp.eye(5)[:, :4]
        nodal[4, 0] = q
        digon = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
                           [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, q, 0]])
        for basis, image in [(nodal, nodal[::-1, :]),
                             (digon, digon[[3, 4, 5, 0, 1, 2], :]),
                             (digon, sp.diag(1, 1, 1, q, q, q)*digon[[2, 1, 0, 5, 4, 3], :])]:
            action, params = basis.gauss_jordan_solve(image)
            assert not params.rows and action**2 == sp.eye(4)
            assert action.trace() == 1+q
    print("PASS: both gluing signs in three nodal trace tests")


if __name__ == "__main__":
    local()
    traces()
