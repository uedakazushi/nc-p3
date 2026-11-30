"""Check the Schur row, pencil classes and exceptional coefficients exactly."""
from itertools import product

import sympy as sp


def check_schur_row():
    a, b, c, x, y, u, v, h, k = sp.symbols("a b c x y u v h k")
    block = sp.Matrix([[a, b], [b, c]])
    j_p, j_q = sp.Matrix([x, y]), sp.Matrix([u, v])
    first = block.row_join(j_p).col_join(sp.Matrix([[x, y, h]]))
    mixed = block.row_join(j_q).col_join(sp.Matrix([[x, y, k]]))
    for bordered, col, value in [(first, j_p, h), (mixed, j_q, k)]:
        numerator = value * block.det() - (j_p.T * block.adjugate() * col)[0]
        assert sp.expand(bordered.det() - numerator) == 0


def check_conic_class():
    # Total transforms. Positions: three root-old, mixed pair 1, pair 2, star.
    root = (1, 1, 1, 0, 0, 0, 0, 0)
    third = (0, 0, 0, 1, 1, 0, 0, 1)
    for d in (0, 1, 2):
        profiles = [m for m in product(range(d + 1), repeat=8)
                    if sum(m) == 4 * d - 5 and sum(v*v for v in m) <= d*d]
        assert all(d == 2 and sorted(m) == [0]*5 + [1]*3 for m in profiles)
    for ends in [(3,), (1, 3), (2, 3), (1, 2, 3)]:
        chains = ends + (5, 7, 8)
        solutions = []
        for m in profiles:
            coeff = [mi - 1 + bi + ai for mi, bi, ai in zip(m, root, third)]
            sums = [sum(coeff[i:j]) for i, j in zip((0,) + chains, chains)]
            if sums == [0]*(len(chains)-1) + [1]:
                solutions.append(m)
                assert coeff == [0]*7 + [1]
        assert solutions == [(0, 0, 0, 0, 0, 1, 1, 1)]
        m, = solutions
        assert 4 - sum(v*v for v in m) == 1
        assert 2 - sum(x*y for x, y in zip(m, third)) == 1


if __name__ == "__main__":
    check_schur_row()
    check_conic_class()
    print("Schur numerators and all two-mark conic pencil classes verified")
