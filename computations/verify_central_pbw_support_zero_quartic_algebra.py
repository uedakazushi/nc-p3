"""Exact nilpotent algebra of the support-zero quadratic/quartic quotient.

This checks K = J2 + (F0,F4,F11,F22), not equality K = the full tangent
ideal.  Its nil-cube and support bounds pass to that full tangent quotient;
nonvanishing and the exact square module here are assertions about K only.
"""

from itertools import combinations_with_replacement

import sympy as sp


def presentation():
    x = sp.symbols("x0:21")
    v, u, w = x[0], x[13], x[16]
    rows = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
            (14, 15, 19), (10, 11, 12), (17, 18, 20)]
    forms = [u - 2*w, u + w, 2*u - w,
             8*v - u + w, 8*v - w, 8*v + u]
    j2 = [form*x[j] for form, row in zip(forms, rows) for j in row]
    j2.append(x[4]*x[18] - x[5]*x[15] + x[6]*x[11])
    quartics = [
        v*(-x[1]**2*x[18] + x[14]**2*x[5] - x[10]**2*x[6]),
        v*(-x[17]**2*x[4] + x[2]**2*x[15] + x[12]**2*x[6]),
        v*(x[20]**2*x[4] - x[19]**2*x[5] - x[3]**2*x[11]),
        v*(x[9]**2*x[18] - x[7]**2*x[15] + x[8]**2*x[11]),
    ]
    # (row, complementary row, mixed variable, opposite pure squares).
    sectors = [(0, 5, 4, (17, 20)), (5, 0, 18, (1, 9)),
               (1, 3, 5, (14, 19)), (3, 1, 15, (2, 7)),
               (2, 4, 6, (10, 12)), (4, 2, 11, (3, 8))]
    return x, rows, forms, j2, quartics, sectors


def compute():
    x, rows, forms, j2, quartics, sectors = presentation()
    v = x[0]
    gb = sp.groebner(j2 + quartics, *x, order="grevlex", domain=sp.QQ)

    def zero(expression):
        return gb.reduce(sp.expand(expression))[1] == 0

    nil = [v*x[mixed]*x[square]
           for _, _, mixed, squares in sectors for square in squares]
    nonzero_pairs = []
    for i, j in combinations_with_replacement(range(12), 2):
        if not zero(nil[i]*nil[j]):
            nonzero_pairs.append((i, j))
    assert nonzero_pairs == [(2*i, 2*i + 1) for i in range(6)]
    squares = [nil[i]*nil[j] for i, j in nonzero_pairs]
    assert all(zero(product*generator) for product in squares for generator in nil)

    # Twelve degree-four square terms have only the four displayed quartic
    # relations and form an eight-dimensional socle.  This is the whole
    # kernel of localization of Nil(K) at the six resonant generic points.
    socle = [v*x[mixed]*x[square]**2
             for _, _, mixed, pure in sectors for square in pure]
    assert all(zero(variable*element) for element in socle for variable in x)
    reductions = [sp.Poly(gb.reduce(element)[1], *x, domain=sp.QQ)
                  for element in socle]
    monomials = sorted(set().union(*(set(poly.monoms()) for poly in reductions)))
    coefficient_matrix = sp.Matrix([[poly.coeff_monomial(m) for m in monomials]
                                    for poly in reductions])
    assert coefficient_matrix.rank() == 8
    assert coefficient_matrix[:8, :].rank() == 8

    # Every cubic is supported on its own four-dimensional resonant row cone.
    for sector, (row, opposite, mixed, pure) in enumerate(sectors):
        off_pair = [j for k, block in enumerate(rows)
                    if k not in (row, opposite) for j in block]
        (opposite_mixed,) = set(rows[opposite]) - set(pure)
        annihilators = [forms[row], forms[opposite]]
        annihilators += [x[j] for j in off_pair]
        annihilators += [x[opposite_mixed], x[pure[0]]**2, x[pure[1]]**2]
        for generator in nil[2*sector:2*sector+2]:
            assert all(zero(a*generator) for a in annihilators)

        cross = v*x[mixed]*x[pure[0]]*x[pure[1]]
        assert all(zero(variable*cross) for variable in
                   [forms[row], forms[opposite], x[opposite_mixed]]
                   + [x[j] for j in off_pair + list(pure)])

        # The product is annihilated by the prime defining that cone.
        prime = [forms[row], forms[opposite]]
        prime += [x[j] for k, block in enumerate(rows) if k != row for j in block]
        assert all(zero(a*squares[sector]) for a in prime)

        # A monomial quotient proves that no additional polynomial along the
        # four cone coordinates kills this product: restrict to the old
        # six-plane with its opposite mixed coordinate zero.  K becomes
        # (v*a*s^2, v*a*t^2), and v^2*a^2*s*t has a nonzero multiple by every
        # nonzero polynomial in v and the three active-row coordinates.
        normals = sp.Matrix([[sp.expand(f).coeff(t) for t in (x[0], x[13], x[16])]
                             for f in forms])
        (line,) = normals[[row, opposite], :].nullspace()
        assert line[0] != 0
        line = line/line[0]
        substitution = {x[k]: v*entry for k, entry in zip((0, 13, 16), line)}
        substitution.update({x[j]: 0 for k, block in enumerate(rows)
                             if k not in (row, opposite) for j in block})
        substitution[x[opposite_mixed]] = 0
        restrict = lambda f: sp.expand(f.subs(substitution, simultaneous=True))
        assert all(restrict(f) == 0 for f in j2)
        actual = {sp.Poly(restrict(f), *x).monic().as_expr()
                  for f in quartics if restrict(f) != 0}
        expected = {v*x[mixed]*x[j]**2 for j in pure}
        assert actual == expected
        assert restrict(squares[sector]) == v**2*x[mixed]**2*x[pure[0]]*x[pure[1]]
        assert all(restrict(other) == 0 for k, other in enumerate(squares) if k != sector)

        # The sector's three classes are linearly independent over the four
        # cone coordinates, including where v or the mixed parameter vanishes.
        # Their distinct opposite-square monomials are s, t, and st; each has
        # both exponents at most one, hence no nonzero multiple by a polynomial
        # in the cone coordinates belongs to (v*a*s^2,v*a*t^2).
        assert [restrict(f) for f in nil[2*sector:2*sector+2] + [cross]] == [
            v*x[mixed]*x[pure[0]], v*x[mixed]*x[pure[1]],
            v*x[mixed]*x[pure[0]]*x[pure[1]]]

    print("K = J2 + four quartics: twelve cubic radical generators; nil-cube zero.")
    print("Exactly six nonzero generator products; their module is the direct sum")
    print("of the six four-dimensional resonant-cone coordinate rings, shifted by six.")
    print("Nil support is the union of those six cones (candidate quotient K only).")
    print("Generic-localization kernel is the eight-dimensional degree-four socle.")
    print("Nil Hilbert series: 6*(2*t^3+t^4)/(1-t)^4 + 8*t^4.")
    print("Cube-zero and the support containment pass to the full tangent quotient.")


if __name__ == "__main__":
    compute()
