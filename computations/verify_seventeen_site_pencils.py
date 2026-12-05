"""Infinitesimal conic pencil and confluent square identities for 17-site graphs."""
from itertools import combinations

import sympy as sp


def check_contact():
    a, b, c, d, x = sp.symbols("A B C D x")
    modulus = x**2-b*x-a
    z = c+d*x
    assert sp.rem(x*z, modulus, x) == a*d+(b*d+c)*x
    reduced = sp.rem(z**2, modulus, x).subs(c, -d*b).expand()
    assert reduced.coeff(x) == -b*d**2
    for s in range(1, 14):
        for f in range(s+1):
            for va in range(s+1):
                for vb in range(s+1):
                    if f+va >= s and 2*f+vb >= s:
                        assert 2*f+min(va, vb) >= s


def check_jets():
    # Exact linear identities used when the missing square is the edge 01.
    # D_i has coefficient a_j at single j and -a_j at edge ij for j!=i.
    a = sp.symbols("a:4", nonzero=True)
    edges = list(combinations(range(4), 2))
    J = sp.Matrix([[a[j]+(sum(a) if i == j else 0) for j in range(4)]
                   + [-(a[v] if i == u else a[u] if i == v else 0) for u, v in edges]
                   for i in range(4)])
    missed = 4+edges.index((0, 1))
    cross = 4+edges.index((0, 2))
    assert J[1, missed] != 0 and J[1, cross] == 0
    assert J[2, missed] == 0
    assert [J[0, cross], J[2, cross], J[2, 0]] == [-a[2], -a[0], a[0]]
    assert max(11-k*(4-k) for k in (1, 2, 3)) == 8
    assert (15-2+1)//2+1 > 7
    assert 2*(4+3) == 14 and 4+3+1 > 7

    # Two missing basis secants: clean output coefficients in both patterns.
    for missing, clean in (
        (((0, 1), (0, 2)), ((0, 3), (1, 3), (2, 3))),
        (((0, 1), (2, 3)), ((0, 2), (0, 3), (1, 2), (1, 3))),
    ):
        columns = [4 + edges.index(edge) for edge in missing]
        for edge in clean:
            rows = [i for i in range(4) if i not in edge]
            assert J.extract(rows, columns).det().is_nonzero
    assert J.extract([3], [4 + edges.index(edge) for edge in ((0, 1), (0, 2))]).is_zero_matrix


def check_triple_hyperplane_difference():
    x = sp.symbols("x:4")
    a = sp.symbols("a:4", nonzero=True)
    e = sp.symbols("eta:4")
    d = sp.symbols("delta")
    b = [a_i - e_i for a_i, e_i in zip(a, e)]
    # The square of the tangent vector in the secant-square basis.
    tangent_square = sum(a_i * x_i for a_i, x_i in zip(a, x)) ** 2
    secant_expression = sum(a_i * sum(a) * x_i**2 for a_i, x_i in zip(a, x))
    secant_expression -= sum(a[i] * a[j] * (x[i] - x[j]) ** 2
                             for i, j in combinations(range(4), 2))
    assert sp.expand(tangent_square - secant_expression) == 0

    # The two active double jets have the same missing-column coefficient.
    jet_1 = a[1] * d - a[2] * e[0] / a[0]
    jet_2 = a[0] * d - a[2] * e[1] / a[1]
    tangent_coefficient = sum(a) - sum(b) - e[1]
    solution = sp.solve([jet_1, jet_2, e[2], tangent_coefficient],
                        [d, e[1], e[2], e[3]], dict=True)
    assert solution == [{d: a[2] * e[0] / (a[0] * a[1]),
                         e[1]: e[0], e[2]: 0, e[3]: -e[0]}]


def check_triple_plane_square_restriction():
    z = sp.symbols("z:4")
    y = sp.symbols("y:4")
    r = sp.symbols("r:4")
    delta = sp.symbols("delta:4")
    scale = sp.symbols("c")
    transported_square = sum(scale * r[i] * z[i] * sum(z) * y[i]**2
                             for i in range(4))
    transported_square -= sum(scale * r[i] * r[j] * z[i] * z[j] *
                              (y[i] - y[j])**2
                              for i, j in combinations(range(4), 2))
    correction = z[0] * z[1] * sum(delta[i] * y[i]**2 for i in range(4))
    transported_square -= correction
    common_square = scale * sum(r[i] * z[i] * y[i] for i in range(4))**2
    plane_equation = sum((1 - r[i]) * z[i] for i in range(4))
    assert sp.expand(transported_square - common_square + correction
                     - scale * plane_equation *
                     sum(r[i] * z[i] * y[i]**2 for i in range(4))) == 0


def check_stretched_plane_square_restriction():
    z = sp.symbols("z:4")
    y = sp.symbols("y:4")
    r = sp.symbols("r:4")
    scalar, ratio = sp.symbols("c d")
    diagonal = sum(r[i] * z[i] * y[i]**2 for i in range(4))
    square = sum(r[i] * z[i] * y[i] for i in range(4)) ** 2
    transported = scalar * ratio * sum(z) * diagonal
    transported -= scalar * sum(r[i] * r[j] * z[i] * z[j] *
                                (y[i] - y[j])**2
                                for i, j in combinations(range(4), 2))
    plane_equation = sum((1 - r[i]) * z[i] for i in range(4))
    expected = scalar * (square + (ratio - 1) * sum(z) * diagonal +
                         plane_equation * diagonal)
    assert sp.expand(transported - expected) == 0


def check_stretched_contact():
    x, y = sp.symbols("x y")
    ideal = sp.groebner([x * y, y**2 - x**3, x**4], y, x, domain=sp.EX)
    a, b, c, d, u, v, w, t = sp.symbols("a b c d u v w t")
    element = a * x + b * y + c * x**2 + d * x**3
    multiplier = u * x + v * y + w * x**2 + t * x**3
    product = ideal.reduce(sp.expand(element * multiplier))[1]
    square_product = ideal.reduce(sp.expand(element**2 * multiplier))[1]
    assert sp.expand(product).coeff(x, 2) == a * u
    assert square_product == a**2 * u * x**3
    assert ideal.reduce(sp.expand(element**2))[1] == a**2 * x**2 + (2*a*c+b**2) * x**3


if __name__ == "__main__":
    check_contact()
    check_jets()
    check_triple_hyperplane_difference()
    check_triple_plane_square_restriction()
    check_stretched_plane_square_restriction()
    check_stretched_contact()
    print("PASS: two-root contact equations, truncated valuations, one- and two-missing-edge first jets, the triple and stretched square restrictions, and stretched contact")
