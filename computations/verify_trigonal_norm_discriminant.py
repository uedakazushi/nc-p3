"""Exact universal identities for a binary quadratic and two binary cubics."""

from sympy import Matrix, Poly, expand, symbols


def main():
    a, r, s, u, v, t = symbols("a r s u v t")
    g = symbols("g0:4")
    h = symbols("h0:4")
    quadratic = a * (t - r) * (t - s)
    first = sum(value * t**power for power, value in enumerate(g))
    second = sum(value * t**power for power, value in enumerate(h))

    columns = [Poly(form, t) for form in (quadratic, t * quadratic, first, second)]
    matrix = Matrix(4, 4, lambda row, col: columns[col].nth(row))
    wedge = first.subs(t, r) * second.subs(t, s) - first.subs(t, s) * second.subs(t, r)
    assert expand((s - r) * matrix.det(method="domain-ge") - a**2 * wedge) == 0

    # The root product is the projective resultant on the dense leading chart.
    gr, gs, hr, hs = symbols("gr gs hr hs")
    norm = Poly(a**3 * (u * gr + v * hr) * (u * gs + v * hs), u, v)
    disc_norm = norm.coeff_monomial(u * v)**2 - 4 * norm.coeff_monomial(u**2) * norm.coeff_monomial(v**2)
    assert expand(disc_norm - a**6 * (gr * hs - gs * hr)**2) == 0
    assert expand(Poly(quadratic, t).discriminant() - a**2 * (s - r)**2) == 0

    # The six coordinates of Q wedge tQ span all quadrics in its coefficients.
    q0, q1, q2 = symbols("q0 q1 q2")
    pencil = Matrix([[q0, 0], [q1, q0], [q2, q1], [0, q2]])
    monomials = [q0**2, q0 * q1, q0 * q2, q1**2, q1 * q2, q2**2]
    minors = [Poly(pencil.extract([i, j], [0, 1]).det(), q0, q1, q2) for i in range(4) for j in range(i + 1, 4)]
    assert abs(Matrix([[p.coeff_monomial(m) for m in monomials] for p in minors]).det()) == 1
    A, B, C, U, V, Z, W = symbols("A B C U V Z W")
    residual = Matrix([[2*U*A, U*B, V], [U*B, 2*U*C, Z], [V, Z, 2*W]])
    expected = 2*U*(U*(4*A*C - B**2)*W - (C*V**2 - B*V*Z + A*Z**2))
    assert expand(residual.det() - expected) == 0
    for j in range(1, 20):
        assert (2*j + 1) + j == 3*j + 1
    assert 4*(-8) + (33 - 3*3) == -8
    assert [(i, 8-i) for i in range(3, 5)] == [(3, 5), (4, 4)]
    profiles = []
    for v_fixed in (0, 1):
        for triples in range(2):
            for doubles in range(4):
                singles = 16 - 6*v_fixed - 9*triples - 4*doubles
                if singles >= 0 and 3*triples + doubles == 3 - 2*v_fixed:
                    profiles.append((v_fixed, triples, doubles, singles))
    assert sorted(profiles) == [(0, 0, 3, 4), (0, 1, 0, 7), (1, 0, 1, 6)]
    assert [p for p in profiles if sum(p[:3]) >= 3] == [(0, 0, 3, 4)]
    # Coordinates k, ell, h independent in the nonfixed double-line case.
    double_line = Matrix([[0,u,-v], [-u,-v,0], [v,0,0]])
    assert expand(double_line.det() + v**3) == 0
    assert double_line.subs({u:1,v:0}).rank() == 2
    alpha, beta = symbols("alpha beta")
    fixed = Matrix([[-v*alpha,u-v*beta,0], [-u,-v,0], [v,0,0]])
    assert fixed.det() == 0
    print("PASS: three conic fibres force three proper double centres")
    print("PASS: ternary residual determinant, raw syzygy degrees and ruled centre budgets")
    print("PASS: root determinant, binary norm discriminant and six independent quadratic minors")


if __name__ == "__main__":
    main()
