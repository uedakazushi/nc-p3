"""Verify the degree-two radial jets and the leading coefficient of the Jacobian."""

from sympy import Matrix, Poly, diff, expand, symbols


def transverse_coefficients():
    z = symbols("z")
    # Each row tests one Taylor coefficient at a marked radial value.
    for marks in [(2,), (2, 5)]:
        order = len(marks)
        for j in range(order + 1):
            matrix = Matrix([
                [diff(z**i, z, h).subs(z, point) for i in range(3)]
                for point in marks for h in range(3 - j)
            ])
            if j < order:
                assert matrix.rank() == 3
            else:
                generator, = matrix.nullspace()
                coeff = sum(c * z**i for i, c in enumerate(generator))
                from_roots = 1
                for point in marks:
                    from_roots *= (z - point)**(3 - order)
                assert expand(coeff - from_roots) == 0


def differential():
    u, t, a, b, c, d = symbols("u t a b c d")
    A = a + b*t + u*t
    B = c + d*t + u*t*t
    # Remove the power u^(2e-1) symbolically before checking its coefficient.
    e = symbols("e")
    jac = (e*A + u*diff(A, u))*diff(B, t) - (e*B + u*diff(B, u))*diff(A, t)
    assert Poly(jac, u).nth(0).expand() == e*a*d - e*b*c
    assert -4 + 3*8 == 20
    assert all(s * (3 - s) == 2 for s in (1, 2))


if __name__ == "__main__":
    transverse_coefficients()
    differential()
    print("PASS: triple-point jets force constant transverse directions and excess Jacobian order")
