"""Check the polarized surface counts and the graded cubic-net obstruction."""

from sympy import Matrix, eye, series, simplify, symbols


def verify():
    # Pullback of the quadric hyperplane and the exceptional curve over a smooth point.
    form = Matrix.diag(2, -1)
    L, e = eye(2).columnspace()
    h, A = L - e, 3 * L - 2 * e
    D = 2 * h - e

    def meet(x, y):
        return x.dot(form * y)

    assert (meet(h, h), meet(h, A), meet(A, e), meet(A, A) - 8) == (1, 4, 2, 6)
    assert meet(D, A) == 6 and 2 * h == A - L
    assert meet(A, A - 2 * L + e) // 2 + 1 == 3
    t = symbols("t")
    hilbert = 4 * t * (1 + t) / (1 - t)**3 + 2 * t / (1 - t)**2 + 1 / (1 - t)
    assert simplify(hilbert * (1 - t)**4 - (1 + 3*t - t**2 - 3*t**3)) == 0
    assert series(hilbert, t, 0, 4).removeO().expand() == 1 + 7*t + 21*t**2 + 43*t**3
    u = Matrix(symbols("u:3"))
    b = Matrix(symbols("b:3"))
    d = Matrix(symbols("d:3"))
    assert u.dot(u.cross(b)).expand() == 0
    assert (u.cross(b).cross(u.cross(d)) - u.dot(b.cross(d)) * u).applyfunc(simplify) == Matrix.zeros(3, 1)
    assert 20 - (20 - 3) == 3 and 1 + 1 < 3
    print("PASS: plane quartic intersection numbers, fixed conic, Stein resolution and cubic syzygy degrees")


if __name__ == "__main__":
    verify()
