"""Dimensions of closed two-forms annihilating a traceless rank-two field."""

from sympy import Matrix, Poly
from verify_polynomial_poisson_dimensions import X, gradient, monomials
from itertools import combinations


def verify():
    t, u, x, y = X
    omega = [
        m * (X[i] * gradient(X[j]) - X[j] * gradient(X[i]))
        for i, j in combinations(range(4), 2)
        for m in monomials(X, 2)
    ]
    for name, v, F in [
        ("ss", [0, 0, x, -y], x * y),
        ("31", [0, 0, t, x], 2 * t * y - x * x),
        ("22", [0, 0, t, u], t * y - u * x),
    ]:

        def column(w):
            return [Poly(a, *X).coeff_monomial(m) for a in w for m in monomials(X, 3)]

        def contraction(a):
            m = a.jacobian(X)
            return (m - m.T) * Matrix(v)

        assert Matrix([column(a) for a in omega]).to_DM().rank() == 45
        k = Matrix([column(contraction(a)) for a in omega]).to_DM().rank()
        base = [m * (t * gradient(u) - u * gradient(t)) for m in (t * t, t * u, u * u)]
        base += [
            m * (2 * F * gradient(v) - v * gradient(F)) for m in (t, u) for v in (t, u)
        ]
        assert all(
            contraction(a).applyfunc(lambda f: f.expand()).is_zero_matrix for a in base
        )
        r = Matrix([column(a) for a in base]).to_DM().rank()
        assert k == 38 and r == 7
        print(name, k, r)


if __name__ == "__main__":
    verify()
