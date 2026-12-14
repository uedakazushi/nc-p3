"""Full Pfaffian linearizations on the six cones, using rational arithmetic."""

from itertools import combinations
from sympy import Matrix, Poly
from verify_polynomial_poisson_dimensions import (
    X,
    exceptional_tangent,
    gradient,
    log_form,
    monomials,
    pullback_tangent,
    rational_form,
)


def der(form):
    m = form.jacobian(X)
    return m.T - m


def pf(a, b):
    return sum(
        a[i, j] * b[k, l] * (-1) ** (i + j - 1)
        for i, j in combinations(range(4), 2)
        for k, l in [sorted(set(range(4)) - {i, j})]
    )


def run():
    x, y, z, w = X
    q = x * x + 2 * x * y + 3 * y * y + z * w
    f = x * x + y * y + z * z + w * w
    g = x * x + 2 * y * y + 3 * z * z + 5 * w * w
    h = x * y * z + y**3 + z**3 + w**3
    bases = [
        m * (X[i] * gradient(X[j]) - X[j] * gradient(X[i]))
        for i, j in combinations(range(4), 2)
        for m in monomials(X, 2)
    ]
    plane = pullback_tangent()[:-3]
    S = sum((c * v for c, v in enumerate(plane, 1)), Matrix.zeros(4, 1))
    E = sum(exceptional_tangent()[::5], Matrix.zeros(4, 1))
    samples = [
        log_form(list(X), (1, 2, 4, -7)),
        log_form([x, y, q], (1, 3, -2)),
        rational_form(f, g, 2, 2),
        rational_form(x, h, 1, 3),
        S,
        E,
    ]
    assert (
        Matrix(
            [
                [Poly(u, *X).coeff_monomial(m) for u in b for m in monomials(X, 3)]
                for b in bases
            ]
        )
        .to_DM()
        .rank()
        == 45
    )
    for a, dim in zip(samples, (15, 17, 17, 22, 18, 14), strict=True):
        d = der(a)
        assert pf(d, d).expand() == 0
        mat = Matrix(
            [
                [p.coeff_monomial(u) for u in monomials(X, 4)]
                for p in [Poly(pf(d, der(b)), *X) for b in bases]
            ]
        )
        rank = mat.to_DM().rank()
        assert rank == 45 - dim
        print("rank", rank, "kernel", dim)


if __name__ == "__main__":
    run()
