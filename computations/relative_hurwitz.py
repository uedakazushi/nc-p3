"""Checks for the intrinsic recovery of a pencil from its trace curve."""
from itertools import product

from sympy import Matrix, diag, linear_eq_to_matrix, symbols


def centralizer():
    a, b, c, d = symbols("a b c d")
    m = Matrix([[a, b], [c, d]])
    x, y = diag(-1, 1), Matrix([[0, 1], [1, 0]])
    result = {}
    # An invertible projective centralizer scales each lift by a sign,
    # since its square is the identity.
    for i, j in product((1, -1), repeat=2):
        system = list(m*x - i*x*m) + list(m*y - j*y*m)
        kernel = linear_eq_to_matrix(system, [a, b, c, d])[0].nullspace()
        assert len(kernel) == 1
        r = kernel[0].reshape(2, 2)
        assert r.det() != 0
        result[(i, j)] = r
    return result


def invariants(n):
    if n < 5:
        raise ValueError("the secant reconstruction uses degree at least five")
    base, fiber = 2*n, n-2
    genus = 1 + base*(fiber-1)//4
    assert genus == 1 - n*(n-1)//2 + n*(n-2)
    assert n*(n-3) == 2*genus-2
    return genus, fiber, fiber-1, fiber-2


if __name__ == "__main__":
    print("projective centralizer", [list(m) for m in centralizer().values()])
    for degree in range(5, 10):
        print(degree, invariants(degree))
