"""Exact identities for the centered critical quartic and the point at infinity."""

from sympy import Matrix, eye, expand, symbols


def quartic():
    a, b, c, s = symbols("A B C s")
    y = Matrix([[0, b, 0, 2*a*c], [1, 0, 0, 4*a**2],
                [0, 2*a, 0, b], [0, 0, 1, 0]])
    z = Matrix([[0, 0, c, 2*a*b], [0, 0, 2*a, c],
                [1, 0, 0, 4*a**2], [0, 1, 0, 0]])
    assert y*z == z*y
    assert (y*y - 2*a*z).expand() == b*eye(4)
    assert (z*z - 2*a*y).expand() == c*eye(4)
    f = y**3 + z**3 - 6*a*y*z - 3*b*y - 3*c*z + 6*a**3*eye(4)
    assert expand(f.trace()) == 0
    v = f.charpoly(s).as_expr()
    square = s**2 - 32*a**3*s + 148*a**6 + 36*a**2*b*c - 4*(b**3 + c**3)
    cube = a*s - 7*a**4 - b*c
    return (a, b, c, s), v, square, cube


if __name__ == "__main__":
    _, polynomial, q, l = quartic()
    print(expand(polynomial - q**2 - 64*l**3))
