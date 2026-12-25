"""Cancellation and numerical actions for the relative diagonal transform."""

import sympy as sp


def cancellation():
    """General three-term shape after splitting the two triangle identities."""
    a, b, c, d = sp.symbols("a b c d")
    # Degrees -1, 0, 1. Row order in degree zero is Id, FL, FR.
    left = sp.Matrix([a, b, 1])
    right = sp.Matrix([[c, 1, d]]).subs(d, -a*c-b)
    basis = sp.Matrix.hstack(sp.Matrix([1, -c, 0]), sp.Matrix([0, 1, 0]), left)
    return left, right, basis


def form():
    # H^0, zero section, fiber, H^4, a root in the orthogonal complement.
    return sp.Matrix([
        [0, 0, 0, -1, 0], [0, -2, 1, 0, 0], [0, 1, 0, 0, 0],
        [-1, 0, 0, 0, 0], [0, 0, 0, 0, -2]])


def actions():
    r, a, b, s, x = sp.symbols("r a b s x")
    V = sp.Matrix([r, a, b, s, x])
    FR = sp.Matrix([a, 0, r+s-a, a, 0]).jacobian(V)
    FL = -sp.Matrix([a, 0, r+s+a, a, 0]).jacobian(V)
    line = sp.Matrix([r, a+r, b, s-2*a+b-r, x]).jacobian(V)
    return sp.eye(5)-FR, sp.eye(5)-FL, line


def twist(n):
    A = sp.eye(5)
    A[2, 0] = A[3, 1] = n
    return A


if __name__ == "__main__":
    left, right, basis = cancellation()
    assert sp.expand(right*left) == sp.zeros(1)
    A, B, line = actions()
    assert A*B == B*A == sp.eye(5)
    P = -A*line
    print("cube:", (P**3).tolist())
    print("sixth:", P**6 == twist(-12))
