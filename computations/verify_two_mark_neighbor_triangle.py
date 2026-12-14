"""Two adjacent trisecant triangles and a pure Z solution. Exact over Q."""

from sympy import Matrix, Rational, diag
from verify_two_mark_one_line import odd_rank


def verify():
    A, C, D = diag(2, 1), diag(2, 1), diag(3, 1)
    B = Matrix([[2, 1], [1, 3]])
    S, R = B + diag(Rational(5, 3), 0), C * D
    g = Matrix([[0, 1], [0, 0]])
    h = Matrix([[0, 0], [Rational(3, 2), 2]])
    j = Matrix([[Rational(2, 3), 1], [0, 0]])
    l = diag(Rational(2, 3), 0)
    m, i = -C.inv() * g * B, -A.inv() * j * D
    f, k = -C.T * l.T * A.inv(), -D.inv() * h.T * B.T
    assert S.det() == (A * B).det() and B[0, 1] * B[1, 0] != 0
    assert odd_rank(A, B, C, D, R, S, g, h, i, j, k, l, f, m) == 24
    print("PASS: adjacent triangles, odd rank 24 over Q")


if __name__ == "__main__":
    verify()
