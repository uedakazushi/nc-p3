"""Repeated root on a trisecant with only one admissible pair, over Q."""

from sympy import Matrix, diag, eye
from verify_two_mark_one_line import odd_rank


def verify():
    A = Matrix([[1, 1], [0, 1]])
    B = Matrix([[2, 1], [1, 3]])
    e, psi = Matrix([1, 0]), Matrix([[0, 1]])
    r, p = Matrix([1, 2]), Matrix([1, 3])
    J, L = Matrix([[4, 1]]), Matrix([[1, 2]])
    D = diag(1, 3)
    for C, expected in [(diag(1, 2), 28), (eye(2), 26)]:
        g, h = r * psi, e * p.T
        j = e * J / (J * C.inv() * r)[0]
        l = psi.T * L / (p.T * D.inv() * L.T)[0]
        m, i = -C.inv() * g * B, -A.inv() * j * D
        f, k = -C.T * l.T * A.inv(), -D.inv() * h.T * B.T
        assert odd_rank(A, B, C, D, C * D, B, g, h, i, j, k, l, f, m) == expected
    print("PASS: single-edge ranks 28 and 26 over Q")


if __name__ == "__main__":
    verify()
