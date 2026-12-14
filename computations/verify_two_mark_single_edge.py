"""Repeated root on a trisecant with only one admissible pair, over Q."""

from sympy import Matrix, diag, eye
from verify_two_mark_one_line import odd_rank


def verify_unipotent():
    A = Matrix([[1, 1], [0, 1]])
    B = Matrix([[2, 3], [0, 2]])
    C, D = diag(1, 2), Matrix([[1, 1], [1, 2]])
    R = Matrix([[3, 4], [4, 8]]) / 2
    e, psi = eye(2)[:, 0], eye(2)[:, 1]
    x, y = e / 2, Matrix([[1, 2]])
    w, z = x + psi, e.T
    u, v = Matrix([[1, 1]]), Matrix([[3, 1]])
    assert A * B == B * A and C * D != D * C
    assert A - eye(2) == e * psi.T and (A - eye(2))**2 == eye(2)*0
    for P in (R*(C*D).inv(), R*(D*C).inv()):
        assert P.det() == 1 and P.trace() == 2 and P != eye(2)
    g, i = x * u, e * y
    h, f = v.T * w.T, z.T * psi.T
    j, l = -A*i*D.inv(), -A.T*f.T*C.inv()
    m, k = -C.inv()*g*B, -D.inv()*h.T*B.T
    assert odd_rank(A, B, C, D, R, A*B, g, h, i, j, k, l, f, m) == 24
    print("PASS: nontrivial unipotent products and odd rank 24 over Q")


def verify():
    verify_unipotent()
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
