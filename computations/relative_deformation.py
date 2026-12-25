"""Yoneda lifting and the relation ba = t c over the dual numbers.

An input consists of three matrices for a representation over Q with
b*a = 0. A lift of a,b must solve b*A+B*a=c. The cokernel obstruction
is c from ker a to coker b. The projective resolution has exactly one
length two relation. Its Hom complex has the same last differential.
"""
from sympy import Matrix, zeros


def matrix_units(m, n):
    for i in range(m):
        for j in range(n):
            x = zeros(m, n)
            x[i, j] = 1
            yield x


def pack(*blocks):
    return Matrix(sum((list(x) for x in blocks), []))


def analyze(a, b, c):
    r, s, t = a.cols, a.rows, b.rows
    if b.cols != s or c.shape != (t, r) or b * a != zeros(t, r):
        raise ValueError("expected a representation with ba zero")
    cochains = r * r + s * s + t * t, r * s + s * t + r * t, r * t
    d0 = zeros(cochains[1], 0)
    d1 = zeros(cochains[2], 0)
    for u in matrix_units(r, r):
        d0 = d0.row_join(pack(-a * u, zeros(t, s), -c * u))
    for v in matrix_units(s, s):
        d0 = d0.row_join(pack(v * a, -b * v, zeros(t, r)))
    for w in matrix_units(t, t):
        d0 = d0.row_join(pack(zeros(s, r), w * b, w * c))
    for x in matrix_units(s, r):
        d1 = d1.row_join(pack(b * x))
    for y in matrix_units(t, s):
        d1 = d1.row_join(pack(y * a))
    d1 = d1.row_join(zeros(t * r, r * t))
    assert d1 * d0 == zeros(cochains[2], cochains[0])
    ext = (cochains[0] - d0.rank(), cochains[1] - d0.rank() - d1.rank(),
           cochains[2] - d1.rank())
    solvable = d1.rank() == d1.row_join(pack(c)).rank()
    obstruction = zeros(t, 0)
    for x in a.nullspace():
        obstruction = obstruction.row_join(c * x)
    assert solvable == (b.row_join(obstruction).rank() == b.rank())
    assert ext[2] == (r - a.rank()) * (t - b.rank())
    return ext, solvable


if __name__ == "__main__":
    a0, b0 = zeros(0, 1), zeros(1, 0)
    for value in (0, 1):
        print("c =", value, analyze(a0, b0, Matrix([[value]])))
