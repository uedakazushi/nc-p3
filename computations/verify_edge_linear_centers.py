"""Rational tests of both component predicates under independent frame changes."""
from itertools import combinations
from edge_linear_centers import analyze, sp
from verify_edge_syzygy_ranks import septic

E = sp.eye(4)


def a(i, j):
    return E[:, i]*E[j, :]


def comm(i, j):
    return a(i, j)-a(j, i)


def rows(rel):
    return sp.Matrix.vstack(*(r.reshape(1, 16) for r in rel))


def check(r, n, d, c=False):
    b = sp.Matrix([[1, -1, 2, 1], [1, 0, 0, 3], [1, 0, 1, 0], [2, 1, 3, 0]])
    l = sp.Matrix([[0, 1, 1, 1], [1, -2, 3, 0], [0, 1, 1, 2], [2, 0, 1, 2]])
    h = sp.eye(6)
    h[1, 4] = 3
    h[5, 0] = -2
    for data in (r, h*r*sp.kronecker_product(l, b)):
        assert analyze(data) == {"linear_syzygies": n, "S(2,3)": d, "C65": c}


def main():
    assert __debug__
    check(sp.Matrix(6, 16, lambda i, j: sp.Rational(str(septic()[i].get(j, 0)))), 1, False, True)
    horizontal = [comm(i, j) for i, j in combinations(range(3), 2)]
    check(rows(horizontal+[comm(3, i) for i in range(3)]), 4, True)
    check(rows(horizontal+[comm(3, i)-a(i, i) for i in range(3)]), 1, True)
    check(rows(horizontal+[a(3, i)-(i+1)*a(i, 3) for i in range(3)]), 1, False)
    check(rows(horizontal+[comm(3, i)-(i+1)*a(i, 0) for i in range(3)]), 1, True)
    z = [comm(i, j) for i, j in combinations(range(4), 2) if j >= 2]
    for q, d in ((a(2, 2), True), (a(0, 0)+a(2, 2), True), (a(0, 2), True),
                 (a(0, 1), False), (a(0, 0)+a(1, 2), False), (a(0, 2)+a(1, 3), False)):
        check(rows(z+[q+2*comm(0, 1)]), 2, d)
    check(rows([comm(i, j) for i in (0, 1) for j in (2, 3)]
               +[comm(0, 1)-comm(2, 3), a(0, 1)+a(1, 0)]), 0, False)
    print("PASS linear centers, both frame choices, all four nullities")


if __name__ == "__main__":
    main()
