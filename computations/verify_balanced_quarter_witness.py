#!/usr/bin/env python3
"""A balanced primitive fourth-root tensor and its conjugate, over QQ(i,sqrt(2))."""

from itertools import combinations, product
import sympy as s

I = s.I
h = s.sqrt(2) / 2
half = s.S.Half
letters = range(4)
pairs = list(product(letters, repeat=2))
entries = {
    "0001": 1,
    "0123": 1,
    "0132": 1,
    "0231": -1,
    "0321": -1,
    "0202": -2 * I * h,
    "0203": 1,
    "0212": 1,
    "0213": -h,
    "0303": -I * h,
    "0312": h,
    "0313": -half,
    "1212": I * h,
    "1213": -half,
    "1313": I * h / 2,
}
W = {}
for key, e in entries.items():
    w = tuple(map(int, key))
    for _ in range(4):
        assert W.get(w, e) == e
        W[w] = e
        e *= I if w[-1] > 1 else -I
        w = w[-1:] + w[:-1]


def cuts():
    for special in (False, True):
        U = {w: e for w, e in W.items() if not special or max(w) > 1}
        M = s.Matrix([[U.get(a + b, 0) for b in pairs] for a in pairs])
        assert M.rank() == 6 and M.reshape(4, 64).rank() == 4
        even = [j for j, (a, b) in enumerate(pairs) if (a < 2) == (b < 2)]
        odd = [j for j in range(16) if j not in even]
        assert M.extract(even, even).rank() == 2 and M.extract(odd, odd).rank() == 4
        assert M.extract(odd[:4], odd[4:]).det() != 0
        assert M[1, :].reshape(4, 4) == s.Matrix(
            [[-int(not special), 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
        )
        assert M[11, :].reshape(4, 4) == s.Matrix(
            [[0, -1, 0, 0], [-I, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
        )
        if not special:
            full = M
    return full


def points(M):
    x, y, z, t = s.symbols("x y z t")
    E = s.Matrix(
        [list(s.Matrix([[x, y, z, t]]) * v.reshape(4, 4)) for v in M.columnspace()]
    )
    minors = [
        s.expand(E[list(J), :].det(method="berkowitz"))
        for J in combinations(range(6), 4)
    ]

    def gb(F, variables):
        return s.groebner(F, *variables, extension=[I, h])

    assert not any(u.subs({x: 0, y: 0}) for u in minors)
    assert gb([u.subs({x: 0, y: 1}) for u in minors], (z, t)) == gb([z, t], (z, t))
    assert gb([u.subs(x, 1) for u in minors], (y, z, t)) == gb(
        [
            y**2 + 4 * h * (t**2 - I) * y - 2,
            z - 2 * h * t**3 + 3 * I * h * t,
            (t**2 - I) ** 2 + half,
        ],
        (y, z, t),
    )
    E0 = s.diag(1, s.sqrt(2) - 1)
    V = s.Matrix([[I * (1 - h), I * (-1 - h)], [1, 1]]) * E0
    assert all(s.expand(x) != 0 for x in V.T * s.Matrix([[0, 1], [1, 0]]) * V)


def shifts(W):
    M = s.Matrix([[0, -2 * I * h], [-I * h, 0]])
    T = [s.diag(1, -1, (-1) ** j * M) for j in letters]
    P = [
        s.diag(1, -1, s.Matrix([[I * h, 1], [half, I * h]])),
        s.diag(1, 1, s.Matrix([[-I * h, 1], [half, -I * h]])),
    ] * 2

    def apply(U, V):
        return (
            s.kronecker_product(*U[:2]) * V * s.kronecker_product(*U[2:]).T
        ).applyfunc(s.expand)

    assert apply(T, W) == -W and apply(P, W.conjugate()) == W
    assert all(v.det() != 0 for v in P)
    J = s.diag(1, 1, -1, -1)
    for j in letters:
        assert T[j] ** 2 == J and T[(j + 1) % 4] * T[j] == s.eye(4)


if __name__ == "__main__":
    M = cuts()
    points(M)
    shifts(M)
    print(
        "Balanced split limit, point support, order four symmetry and conjugate transport verified."
    )
