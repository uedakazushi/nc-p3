"""Exclude a nonsquare decomposable annihilator for a rank-three projection.
Use a for u^2 in the elimination. Everything is over Q(u), u^4=-1.
"""

from itertools import product
from sympy import Matrix, symbols
from sympy.polys.matrices import DomainMatrix
import sympy as sp
import subprocess

x, y, z, w, a = symbols("x y z w a")
u = sp.Symbol("u")
v0 = [(1, 0), (0, 1), (x, y), (z, w)]


def mixed(v):
    o = (0, 0)
    return [(v[0], o), (v[1], o), (v[2], v[3])], [(v[0], v[1]), (o, v[2]), (o, v[3])]


def ns(v):
    T = symbols("t0:12")

    def t(i, j, r):
        return T[(i * 2 + j) * 3 + r]

    R, L = mixed(v)
    E = [
        sum(t(k, i, r) * L[r][l][j] + a * t(i, j, r) * R[r][l][k] for r in range(3))
        for i, j, k, l in product(range(2), repeat=4)
    ]
    return Matrix(E).jacobian(T)


def check(M, vs, commands, expected):
    code = (
        f"ring r=(0,a),({vs}),dp;minpoly=a^2+1;option(redSB);matrix M[16][12]="
        + ",".join(str(s).replace("**", "^") for s in M)
        + ";\n"
    )
    r = subprocess.run(
        ["Singular", "-q"],
        input=code + commands + "quit;\n",
        text=True,
        capture_output=True,
        check=True,
    )
    lines = [s for s in r.stdout.splitlines() if s and not s.startswith("//")]
    assert lines == expected, (lines, r.stderr)


def eliminate():
    check(
        ns([(1, 0), (1, 0), (x, y), (z, w)]),
        "x,y,z,w",
        "ideal G=std(minor(M,12));reduce(y^8,G);",
        ["0"],
    )
    check(
        ns(v0),
        "x,y,z,w",
        "ideal I=minor(M,12),y;ideal G=std(I);reduce(z^4,G);reduce(w^5,G);",
        ["0", "0"],
    )
    t = ",".join(map(str, symbols("t0:12")))
    for j in (0, 3, 6, 9):
        cmds = (
            f"matrix T[12][1]={t};ideal I=ideal(M*T),t{j}-1"
            + (",t0" if j else "")
            + ";ideal G=std(I);"
        )
        check(
            ns(v0).subs(y, 1),
            t + ",x,z,w",
            cmds + ("G[1];" if j else "vdim(G);"),
            ["1" if j else "3"],
        )
    h = Matrix([1, -1, 1] + [0] * 9)
    assert (ns(v0).subs({y: 1, w: 0, z: a, x: a - 1}) * h).applyfunc(
        lambda g: sp.rem(g, a * a + 1, a)
    ) == sp.zeros(16, 1)


def reduction(sign):
    def red(g):
        return sp.rem(
            sp.expand(
                g.subs({x: (a + 1) * w - 1, z: 2 * a * w - (a + 1) / 2})
                .subs(w, (sign * u - a) / 2)
                .subs(a, u**2)
            ),
            u**4 + 1,
            u,
        )

    H = Matrix(
        [
            [1, -2, 2 - (2 * a - 2) * w],
            [
                (2 * a - 2) * w - (a + 1),
                -(2 * a - 2) * w + (2 * a + 2),
                (2 * a - 2) * w - (2 * a + 2),
            ],
            [-(2 * a + 2) * w, 2 * w + (a + 1), (2 * a - 2) * w - 2],
            [2 * w + (a + 1), -4 * w - (3 * a + 1), 4 * w + (3 * a + 1)],
        ]
    )
    assert (ns(v0).subs(y, 1) * H.reshape(12, 1)).applyfunc(red).is_zero_matrix
    R = sp.zeros(6, 16)
    for s, i in enumerate([0, 4, 5]):
        R[s, i] = 1
        for r, j in enumerate([10, 11, 14, 15]):
            R[s, j] = H[r, s]

    for i, (A, B) in enumerate(zip(*mixed(v0))):
        for j, k in product(range(2), repeat=2):
            R[3 + i, 4 * j + 2 + k] = A[j][k]
            R[3 + i, 4 * (k + 2) + j] = u**3 * B[j][k]
    return R.subs(y, 1).applyfunc(red)


if __name__ == "__main__":
    assert __debug__
    eliminate()
    K = sp.QQ.cyclotomic_field(8)
    for sign in [1, -1]:
        R = reduction(sign)

        def elt(g):
            return sum(
                (K.convert(h) * K.unit**i for (i,), h in sp.Poly(g, u).terms()), K.zero
            )

        d = DomainMatrix([[elt(g) for g in row] for row in R.tolist()], R.shape, K)

        def I(n):
            return DomainMatrix.eye(4**n, K)

        def kron(A, B):
            return DomainMatrix(
                [
                    [c * t for c in r for t in s]
                    for r in A.to_list()
                    for s in B.to_list()
                ],
                (A.shape[0] * B.shape[0], A.shape[1] * B.shape[1]),
                K,
            )

        for n in (3, 4):
            E = [kron(kron(I(i), d), I(n - i - 2)) for i in range(n - 1)]
            assert 4**n - E[0].vstack(*E[1:]).to_sparse().rank() == {3: 20, 4: 36}[n]
    print(
        "PASS: nonsquare rank-one annihilator, all charts and both degree-four obstructions."
    )
