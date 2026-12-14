"""Square projection in the double-eighth spectrum.
Use a for u^2. Prove rank-three implications by explicit ideal membership,
and test the exceptional fourth-degree dimensions in Q(u), u^4=-1.
"""

from itertools import product
import subprocess
from sympy import symbols, Matrix
import sympy as sp
from sympy.polys.matrices import DomainMatrix

x, y, z, w, h, a, u = symbols("x y z w h a u")


def sq(v, b, c, d, e):
    T = symbols("t0:12")

    def t(i, j, r):
        return T[(i * 2 + j) * 3 + r]

    o = (0, 0)
    R = [(v, b), (c, o), (d, e)]
    L = [(v, d), (b, e), (c, o)]
    E = [
        sum(t(k, i, r) * L[r][l][j] + a * t(i, j, r) * R[r][l][k] for r in range(3))
        for i, j, k, l in product(range(2), repeat=4)
    ]
    return Matrix(E).jacobian(T)


V = (x, y)
B = (z, w)
models = [
    (V, B, (1, 0), (h, 0), (0, 1)),
    (V, B, (1, 0), (0, 1), (1, 0)),
    (V, (1, 0), (0, 0), (h, 0), (0, 1)),
    (V, (1, 0), (0, 0), (1, 1), (0, 1)),
]
line = Matrix([[0, a * h, h], [1, 0, 0], [-a, 0, 0], [0, -a, 1]])
infty = Matrix([[0, -a, -1], [1, 0, 0], [-a, 0, 0], [0, -y, -a * y]])
torus = Matrix([[0, 0, 0], [0, -a, 0], [0, 0, a * h], [1, 0, 0]])
exceptional = Matrix(
    [
        [0, h - a - 1, -h + a + 1],
        [1, (a - 1) / 2, (h - 2) / 2],
        [a * (h - 1), a * (2 - h) / 2, (a - 1) * (1 - h) / 2],
        [(1 - a - h) / 2, 2 * a - (2 * a - 1) * h / 2, (a + 2) * h / 2 - 2],
    ]
)


def claim(j, t, m):
    if (j, t) == (0, 3):
        if m == 0:
            return exceptional, [h * h - 2 * h + a + 1, z - a * h + a - 1, w, y]
        if m == 1:
            return line, [z + h, w, y + a * h + 1]
    if (j, t) == (2, 3):
        return infty, [h + 1, x]
    if (j, t) == (2, 9):
        return torus, [h * h + a, x, y]
    return None, [1]


def singular(entries):
    return ",".join(str(v).replace("**", "^") for v in entries)


def eliminate(j, t, m):
    M = sq(*models[j])
    tt = list(symbols("t0:12"))
    extras = ([x - 1], [x, tt[11] - 1], [x, tt[11]])[m] if (j, t) == (0, 3) else []
    H, conclusion = claim(j, t, m)
    if H is not None:
        conclusion = conclusion + [2 * (v - g) for v, g in zip(tt, H)]
    conditions = tt[:t:3] + [tt[t] - 1] + extras
    code = f"""
ring r=(0,a),({singular(tt)},x,y,z,w,h),dp;
minpoly=a^2+1;
matrix M[16][12]={singular(M)};
matrix T[12][1]={singular(tt)};
matrix H[4][3]={singular(tt)};
ideal N=minor(H,3);
ideal J=ideal(M*T),{singular(conditions)};ideal G=std(J);
ideal E={singular(conclusion)};
int i;
for(i=1;i<=4;i++){{size(reduce(N[i]^2*E,G));}}
quit;
"""
    r = subprocess.run(
        ["Singular", "-q"], input=code, capture_output=True, check=True, text=True
    )
    lines = [l for l in r.stdout.splitlines() if l and not l.startswith("//")]
    assert lines == ["0"] * 4, (j, t, m, lines)


def reduction(sign, case):
    def red(g):
        return sp.rem(sp.expand(sp.sympify(g).subs(sub).subs(a, u**2)), u**4 + 1, u)

    if case == 0:
        sub = {x: 1, y: 0, w: 0, z: a * h - a + 1, h: 1 + sign * u**3}
        H = exceptional
    else:
        sub = {x: 0, y: -a * h - 1, w: 0, z: -h, h: sign * (u + u**3) / 2}
        H = line
    sub = {k: sp.sympify(g).subs(h, sub[h]) for k, g in sub.items()}
    assert (sq(*models[0]) * H.reshape(12, 1)).applyfunc(red).is_zero_matrix
    R = sp.zeros(6, 16)
    for s, i in enumerate([0, 1, 4]):
        R[s, i] = 1
        for r, j in enumerate([10, 11, 14, 15]):
            R[s, j] = H[r, s]
    v, b, c, d, e = models[0]
    o = (0, 0)
    for i, (A, B) in enumerate(zip([(v, b), (c, o), (d, e)], [(v, d), (b, e), (c, o)])):
        for j, k in product(range(2), repeat=2):
            R[3 + i, 4 * j + 2 + k] = A[j][k]
            R[3 + i, 4 * (k + 2) + j] = u**3 * B[j][k]
    return R.applyfunc(red)


if __name__ == "__main__":
    assert __debug__
    for j, t in product(range(4), (0, 3, 6, 9)):
        for m in range(3 if (j, t) == (0, 3) else 1):
            eliminate(j, t, m)
    K = sp.QQ.cyclotomic_field(8)
    for sign, case in product([1, -1], [0, 1]):
        R = reduction(sign, case)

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
        "PASS: 18 charts, four maximal minors each, two exceptional pairs fail in degree four."
    )
