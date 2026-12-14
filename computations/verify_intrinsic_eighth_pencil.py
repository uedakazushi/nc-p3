"""Intrinsic construction and all-degree recognition of the three eighth charts.
No coefficient data files. The ring for each family is Q(u)[h], u^4=-1.
"""

from itertools import product, combinations
from sympy import symbols, Matrix
from sympy.polys.matrices import DomainMatrix as DM
import sympy as sp
from verify_external_eighth_pencil import monomial_bound, K, words, pairs
from verify_eighth_rank_two import gen, system
from verify_eighth_square import models, h, a, x, y, z, w, u
import subprocess


def ranktwo():
    sign = 1

    def red(g):
        return sp.rem(sp.expand(sp.sympify(g).subs(a, u**2)), u**4 + 1, u)

    P = (0, 1, sign * a, 0)
    H = Matrix([[1, -a], [0, 0], [0, 0], [-sign * a, sign]])
    be = [0, -sign, sign * a, 0]
    ga = [0, 1, a, 0]
    check = list(H)[:2] + list(H)[4:]
    assert (
        (system(*gen("X"), P, 1) * Matrix(check + be + ga))
        .applyfunc(red)
        .is_zero_matrix
    )
    R = sp.zeros(6, 16)
    R[0, 1] = R[1, 4] = 1
    for r, j in enumerate([10, 11, 14, 15]):
        R[0, j] = H[r, 0]
        R[1, j] = H[r, 1]
        R[2, j] = P[r]
    for idx, (A, B) in enumerate(zip(*gen("X"))):
        for j, k in product(range(2), repeat=2):
            R[3 + idx, 4 * j + 2 + k] = A[j][k]
            R[3 + idx, 4 * (k + 2) + j] = u**3 * B[j][k]
    for j, k in product(range(2), repeat=2):
        R[5, 4 * j + 2 + k] = ga[2 * j + k]
        R[5, 4 * (k + 2) + j] = u**3 * be[2 * j + k]
    return R.applyfunc(red)


def rel(case=0):
    if case == 2:
        return ranktwo()

    def red(g):
        return sp.rem(sp.expand(sp.sympify(g).subs(sub).subs(a, u**2)), u**4 + 1, u)

    if not case:
        sub = {x: 0, y: -a * h - 1, w: 0, z: -h}
        H = Matrix([[0, a * h, h], [1, 0, 0], [-a, 0, 0], [0, -a, 1]])
    else:
        sub = {x: 0, y: 1, h: -1}
        H = Matrix([[0, -a, -1], [1, 0, 0], [-a, 0, 0], [0, -1, -a]])
    side = 0 if not case else 2
    R = sp.zeros(6, 16)
    for s, i in enumerate([0, 1, 4]):
        R[s, i] = 1
        for r, j in enumerate([10, 11, 14, 15]):
            R[s, j] = H[r, s]
    v, b, c, d, e = models[side]
    o = (0, 0)
    for i, (A, B) in enumerate(zip([(v, b), (c, o), (d, e)], [(v, d), (b, e), (c, o)])):
        for j, k in product(range(2), repeat=2):
            R[3 + i, 4 * j + 2 + k] = A[j][k]
            R[3 + i, 4 * (k + 2) + j] = u**3 * B[j][k]
    return R.applyfunc(red)


F = K.poly_ring(h)


def elt(g):
    return sum(
        (
            K.convert(v) * K.unit**i * F.gens[0] ** j
            for (i, j), v in sp.Poly(g, u, h).terms()
        ),
        F.zero,
    )


def top(k):
    R = rel(k)
    W = {}

    def put(w, c):
        for n in range(4):
            W[w] = elt(c)
            c = c * (u if w[-1] >= 2 else -u)
            w = w[-1:] + w[:-1]

    for j in range(3):
        m, n = divmod(([0, 1, 4] if k != 2 else [1, 4, 0])[j], 4)
        if j < 2 or k != 2:
            for l, s in product(range(2), range(2)):
                put((m, n, l, s + 2), R[3 + j, 4 * l + s + 2])
        for i, v, l, s in product(range(2), repeat=4):
            w = (i + 2, v + 2, s + 2, l)
            if j == 0:
                W[w] = F.zero
            W[w] += elt(R[j, 4 * (i + 2) + v + 2] * R[j + 3, 4 * (s + 2) + l])
    for i, v, l, s in product(range(2), repeat=4):
        w = (i + 2, v + 2, s + 2, l)
        c = W[w]
        for n in range(3):
            c = c * F.new(K.unit) * (1 if w[-1] >= 2 else -1)
            w = w[-1:] + w[:-1]
            W[w] = c
    return W


def geom(k):
    R = rel(k)
    X = symbols("x0:6")
    qr = Matrix(4, 4, list(Matrix([X]) * R))
    ev = Matrix([list(Matrix([X[:4]]) * Matrix(4, 4, list(row))) for row in R.tolist()])
    for M, n in [(qr, 2), (ev, 3)]:
        mat = ",".join(str(v).replace("**", "^") for v in M)
        code = f"ring rr=(0,u),(x0,x1,x2,x3,x4,x5,h,s),dp;minpoly=u^4+1;matrix M[{M.rows}][4]={mat};ideal J=minor(M,{n}),s*h*(2*h^2+1)-1;"
        count = 6 if n == 2 else 4
        for j in range(count):
            code += f"ideal I{j}=J,x{j}-1;ideal G{j}=std(I{j});G{j}[1];\n"
        r = subprocess.run(
            ["Singular", "-q"],
            input=code + "quit;\n",
            text=True,
            capture_output=True,
            check=True,
        )
        assert [t for t in r.stdout.splitlines() if t and not t.startswith("//")] == [
            "1"
        ] * count


def verify(k):
    geom(k)
    W = top(k)
    A = F.new(K.unit)
    i = A**2
    D = [F.one, -F.one, i, -i]
    b = {q: W.get(q, F.zero) * D[q[2]] * D[q[3]] for q in words}
    assert all(b[j, l, m, n] == b[m, l, j, n] == b[j, n, m, l] for j, l, m, n in words)
    assert all(
        not v or D[j] * D[l] * D[m] * D[n] == -i for (j, l, m, n), v in b.items()
    )
    assert all(
        W.get((n, j, l, m), F.zero)
        == W.get((j, l, m, n), F.zero) * (-A if n < 2 else A)
        for j, l, m, n in words
    )
    R = rel(k)
    for j, l, m, n in words:
        if j // 2 == l // 2 and m // 2 != n // 2:
            assert W.get((j, l, m, n), F.zero) == sum(
                (elt(R[d, j * 4 + l] * R[d + 3, m * 4 + n]) for d in range(3)), F.zero
            )
    C = DM([[b[j, l, m, n] for l, n in pairs] for j, m in pairs], (10, 10), F)
    H = F.gens[0]
    Q = [
        {(0, 0): A**3 * H, (1, 1): A * (H**2 + 1), (2, 3): i},
        {(0, 1): -2 * A**3, (2, 2): F.one, (3, 3): i * H},
    ]
    if k == 1:
        Q = [{(0, 0): F.one, (1, 1): F.one}, {(2, 2): F.one, (3, 3): F.one}]
    if k == 2:
        Q = [{(0, 1): F.one}, {(0, 0): F.one, (1, 1): F.one, (2, 3): A}]
    P = DM([[q.get(v, F.zero) for v in pairs] for q in Q], (2, 10), F)
    assert (P * C).is_zero_matrix and (C * P.transpose()).is_zero_matrix
    gcd = F.zero
    for I in combinations(range(10), 8):
        gcd = gcd.gcd(C.extract(I, I).det())
    assert gcd.monic() == (F.one if k else H**2)
    for val, arg in (
        [(0, K.unit**2), (None, -K.unit**2)]
        if not k
        else [(-1 if k == 1 else 1, K.one)]
    ):
        print(
            val,
            monomial_bound({q: c.evaluate(0, arg) for q, c in b.items()}, val, (2, 2)),
        )


if __name__ == "__main__":
    assert __debug__
    for k in range(3):
        verify(k)
