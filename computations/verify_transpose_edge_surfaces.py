"""Schubert surface certificates for transpose-invariant edges.

Run with python-flint and assertions enabled.  The four planes sa, sb, ta, tb
vary a line (a) or a hyperplane (b) in the symmetric (s) or alternating (t)
relations.  The last test is a product of two lines.  All checks are over
F_65537, including the interpolation and the inverse multiplicative FFT.
"""

from itertools import combinations, product
from random import Random
from flint import nmod_mat, nmod_poly
import verify_balanced_edge_pencil as jet

P = 65537
jet.P = P
n = 135
four = range(4)


def sample(r, s):
    x = [[r.randrange(P) for i in four] for j in four]
    return [[(x[i][j] + s * x[j][i]) % P for j in four] for i in four]


def rand(r, a, b):
    return nmod_mat(a, b, [r.randrange(P) for _ in range(a * b)], P)


def quotient():
    J = jet.jet_matrix([jet.block_zero()] * 6)
    K, h = J.transpose().nullspace()
    assert h == 140
    return nmod_mat(K.transpose().tolist()[:h], P)


def surface(mode, r, Q):
    # ordered edge: vertices of a varying line or kernels of covectors
    if mode in ["sa", "ta"]:
        rows = [1] * (3 if mode == "sa" else 4) + [-1] * (2 if mode == "sa" else 1)
        rows += [1 if mode == "sa" else -1] * 3
        bases = [list(range(5)) + [5 + j] for j in range(3)]
    elif mode in ["sb", "tb"]:
        rows = [1] * 5 + [-1] * 2 if mode == "sb" else [-1] * 3 + [1] * 4
        bases = [[i for i in range(7) if i != j] for j in range(3)]
    elif mode == "mixed":
        rows = [1, 1, -1, -1, 1, 1, 1, -1]
        bases = [
            [i for i in range(8) if i not in (a, 2 + b)]
            for a, b in product(range(2), repeat=2)
        ]
    H = [sample(r, s) for s in rows]
    assert nmod_mat([[x for row in a for x in row] for a in H], P).rank() == len(rows)
    data = []
    labels = {}
    for z, base in enumerate(bases):
        J = jet.jet_matrix([H[i] for i in base])
        print(mode, z, J.rank(), flush=True)
        columns = []
        for minor in combinations(base, 4):
            if mode in ["sa", "ta"]:
                tag = minor if minor[-1] < 5 else minor[:-1]
                if minor[-1] < 5:
                    tag = (z,) + tag
                sign = 1
            else:
                missing = sorted(set(range(len(rows))) - set(base))
                tag = tuple(sorted(minor + tuple(missing)))
                sign = (-1) ** sum(i < j for i in minor for j in missing)
            if tag not in labels:
                labels[tag] = len(labels)
            columns.append((labels[tag], sign))
        data.append((Q * nmod_mat([row[:240] for row in J.tolist()], P), columns))

    def compress():
        A = rand(r, n, 140)
        coeff = [[r.randrange(P) for _ in range(n)] for _ in range(16 * len(labels))]
        return [
            A
            * J
            * nmod_mat(
                [
                    [sign * x for x in coeff[16 * i + h]]
                    for h in range(16)
                    for i, sign in cols
                ],
                P,
            )
            for J, cols in data
        ]

    # Each tag is a global section in the exterior fourth power,
    # tensored with O(1) or O(1,1). Its sixteen multiples keep the
    # jet_matrix ordering (four copies, four linear multipliers).
    return compress


def detpoly(mats):
    A, B, C = mats[:3]
    D = mats[3] if len(mats) == 4 else None
    # Interpolate det(A+tB+u(C+tD)) from its coefficient vectors in u.
    ts = []
    rows = []
    for t in range(n + 30):
        M = A + t * B
        d = int(M.det())
        if not d:
            continue
        N = C if D is None else C + t * D
        c = M.solve(-N).charpoly()
        rows.append([(int(c[n - i]) * d) % P for i in range(n + 1)])
        ts.append(t)
        if len(ts) > n:
            break
    assert len(ts) == n + 1
    return nmod_mat([[pow(t, i, P) for i in range(n + 1)] for t in ts], P).solve(
        nmod_mat(rows, P)
    )


def boundary(M, mix):
    L = M.tolist()
    return nmod_poly([int(L[n if mix else n - i][i]) for i in range(n + 1)], P)


def evaluate(M, N):
    z = pow(3, (P - 1) // N, P)
    assert pow(z, N // 2, P) == P - 1
    tmp = []
    a = 1
    for i in range(N):
        v = 1
        for j in range(n + 1):
            tmp.append(v)
            v = v * a % P
        a = a * z % P
    E = nmod_mat(N, n + 1, tmp, P)
    return E * M


def inverse(arr):
    N = len(arr)
    z = pow(3, -((P - 1) // N), P)
    j = 0
    for i in range(1, N):
        k = N >> 1
        while j & k:
            j ^= k
            k >>= 1
        j ^= k
        if i < j:
            arr[i], arr[j] = arr[j], arr[i]
    h = 1
    while h < N:
        step = pow(z, N // (2 * h), P)
        for i in range(0, N, 2 * h):
            w = 1
            for j in range(i, i + h):
                x, y = arr[j], arr[j + h] * w
                arr[j], arr[j + h] = (x + y) % P, (x - y) % P
                w = w * step % P
        h *= 2
    return nmod_poly(arr, P) * pow(N, -1, P)


def resultant(a, b, mix):
    N = 65536 if mix else 32768
    A = evaluate(a, N)
    B = evaluate(b, N)
    # Evaluate homogeneous resultants in u. Retain roots at infinity
    # when a leading coefficient vanishes.
    arr = []
    for i in range(N):
        F = nmod_poly([int(A[i, j]) for j in range(n + 1)], P)
        G = nmod_poly([int(B[i, j]) for j in range(n + 1)], P)
        if F.degree() < n and G.degree() < n:
            arr.append(0)
            continue
        if F.degree() < n:
            factor = pow(-int(G[n]), n - F.degree(), P)
        else:
            factor = pow(int(F[n]), n - G.degree(), P)
        arr.append(factor * int(F.resultant(G)) % P)
    H = inverse(arr)
    print("degree", H.degree(), flush=True)
    assert H.degree() <= (2 if mix else 1) * n * n
    return H


def check(mode):
    r = Random(2074)
    comp = surface(mode, r, quotient())
    mix = mode == "mixed"
    a, b, c = [detpoly(comp()) for _ in range(3)]
    f, g = boundary(a, mix), boundary(b, mix)
    assert f.degree() == n and f.gcd(g).degree() == 0
    print("boundary gcd degree", f.gcd(g).degree(), flush=True)
    h = resultant(a, b, mix).gcd(resultant(a, c, mix))
    print("gcd", mode, h.degree(), flush=True)
    assert h.degree() == 0


if __name__ == "__main__":
    assert __debug__
    rng = Random(2074)
    for i in [3, 5]:
        edge = [sample(rng, s) for s in [1] * i + [-1] * (6 - i)]
        assert nmod_mat([[x for row in a for x in row] for a in edge], P).rank() == 6
        rank = jet.jet_matrix(edge).rank()
        print("symmetric dimension", i, "rank", rank, flush=True)
        assert rank >= 219
    for mode in ["sa", "sb", "ta", "tb", "mixed"]:
        check(mode)
    print("PASS: five surfaces and two isolated witnesses")
