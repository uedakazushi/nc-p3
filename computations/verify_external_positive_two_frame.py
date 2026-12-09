#!/usr/bin/env python3
"""External positive two-periodic frame certificate, no source coefficients.

Input: prime and 256 tensor residues in lexical order. Optional odd-position
basis change is supplied on the command line. This finite computation does
not prove AS regularity or formal smoothness. The manuscript's deformation
lemma requires a characteristic-zero AS lift on a smooth76-dimensional
rank-six locus; it explains why the fixed-point and Laurent certificates
then prove membership in the four-frame component.
"""

import argparse
import itertools
import json
from pathlib import Path
import sympy as s
from flint import nmod_mat
from sympy.polys.matrices import DomainMatrix

INF = 10000


class L:
    def __init__(self, a=0, prec=INF):
        if isinstance(a, L):
            self.c = a.c.copy()
            self.prec = min(prec, a.prec)
            return
        self.c = {
            int(k): int(v) % p
            for k, v in (a.items() if isinstance(a, dict) else {0: a}.items())
            if v % p and k < prec
        }
        self.prec = prec

    def val(self):
        return min(self.c, default=self.prec)

    def __add__(a, b):
        b = L(b)
        q = min(a.prec, b.prec)
        d = {k: (a.c.get(k, 0) + b.c.get(k, 0)) % p for k in a.c.keys() | b.c.keys()}
        return L(d, q)

    __radd__ = __add__

    def __neg__(a):
        return L({k: -v for k, v in a.c.items()}, a.prec)

    def __sub__(a, b):
        return a + -L(b)

    def __rsub__(a, b):
        return L(b) + -a

    def __mul__(a, b):
        b = L(b)
        q = min(INF, a.prec + b.val(), b.prec + a.val())
        d = {}
        for i, x in a.c.items():
            for j, y in b.c.items():
                if i + j < q:
                    d[i + j] = (d.get(i + j, 0) + x * y) % p
        return L(d, q)

    __rmul__ = __mul__

    def inv(a):
        assert a.c, "division by unknown zero"
        v = a.val()
        q = a.prec - v
        assert q < INF, "only finite-precision inverses here"
        c = a.c[v]
        d = {0: pow(c, -1, p)}
        for n in range(1, q):
            d[n] = (
                -d[0]
                * sum(a.c.get(v + j, 0) * d.get(n - j, 0) for j in range(1, n + 1))
                % p
            )
        return L({k - v: x for k, x in d.items()}, a.prec - 2 * v)

    def __truediv__(a, b):
        b = L(b)
        if b.prec == INF and len(b.c) == 1:
            return a * L({-k: pow(v, -1, p) for k, v in b.c.items()})
        return a * b.inv()

    def __repr__(a):
        return "v" + str(a.val()) + "/O" + str(a.prec)


def trans(A):
    return list(map(list, zip(*A)))


def mul(A, B):
    return [
        [sum((a * b for a, b in zip(row, col)), L()) for col in zip(*B)] for row in A
    ]


def sub(A, rr, cc):
    return [[A[i][j] for j in cc] for i in rr]


def add(A, B):
    return [[a + b for a, b in zip(r, s)] for r, s in zip(A, B)]


def scale(A, c):
    return [[v * c for v in row] for row in A]


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum(
        (
            (-1) ** j * A[0][j] * det([r[:j] + r[j + 1 :] for r in A[1:]])
            for j in range(len(A))
        ),
        L(),
    )


def inv(A):
    n = len(A)
    C = [r.copy() + [L(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for i in range(n):
        k = min((k for k in range(i, n) if C[k][i].c), key=lambda k: C[k][i].val())
        C[i], C[k] = C[k], C[i]
        v = C[i][i]
        C[i] = [x / v for x in C[i]]
        for j in range(n):
            if j != i:
                v = C[j][i]
                C[j] = [a - v * b for a, b in zip(C[j], C[i])]
    return [r[n:] for r in C]


def odd_coordinate_lengths(exact_tensor, diagonal, residues):
    """Exact local lengths; stabilization uses local Nakayama."""
    words = list(itertools.product(range(4), repeat=4))
    values = [
        s.sympify(v) * diagonal[q[1]] * diagonal[q[3]]
        for q, v in zip(words, exact_tensor)
    ]
    values = [s.QQ_I.to_sympy(s.QQ_I.from_sympy(v)) for v in values]
    # Highest tensors are projective: normalize at the first nonzero entry.
    pivot = next(j for j, v in enumerate(values) if v)
    multiplier = s.cancel(s.Integer(residues["tensor"][pivot]) / values[pivot])
    assert multiplier != 0
    values = [s.expand(multiplier * v) for v in values]
    red = [s.cancel(v.subs(s.I, residues["i_residue"])) for v in values]
    assert [int(s.numer(v)) * pow(int(s.denom(v)), -1, p) % p for v in red] == residues[
        "tensor"
    ]
    matrix = s.Matrix(16, 16, values)
    gamma = s.Matrix(16, 16, [matrix[4 * c + b, 4 * a + d] for a, b, c, d in words])
    volume = s.Matrix(16, 16, [s.LeviCivita(*q) for q in words])
    assert (
        matrix == matrix.T and matrix - gamma == (matrix[1, 11] - gamma[1, 11]) * volume
    )
    reduced, pivots = DomainMatrix.from_Matrix(matrix.T).convert_to(s.QQ_I).rref()
    assert len(pivots) == 6
    relations = reduced.to_Matrix()[:6, :]
    z = s.symbols("z:6")
    lengths = []
    for point in range(4):
        a, b = list(z[:3]), list(z[3:])
        a.insert(point, 1)
        b.insert(point, 1)
        fs = [
            s.Poly(
                sum(
                    relations[k, 4 * i + j] * a[i] * b[j]
                    for i, j in itertools.product(range(4), repeat=2)
                ),
                *z
            )
            for k in range(6)
        ]
        assert all(f.TC() == 0 for f in fs)
        dimensions = []
        for cutoff in (3, 4):
            monomials = [
                tuple(cc.count(j) for j in range(6))
                for degree in range(cutoff)
                for cc in itertools.combinations_with_replacement(range(6), degree)
            ]
            index = {m: j for j, m in enumerate(monomials)}
            rows = []
            for f in fs:
                for monomial in monomials:
                    row = [0] * len(monomials)
                    for exp, coefficient in f.terms():
                        term = tuple(a + b for a, b in zip(monomial, exp))
                        if term in index:
                            row[index[term]] = coefficient
                    if any(row):
                        rows.append(row)
            rank = len(
                DomainMatrix.from_Matrix(s.Matrix(rows)).convert_to(s.QQ_I).rref()[1]
            )
            dimensions.append(len(monomials) - rank)
        assert dimensions == [3, 3]
        lengths.append(3)
    return lengths


def verify(data, order=16, odd_diagonal=(1, 1, 1, 1), exact_data=None, i_residue=22):
    global p
    p = data["prime"]
    assert s.isprime(p) and p > 7
    assert order >= 16
    w = data["tensor"]
    assert len(w) == 256 and all(isinstance(v, int) for v in w)
    W = list(itertools.product(range(4), repeat=4))
    ix = {q: j for j, q in enumerate(W)}
    mat = lambda r, c, v: nmod_mat(r, c, [int(a) % p for a in v], p)

    def select(A, rr, cc):
        return nmod_mat([[int(A[i, j]) for j in cc] for i in rr], p)

    pairs = list(itertools.combinations_with_replacement(range(4), 2))
    anti = list(itertools.combinations(range(4), 2))
    cols = []
    for a, b in pairs:
        v = [0] * 16
        v[4 * a + b] = v[4 * b + a] = 1
        cols.append(v)
    for a, b in anti:
        v = [0] * 16
        v[4 * a + b] = 1
        v[4 * b + a] = -1
        cols.append(v)
    P = nmod_mat(cols, p).transpose()
    Pi = P.inv()
    # Aligned positive two-periodic tensor: bisymmetric part plus volume.
    basis = []
    for ac, bd in itertools.product(pairs, repeat=2):
        basis.append(
            [
                int(tuple(sorted((a, c))) == ac and tuple(sorted((b, d))) == bd)
                for a, b, c, d in W
            ]
        )
    basis.append([int(s.LeviCivita(*q)) for q in W])
    B = nmod_mat(basis, p).transpose()
    fullpairs = list(itertools.combinations_with_replacement(range(16), 2))
    full = []
    for a, b in fullpairs:
        v = [0] * 256
        v[16 * a + b] = v[16 * b + a] = 1
        full.append(v)
    BB = nmod_mat(full, p).transpose()

    D = odd_diagonal
    assert len(D) == 4 and all(v % p for v in D)
    w = [v * D[q[1]] * D[q[3]] for q, v in zip(W, w)]
    M = mat(16, 16, w)
    N = mat(16, 16, [w[ix[(c, b, a, d)]] for a, b, c, d in W])
    assert M == M.transpose() and N == N.transpose()
    assert M.rank() == N.rank() == 6
    eps = mat(16, 16, [int(s.LeviCivita(*q)) for q in W])
    h = M[1, 11] - N[1, 11]
    assert h and M - N == eps * h
    x = s.symbols("x:4")
    charts = []
    MM = M * select(P, range(16), range(10))
    rr, rank = MM.transpose().rref()
    assert rank == 3

    # Independent equations from the full diagonal evaluations.

    allq = [
        sum(
            int(M[j, 4 * a + b]) * x[a] * x[b]
            for a, b in itertools.product(range(4), repeat=2)
        )
        for j in range(16)
    ]
    coeff = nmod_mat(
        [
            [int(s.Poly(f, *x).coeff_monomial(x[a] * x[b])) % p for a, b in pairs]
            for f in allq
        ],
        p,
    )
    rr, r = coeff.rref()
    assert r == 3
    qs = [
        sum(int(rr[j, k]) * x[a] * x[b] for k, (a, b) in enumerate(pairs))
        for j in range(3)
    ]
    for j in range(4):
        subs = {x[k]: 0 for k in range(j)}
        subs[x[j]] = 1
        var = x[j + 1 :]
        fs = [f.subs(subs) for f in qs]
        if var:
            G = s.groebner(fs, *var, modulus=p)
            assert list(G) == [1] or G.is_zero_dimensional
            # All 3x3 minors in homogeneous Jacobian.
            Jac = s.Matrix(qs).jacobian(x)
            mins = [
                Jac[:, cols].det().subs(subs)
                for cols in itertools.combinations(range(4), 3)
            ]
            J = s.groebner(fs + mins, *var, modulus=p)
            assert list(J) == [1]
            charts.append([s.Poly(f, *var).total_degree() for f in G])
        else:
            assert (
                any(int(f) % p for f in fs)
                or nmod_mat(
                    [
                        [int(v.subs(subs)) % p for v in row]
                        for row in s.Matrix(qs).jacobian(x).tolist()
                    ],
                    p,
                ).rank()
                == 3
            )
    assert all(
        int(f.subs({x[k]: int(k == j) for k in range(4)})) % p == 0
        for f in qs
        for j in range(4)
    )
    t = s.symbols("t")
    G = s.groebner(
        [f.subs(x[0], 1) for f in qs] + [t * x[1] * x[2] * x[3] - 1],
        t,
        *x[1:],
        modulus=p
    )
    assert list(G) != [1]
    rr, n = M.transpose().rref()
    R = [s.Matrix(4, 4, [int(rr[j, k]) for k in range(16)]) for j in range(6)]
    xx = s.Matrix(x)
    Jac = s.Matrix.vstack(*[s.Matrix.hstack((r * xx).T, xx.T * r) for r in R])
    mins = [
        s.Poly(Jac[:, cc].det(method="domain-ge"), *x, modulus=p).as_expr()
        for cc in itertools.combinations(range(8), 6)
    ]
    for j in range(4):
        subs = {x[k]: 0 for k in range(j)}
        subs[x[j]] = 1
        var = x[j + 1 :]
        fs = [f.subs(subs) for f in qs + mins]
        if var:
            bad = list(s.groebner(fs, *var, modulus=p))
            assert bad == ([1] if exact_data is None else list(var))
        else:
            assert any(int(f) % p for f in fs) == (exact_data is None)
    odd_lengths = []
    if exact_data is not None:
        assert i_residue * i_residue % p == p - 1
        odd_lengths = odd_coordinate_lengths(
            exact_data["tensor"],
            odd_diagonal,
            {"tensor": [int(v) % p for v in w], "i_residue": i_residue},
        )
    # The whole positive two-periodic tangent, and its aligned subspace.
    tangent = []
    for cut, rev in [(M, False), (N, True)]:
        K, n = cut.nullspace()
        assert n == 10
        for j, k in itertools.product(range(n), repeat=2):
            tangent.append(
                [
                    int(
                        K[4 * (c if rev else a) + b, j]
                        * K[4 * (a if rev else c) + d, k]
                    )
                    for a, b, c, d in W
                ]
            )
    Tfull = nmod_mat(tangent, p)
    assert 136 - (Tfull * BB).rank() == 40
    assert 101 - (Tfull * B).rank() == 25

    def gamma(A):
        return mat(16, 16, [A[4 * c + b, 4 * a + d] for a, b, c, d in W])

    pivots = []
    for A in [M, N]:
        chosen = next(
            list(cc)
            for cc in itertools.combinations(range(16), 6)
            if select(A, cc, cc).det()
        )
        pivots.append(chosen)
    zero = lambda r, c: nmod_mat(r, c, [0] * (r * c), p)

    def schur_coeff(series, chosen, n):
        rest = [i for i in range(16) if i not in chosen]
        As = [select(X, chosen, chosen) for X in series]
        Bs = [select(X, rest, chosen) for X in series]
        Cs = [select(X, chosen, rest) for X in series]
        Ds = [select(X, rest, rest) for X in series]
        inv = [As[0].inv()]
        for k in range(1, n + 1):
            z = zero(6, 6)
            for j in range(1, k + 1):
                z += As[j] * inv[k - j]
            inv.append(-inv[0] * z)
        out = Ds[n]
        for a in range(n + 1):
            for b in range(n - a + 1):
                out -= Bs[a] * inv[b] * Cs[n - a - b]
        return out

    basisM = [mat(16, 16, v) for v in basis]
    columns = []
    for d in basisM:
        columns.append(
            [
                int(a)
                for base, e, chosen in [(M, d, pivots[0]), (N, gamma(d), pivots[1])]
                for a in schur_coeff([base, e], chosen, 1).entries()
            ]
        )
    T = nmod_mat(columns, p).transpose()
    assert T.rank() == 76
    # Fix all free coordinates to chosen first derivatives.
    rr, r = T.rref()
    pv = []
    for i in range(r):
        pv.append(next(j for j in range(101) if rr[i, j]))
    free = [j for j in range(101) if j not in pv]
    assert len(free) == 25
    K, n = T.nullspace()
    F = Pi * M * Pi.transpose()
    S = select(F, range(10), range(10))
    KS, ns = S.nullspace()
    KS = select(KS, range(10), range(ns))
    # Add deterministic generic tangent vector to avoid unrelated closed conditions.
    v = [sum((k + 1) * int(K[a, k]) for k in range(n)) % p for a in range(101)]
    d = mat(16, 16, list((B * nmod_mat([[a] for a in v], p)).entries()))
    assert (
        KS.transpose() * select(Pi * d * Pi.transpose(), range(10), range(10)) * KS
    ).rank() == 1
    series = [M, d]
    A = select(T, range(200), pv)
    # independent rows chosen by transpose rref
    rr, r = A.transpose().rref()
    rows = [next(j for j in range(200) if rr[i, j]) for i in range(r)]
    Ai = select(A, rows, range(76)).inv()
    for n in range(2, order + 1):
        cur = series + [zero(16, 16)]
        rhs = [-int(a) % p for a in schur_coeff(cur, pivots[0], n).entries()] + [
            -int(a) % p
            for a in schur_coeff([gamma(x) for x in cur], pivots[1], n).entries()
        ]
        v = Ai * nmod_mat([[rhs[j]] for j in rows], p)
        assert A * v == nmod_mat([[a] for a in rhs], p), n
        z = [0] * 101
        for j, a in enumerate(pv):
            z[a] = int(v[j, 0])
        series.append(mat(16, 16, list((B * nmod_mat([[a] for a in z], p)).entries())))

    tensor_series = [[int(a) for a in X.entries()] for X in series]
    N = order + 1
    pairs = list(itertools.combinations(range(4), 2))
    sym = list(itertools.combinations_with_replacement(range(4), 2))
    M = [
        [
            L({k: row[16 * i + j] for k, row in enumerate(tensor_series)}, N)
            for j in range(16)
        ]
        for i in range(16)
    ]
    # Basis transformation inverse explicitly: symmetric and antisymmetric averages.
    Pi = []
    for a, b in sym:
        Pi.append(
            [
                L((1 if a == b else pow(2, -1, p)) * int((c, d) in [(a, b), (b, a)]))
                for c, d in itertools.product(range(4), repeat=2)
            ]
        )
    for a, b in pairs:
        Pi.append(
            [
                L(pow(2, -1, p) * (int((c, d) == (a, b)) - int((c, d) == (b, a))))
                for c, d in itertools.product(range(4), repeat=2)
            ]
        )
    F = mul(mul(Pi, M), trans(Pi))
    S = sub(F, range(10), range(10))
    chosen = min(
        (j for j in itertools.combinations(range(10), 3) if det(sub(S, j, j)).c),
        key=lambda j: det(sub(S, j, j)).val(),
    )
    print("SS chosen", chosen, "det", det(sub(S, chosen, chosen)), flush=True)
    # X in original coordinates uses the symmetrized columns of M.
    C = mul(M, trans(sub(Pi, chosen, range(16))))
    X = mul(mul(C, inv(sub(S, chosen, chosen))), trans(C))
    Gamma = lambda A: [
        [A[4 * c + b][4 * a + d] for c, d in itertools.product(range(4), repeat=2)]
        for a, b in itertools.product(range(4), repeat=2)
    ]
    H = add(M, scale(Gamma(M), -1))
    G = add(scale(add(M, scale(X, -1)), 2), scale(H, -1))
    G6 = [[G[4 * a + b][4 * c + d] for c, d in pairs] for a, b in pairs]
    Qcols = []
    for a in range(4):
        eq = []
        for j, pair in enumerate(pairs):
            if a not in pair:
                continue
            col = [row[j] for row in G6]
            for triple in itertools.combinations(range(4), 3):
                row = [L() for _ in range(4)]
                for k, b in enumerate(triple):
                    row[b] = (-1) ** k * col[
                        pairs.index(tuple(c for c in triple if c != b))
                    ]
                eq.append(row)
        choices = []
        for rows in itertools.combinations(range(len(eq)), 3):
            E = [eq[k] for k in rows]
            v = [(-1) ** i * det([r[:i] + r[i + 1 :] for r in E]) for i in range(4)]
            if any(x.c for x in v):
                choices.append((min(x.val() for x in v), v))
        v = min(choices, key=lambda v: v[0])[1]
        j = min((i for i in range(4) if v[i].c), key=lambda i: v[i].val())
        v = [x / v[j] for x in v]
        Qcols.append(v)
    QQ = trans(Qcols)
    ts = [L(1)] + [QQ[j][0] / QQ[0][j] for j in range(1, 4)]
    Q = [[v * ts[j] for j, v in enumerate(row)] for row in QQ]
    assert all(not (Q[i][j] - Q[j][i]).c for i in range(4) for j in range(4))
    print("q determinant", det(Q), flush=True)
    Q2 = [[Q[a][c] * Q[b][d] - Q[a][d] * Q[b][c] for c, d in pairs] for a, b in pairs]
    i, j = min(
        ((i, j) for i, j in itertools.product(range(6), repeat=2) if Q2[i][j].c),
        key=lambda ij: Q2[ij[0]][ij[1]].val(),
    )
    cc = G6[i][j] / Q2[i][j]
    assert all(not (G6[a][b] - cc * Q2[a][b]).c for a in range(6) for b in range(6))
    q = [v for row in Q for v in row]
    Y = add(X, [[cc / 2 * a * b for b in q] for a in q])
    assert all(not v.c for row in add(Y, scale(Gamma(Y), -1)) for v in row)
    print("Y precision", min(v.prec for row in Y for v in row), flush=True)

    # A nonzero 4x4 minor supplies a basis of the rank-four image; choose columns
    # by the evaluations at a0 to avoid scanning all 16x16 minors.
    def bmat(cols, a):
        return [
            [sum((a[i] * Y[4 * i + j][k] for i in range(4)), L()) for j in range(4)]
            for k in cols
        ]

    a0 = [1, 1, 1, 1]
    chosen = None
    for cols in itertools.combinations(range(16), 4):
        if det(bmat(cols, a0)).c:
            chosen = cols
            break
    assert chosen is not None, "no regular evaluation"
    B0 = bmat(chosen, a0)
    B1 = bmat(chosen, [2, 3, 5, 7])
    print("Y columns", chosen, "B0det", det(B0), flush=True)
    C = mul(inv(B0), B1)
    # For a 4x4 matrix the discriminant equals the determinant of the trace
    # Hankel matrix of 1,C,C^2,C^3.
    I = [[L(int(i == j)) for j in range(4)] for i in range(4)]
    tr = []
    D = I
    for j in range(7):
        tr.append(sum((D[i][i] for i in range(4)), L()))
        D = mul(D, C)
    Disc = det([[tr[i + j] for j in range(4)] for i in range(4)])
    print("simple spectrum discriminant", Disc, flush=True)
    assert Disc.c
    print("PASS finite Laurent leading terms for frame openness", flush=True)

    return {
        "status": "PASS",
        "prime": p,
        "positive_two_tangent": 40,
        "aligned_tangent": 25,
        "fixed_points": 8,
        "simple_in_full_point_correspondence": exact_data is None,
        "exact_odd_coordinate_lengths": odd_lengths,
        "fixed_chart_groebner_degrees": charts,
        "jet_order": order,
        "frame_discriminant_valuation": Disc.val(),
        "scope": "Finite modular certificate; all-degree AS and characteristic-zero formal-lifting hypotheses are separate.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--order", type=int, default=16)
    parser.add_argument("--odd-diagonal", nargs=4, type=int, default=(1, 1, 1, 1))
    parser.add_argument(
        "--exact-input",
        help="Exact Q(i) tensor for four length-three coordinate points; other fixed points must be simple.",
    )
    parser.add_argument("--i-residue", type=int, default=22)
    args = parser.parse_args()
    print(
        json.dumps(
            verify(
                json.loads(Path(args.input).read_text()),
                args.order,
                args.odd_diagonal,
                (
                    json.loads(Path(args.exact_input).read_text())
                    if args.exact_input
                    else None
                ),
                args.i_residue,
            ),
            indent=2,
        )
    )
