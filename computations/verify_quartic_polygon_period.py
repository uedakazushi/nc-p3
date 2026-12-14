"""Polygon support and integral character calculation (SymPy 1.14, no -O)."""

from itertools import product
from collections import Counter


def parts(k):
    def step(w):
        for i in range(4):
            j = (i + 1) % 4
            a, b = w[i], (w[j] - (k if i == 3 else 0)) % 4
            if a == b:
                yield None
            if (a - b) % 2:
                yield (i, b, a)

    left = set(product(range(4), repeat=4))

    def closure(w):
        part = {w}
        L = [w]
        ok = True
        while L:
            z = L.pop()
            for t in step(z):
                if t is None:
                    ok = False
                    continue
                i, a, b = t
                v = list(z)
                v[i] = a
                v[(i + 1) % 4] = (b + (k if i == 3 else 0)) % 4
                v = tuple(v)
                if v not in part:
                    part.add(v)
                    L.append(v)
        return part, ok

    while left:
        p, ok = closure(min(left))
        left -= p
        if ok:
            yield p


assert __debug__
assert not list(parts(1)) and not list(parts(3))
square = list(parts(2))
assert [len(c) for c in square] == [8] * 4
assert [min(c) for c in square] == [
    (0, 1, 2, 0),
    (0, 1, 3, 1),
    (0, 2, 0, 3),
    (0, 3, 1, 3),
]
for c in square:
    assert all(sum(a % 2 for a in w) in (1, 3) for w in c)
    for w in c:
        assert all((w[j] - w[j - 1]) % 4 != (2 if j == 0 else 0) for j in range(4))
# In the first cut every nonzero mixed column needs at least two
# entries on the opposite side, and at least three columns are needed.
for mask in range(1, 16):
    words = set().union(*(c for j, c in enumerate(square) if (mask >> j) & 1))
    columns = Counter(w[2:] for w in words if (w[3] - w[2]) % 4 == 1)
    assert (len(columns) >= 3 and min(columns.values()) >= 2) == (mask == 15)
print("both quarter turns, half turn and all 15 nonempty supports OK")

import sympy as s
from sympy.matrices.normalforms import smith_normal_decomp

W = sorted(set().union(*parts(2)))


def rotate(w):
    return w[1:] + ((w[0] + 2) % 4,)


def base(w):
    return [int(a == i) for a in w for i in range(4)]


G = s.Matrix([base(w) for w in W])

n = len(W)
U = s.eye(n)
T = s.Matrix([list(U[W.index(rotate(w)), :]) for w in W])


def equation():
    Y = W.copy()
    for j in range(4):
        for a in range(4):
            b = (a + 1) % 4
            ids = [k for k, w in enumerate(Y) if w[0] == a and w[1] == b]
            # Cross multiplication of swap ratios.
            rows = [U[k, :] - U[Y.index((b, a) + Y[k][2:]), :] for k in ids]
            assert len(rows) == 2
            yield rows[0] - rows[1]
        if j < 2:
            for parity in range(2):
                ids = [
                    k
                    for k, w in enumerate(Y)
                    if (w[0] + w[1]) % 2 == parity
                    and ((w[1] - w[0]) % 4 != 3 and (w[3] - w[2]) % 4 != 3)
                ]
                # Collapse each mixed pair to its forward orientation.
                J = U[ids, :]
                edges = [(Y[k][:2], Y[k][2:]) for k in ids]
                assert len(set(edges)) == 8
                for col in zip(*edges):
                    assert sorted(Counter(col).values()) == [2] * 4
                # Alternating matchings must cover all four vertices on each side.
                H = (J * G).T.nullspace()
                for sign in [-1, 1]:
                    for idx in [0, 1]:
                        assert (
                            len(
                                {pair[idx] for pair, v in zip(edges, H[0]) if v == sign}
                            )
                            == 4
                        )
                assert len(ids) == 8 and len(H) == 1
                assert set(H[0]) == {-1, 1}
                yield H[0].T * J
        Y[:] = map(rotate, Y)


A = s.Matrix.vstack(*equation())

assert A.shape == (20, 32) and A * G == s.zeros(20, 16)


def smith(M, rank):
    D, L, R = smith_normal_decomp(M, domain=s.ZZ)
    assert L * M * R == D and abs(L.det()) == abs(R.det()) == 1
    assert D.is_diagonal() and all(D[i, i] != 0 for i in range(rank))
    assert sum(bool(x) for x in D) == rank
    return L, [abs(D[i, i]) for i in range(rank)]


L, g = smith(G, 13)
assert g == [1] * 12 + [2]
assert smith(A, 17)[1] == [1] * 17
E = L[13:, :]
S = s.Matrix([list(U[W.index(tuple((x + 1) % 4 for x in w)), :]) for w in W])
# The transformed tensor w'(i) = w(rotate(i+1)) has the same invariant
# monomials. Row membership over ZZ is essential here.
assert S * T == T * S
assert A.col_join(E * (S * T - U)).rank() == 17
print("Smith G: 1^12,2. Smith A: 1^17. Augmented rank 17. PASS")

# A half-turn invariant subtorus, saturated by position-wise scaling.
D = A.col_join(S*S-U)
N = s.Matrix.hstack(*D.nullspace())
assert N.shape == (32, 7) and all(t.is_Integer for t in N)
assert N.row_join(G).rank() == 15
values = N*s.Matrix([2, 5, 3, 7, 13, 17, 11])
F = s.Matrix([[1, 0, 1, 0], [1, 0, -1, 0], [0, 1, 0, 1], [0, 1, 0, -1]])
B = s.kronecker_product(F, F)
M = s.zeros(16)
for (i, j, k, l), v in zip(W, values):
    M[4*i+j, 4*k+l] = s.S(2)**v
Y = B*M*B.T
for X in [Y, s.Matrix(16, 16, lambda i, j: Y[4*(j % 4)+i//4, 4*(i % 4)+j//4])]:
    assert X.rank() == 6
    for g in range(4):
        block = X[[4*i+(i ^ g) for i in range(4)], [4*i+(i ^ g ^ 2) for i in range(4)]]
        assert block.rank() == 1 + g % 2 and all(block)
print("PASS: parallel double colours and full thin rectangles")

# Specialize the same cocharacters to 2^12, then reduce modulo 181.
from verify_external_finite_window import linear_certificate

sample = [pow(2, 12*int(values[W.index(w)]), 181) if w in W else 0
          for w in product(range(4), repeat=4)]
bounds = linear_certificate(dict(prime=181, tensor=sample))
assert bounds['adjacent_ranks'] == [6, 6]
assert bounds['affine_tangent_dimension_upper_bound'] == 65
print("PASS: Schur rank 191 at a half-turn invariant point")
