"""The codimension-three strata on the normalized cone. Exact arithmetic."""

from itertools import combinations_with_replacement, product
from functools import lru_cache
import numpy as np
import sympy as s
from flint import nmod_mat
from verify_double_site_invertible import blocks

p = 101
N = 7
axes = [0, 4, 5, 6]
base = [(), (1,), (2,), (3,), (1, 3), (2, 3), (3, 3), (3, 3, 3)]


def fm(X):
    return nmod_mat((X % p).tolist(), p)


def ar(X):
    return np.array(X.tolist(), np.int32)


W = np.array(
    [
        [24, 60, 11, 17, 88, 14, 64],
        [41, 56, 84, 44, 53, 4, 26],
        [67, 36, 69, 76, 38, 46, 89],
        [45, 13, 15, 38, 9, 79, 1],
        [36, 16, 99, 48, 93, 42, 96],
        [72, 79, 77, 12, 91, 91, 3],
        [17, 29, 63, 43, 19, 39, 51],
        [55, 57, 16, 19, 45, 36, 81],
        [44, 60, 89, 100, 80, 47, 71],
        [16, 100, 65, 2, 44, 27, 72],
        [47, 54, 88, 100, 39, 60, 38],
        [79, 79, 18, 97, 27, 6, 31],
        [93, 22, 74, 6, 92, 20, 63],
        [7, 46, 1, 11, 100, 16, 47],
        [29, 5, 15, 44, 52, 97, 45],
        [32, 78, 91, 74, 73, 79, 66],
        [82, 61, 3, 24, 12, 26, 35],
        [19, 53, 46, 41, 51, 50, 79],
        [7, 97, 69, 91, 25, 47, 36],
        [47, 38, 15, 3, 87, 26, 18],
    ],
    dtype=np.int64,
)


def elim(F):
    a = F.applyfunc(s.expand)
    names = sorted(a.free_symbols, key=str)
    v = [[s.Poly(z, *names, domain=s.QQ) for z in row] for row in a.tolist()]
    prev = s.Poly(1, *names, domain=s.QQ)
    for l in range(16):
        choices = [
            (f.total_degree(), len(f.terms()), i, j)
            for i, row in enumerate(v)
            for j, f in enumerate(row)
            if not f.is_zero
        ]
        if not choices:
            return l
        d, n, i, j = min(choices)
        u = v.pop(i)
        h = u.pop(j)
        for r in v:
            c = r.pop(j)
            for k in range(len(r)):
                r[k] = (h * r[k] - u[k] * c).exquo(prev)
        prev = h
    return 16


def branches(F, E, data):
    A, B, C, D, P, R = data
    for h, Y, Z, L, K in [(0, B, D, P, R), (1, A, C, R, P)]:
        fix = dict(zip(L, [0, 1, 0, 0]))
        fix[Y[h, 1 - h]] = fix[Z[h, 1 - h]] = 0
        unknown = [K[0, 0], K[1, 0], K[1, 1]]
        (sol,) = s.solve(list(E.subs(fix)), unknown, dict=True)
        assert E.subs(fix).subs(sol).expand().is_zero_matrix
        assert elim(F.subs(fix).subs(sol)) == 8
    print("PASS: both incidence families have generic rank eight over Q.")


@lru_cache(None)
def mon(n):
    return {
        tuple(sorted(q + r)): i
        for i, (q, r) in enumerate(
            (q, r)
            for q in base
            if len(q) <= n
            for r in combinations_with_replacement(axes, n - len(q))
        )
    }


def rules(T):
    # Verify the eight proposed basis monomials over F_p[x0,x4,x5,x6].
    for d in [2, 3, 4]:
        mons = {m: i for i, m in enumerate(combinations_with_replacement(range(N), d))}
        good = [mons[m] for m in mon(d)]
        bad = sorted(set(mons.values()) - set(good))
        rows = []
        for M in T:
            for q in combinations_with_replacement(range(N), d - 2):
                a = np.zeros(len(mons), np.int32)
                for i, j in product(range(N), repeat=2):
                    a[mons[tuple(sorted(q + (i, j)))]] += M[i, j]
                rows.append(a)
        Y, r = fm(np.stack(rows)[:, bad + good]).rref()
        assert r == len(bad)
        U = ar(Y)[:r]
        assert np.array_equal(U[:, :r], np.eye(r, dtype=int))
        for i in [1, 2, 3]:
            for j, q in enumerate(base):
                if len(q) + 1 != d:
                    continue
                u = tuple(sorted(q + (i,)))
                if u in mon(d):
                    continue
                v = -U[bad.index(mons[u]), r:] % p
                times[i, q] = {m: int(v[k]) for m, k in mon(d).items() if v[k]}
    # Degree 4 Hilbert function is that of a regular sequence.
    # Reduced products by variables generate all higher degrees.


times = {}


def mul(M, n, j):
    R = np.zeros((len(M), len(mon(n + 1))), np.int32)
    for q in base:
        if len(q) > n:
            continue
        v = [r for r in combinations_with_replacement(axes, n - len(q))]
        idx = [mon(n)[tuple(sorted(q + r))] for r in v]
        W = M[:, idx]
        rules = times.get((j, q), {q + (j,): 1})
        for t, w in rules.items():
            dest = [mon(n + 1)[tuple(sorted(t + r))] for r in v]
            R[:, dest] += w * W
    return R % p


def gradient(F, E, data, *, extended=False):
    global W, N, axes
    W = W[:, :7]
    if extended:
        W = np.column_stack(
            (
                W,
                [
                    20,
                    77,
                    60,
                    18,
                    3,
                    61,
                    93,
                    84,
                    41,
                    67,
                    83,
                    4,
                    19,
                    71,
                    69,
                    38,
                    64,
                    41,
                    41,
                    96,
                ],
            )
        )
    N = W.shape[1]
    axes = [0] + list(range(4, N))
    mon.cache_clear()
    times.clear()
    A, B, C, D, P, R = data
    variables = [*A[:3], *B[:3], *C[:3], *D[:3], *P, *R]

    def coeff(X):
        H = [s.hessian(z, variables) for z in X]
        assert all(x.is_Integer for h in H for x in h)
        return np.array([h.tolist() for h in H], dtype=np.int64)

    eq = coeff(E[:3])
    f = coeff(F)
    v = W[:, 0]
    assert fm(W).rank() == N and not np.any((W.T @ eq @ v) % p)
    # Solve for the three R entries other than the upper right, as in the text.
    assert fm((eq @ v)[:, [16, 18, 19]]).rank() == 3
    assert fm((eq @ v)[:, [16, 17, 19]]).rank() == 3
    rules((W.T @ eq @ W * 51) % p)
    I = ar(fm((f @ v @ v * 51).reshape(16, 16)).inv())
    # Left-normalize F at v; Df has 20 ambient directions.
    Df = (I @ (f @ W).reshape(16, -1) % p).reshape(16, 16, 20, N)
    F2 = (W.T @ Df * 51) % p
    assert np.array_equal(F2[:, :, 0, 0], np.eye(16, dtype=int))
    U = (F2[:, :, 0, :] + F2[:, :, :, 0]) % p

    def action(X, n, M):
        R = np.zeros((256, len(mon(n + 1))), np.int32)
        for j in range(1, N):
            R += mul(
                (M[:, :, j] @ X.reshape(16, -1) % p).reshape(256, -1).astype(np.int32),
                n,
                j,
            )
        return R % p

    H = np.eye(16, dtype=np.int32).reshape(256, 1)
    total = H.copy()
    for i in range(1, 7):
        Y = action(H, i - 1, U)
        Z = np.zeros_like(Y)
        if i > 1:
            for j in range(1, N):
                Z += mul(action(previous, i - 2, F2[:, :, :, j]), i - 1, j)
        tr = (Y + 2 * Z).reshape(16, 16, -1).trace(axis1=0, axis2=1)
        w = (tr * pow(4 * i, -1, p)) % p
        previous = H
        H = (-Y - Z) % p
        H[::17] = (H[::17] + w) % p
        total = (mul(total, i - 1, 0) + H) % p
    Z = np.zeros((20, len(mon(7))), np.int32)
    for j in range(N):
        M = Df[:, :, :, j].transpose(2, 1, 0).reshape(20, 256)
        Z += mul((M @ total % p).astype(np.int32), 6, j)
    if extended:
        return Z % p, eq @ W % p, total, (W.T @ eq @ W * 51) % p
    return Z % p, eq @ W % p


def initial(g, e):
    # Degree-three multiples of the ambient derivative rows.
    T = np.eye(len(mon(3)), dtype=np.int32)
    c = np.stack([mul(T, 3, j) for j in range(N)])
    B = (e.reshape(60, N) @ c.reshape(N, -1)).reshape(3, 20, len(T), -1).transpose(
        1, 2, 0, 3
    ).reshape(20 * len(T), -1) % p
    assert B.shape == (1260, 387) and fm(B).rank() == 387
    prev = g[:, None, :]
    for n in [1, 2, 3]:
        R = np.zeros((20, len(mon(n)), len(mon(n + 7))), np.int32)
        for l in range(N):
            idx = [q for q in mon(n) if q[0] == l]
            if not idx:
                continue
            J = [mon(n - 1)[q[1:]] for q in idx]
            R[:, [mon(n)[u] for u in idx]] = mul(
                prev[:, J].reshape(-1, len(mon(n + 6))), n + 6, l
            ).reshape(20, len(J), -1)
        prev = R
    U, k = fm(B.T).nullspace()
    Q = ar(U)[:, :k].T @ R.reshape(len(B), -1) % p
    Z, h = fm(Q).nullspace()
    assert k == 873 and h == 800
    print("PASS: degree ten, projection rank 387, gradient image rank 761.", flush=True)
    return ar(Z)[:, :h]


def reduce_kernel(Z, n):
    # Q=dual of quotient X_n, Z=(dim R_n,k), compute Z' via projection to pair of x0 columns and x0-free.
    k = Z.shape[1]
    x0 = np.array([mon(n + 1)[(0,) + t] for t in mon(n)])
    no = np.array([j for t, j in mon(n + 1).items() if t[0]])
    # simplify: project relations from variables x1,...,6 under x0 projection
    # relation kernel Z^T via echelon pivot rows
    rr, r = fm(Z.T).rref()
    assert r == k
    piv = (ar(rr) != 0).argmax(axis=1)
    idx = np.setdiff1d(np.arange(len(Z)), piv)
    y = ar(rr).T[idx].astype(np.int32)
    # apply projection to multiplication operators rather than full rows
    I = np.eye(len(mon(n)), dtype=np.int32)

    def matmul(A, B):
        assert (
            A.shape[1] < 7000
            and A.min() >= 0
            and A.max() < 101
            and B.min() >= 0
            and B.max() < 101
        )
        return np.einsum("ij,kj->ik", A, np.ascontiguousarray(B.T), dtype=np.int32) % p

    kernel = None
    for i in [4, 5, 6, 1, 2, 3]:
        U = mul(I, n, i)
        D = np.hstack([matmul(U[:, x0], Z), U[:, no]])
        if kernel is not None:
            D = matmul(D, kernel)
        R = (D[idx] - matmul(y, D[piv])) % p
        K, s = fm(R).nullspace()
        K = ar(K)[:, :s]
        kernel = K if kernel is None else matmul(kernel, K)
    Q = np.zeros((len(mon(n + 1)), s), np.int32)
    Q[x0] = matmul(Z, kernel[:k])
    Q[no] = kernel[k:]
    return Q


def verify():
    inputs = blocks()
    branches(*inputs)
    Z = initial(*gradient(*inputs))
    for n, k in enumerate([558, 360, 206, 126, 100, 96], 10):
        Z = reduce_kernel(Z, n)
        assert Z.shape == (len(mon(n + 1)), k)
        assert fm(Z[[i for t, i in mon(n + 1).items() if not t[0]]]).rank() == k
        print("PASS: degree", n + 1, "quotient and x0 rank", k, flush=True)


if __name__ == "__main__":
    verify()
