"""Polar derivative test for triple points on the octic, over F_101."""

import numpy as np
from verify_double_site_invertible import blocks
from verify_double_site_singular_section import ar, fm, gradient, mon, mul, p

N = 8


def mm(A, B):
    # Residues in [0,100]. All dot products fit into signed int32.
    assert (
        A.shape[1] < 10000
        and min(A.min(), B.min()) >= 0
        and max(A.max(), B.max()) <= 100
    )
    return np.einsum("ij,kj->ik", A, np.ascontiguousarray(B.T), dtype=np.int32) % p


def prolong(Z):
    # Test the dual restrictions of degree 11 by x0,x4,...,x7.
    k = Z.shape[1]
    x0 = np.array([mon(11)[(0,) + t] for t in mon(10)])
    no = np.array([j for t, j in mon(11).items() if t[0]])
    rr, r = fm(Z.T).rref()
    assert r == k
    piv = (ar(rr) != 0).argmax(axis=1)
    idx = np.setdiff1d(np.arange(len(Z)), piv)
    Y = ar(rr).T[idx]
    kernel = None
    for i, target in zip(range(4, 8), [1126, 84, 8, 0]):
        U = np.zeros((len(mon(11)), k + len(no)), dtype=np.int32)
        U[x0, :k] = Z
        U[no, k:] = np.eye(len(no), dtype=np.int32)
        D = U[[mon(11)[tuple(sorted(t + (i,)))] for t in mon(10)]]
        if kernel is not None:
            D = mm(D, kernel)
        R = (D[idx] - mm(Y, D[piv])) % p
        K, h = fm(R).nullspace()
        print("degree 11: x", i, "remaining", h, flush=True)
        assert h == target
        if h:
            kernel = ar(K)[:, :h] if kernel is None else mm(kernel, ar(K)[:, :h])


def multiples(M, d, n):
    H = M[:, None, :]
    for i in range(1, n + 1):
        T = np.zeros((20, len(mon(i)), len(mon(d + i))), dtype=np.int32)
        for l in range(N):
            rows = [q for q in mon(i) if q[0] == l]
            if not rows:
                continue
            idx = [mon(i - 1)[q[1:]] for q in rows]
            T[:, [mon(i)[q] for q in rows]] = mul(
                H[:, idx].reshape(-1, len(mon(d + i - 1))), d + i - 1, l
            ).reshape(20, len(rows), -1)
        H = T
    return H.reshape(20 * len(mon(n)), -1)


def jacobian(e, n):
    T = np.eye(len(mon(n)), dtype=np.int32)
    c = np.stack([mul(T, n, j) for j in range(N)])
    B = (e.reshape(60, N) @ c.reshape(N, -1)).reshape(3, 20, len(T), -1)
    return B.transpose(1, 2, 0, 3).reshape(20 * len(T), -1) % p


def verify():
    g, e, _, _ = gradient(*blocks(), extended=True)
    g1 = np.zeros((20, len(mon(6))), np.int32)
    for m, i in mon(7).items():
        if not m[0]:
            g1[:, mon(6)[m[1:]]] = m.count(0) * g[:, i] % p
    B0 = jacobian(e, 3)
    B1 = jacobian(e, 4)
    I = np.eye(len(mon(4)), dtype=np.int32)
    C = (e[:, :, 0].T[:, None, :, None] * I[None, :, None, :]).reshape(len(B1), -1)
    X = np.vstack(
        [
            np.hstack(
                (B0, np.zeros((len(B0), B1.shape[1]), np.int32), multiples(g, 7, 3))
            ),
            np.hstack((C, B1, multiples(g1, 6, 4))),
        ]
    ).astype(np.int32)
    assert X.shape == (6420, 7004)
    Z, h = fm(X).nullspace()
    assert h == 1316
    print("degree 10: 1316 dual vectors", flush=True)
    prolong(ar(Z)[-len(mon(10)) :, :h])
    print("PASS: full degree 11 for the polar derivative test.")


if __name__ == "__main__":
    verify()
