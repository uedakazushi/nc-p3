"""Eight-variable slice: the degree-eight part of the ideal of the sextic entries."""

from itertools import product, combinations_with_replacement
import numpy as np
import sympy as s
import verify_double_site_singular_section as polar
from verify_double_site_singular_section import fm, ar, mon, mul, p
from verify_double_site_invertible import blocks, bracket


def symmetric(inputs):
    F, E, (A, B, C, D, P, R) = inputs
    J = s.Matrix([[0, 1], [-1, 0]])
    L = s.diag(1, -1)
    Z = s.Matrix([[2, 3], [1, -2]])
    t = s.Symbol("t")
    varying = Z + t * s.Matrix([[1, 2], [5, -1]])
    Y = bracket(L, L * J) + bracket(varying, Z)
    for row in [
        (varying, Z, L, L * J, -Y * J / 2, J),
        (L, L * J, varying, Z, J, -J * Y / 2),
    ]:
        sub = dict(
            zip(
                [*A[:3], *C[:3], *B[:3], *D[:3], *P, *R],
                [*(a for M in row[:4] for a in M[:3]), *row[4], *row[5]],
            )
        )
        assert E.subs(sub).expand().is_zero_matrix
        U = F.subs(sub)
        assert U.subs(t, 0).rank() == 8
        assert (
            U.to_DM().det().as_expr() - 16 * t**8 * (931 * t**2 - 1844 * t - 1252) ** 4
        ).expand() == 0
    print("PASS: two symmetric transverse tests over Q.")


def incidence(W, i, t):
    a, b, c = W[i * 3 : i * 3 + 3]
    d, e, f = W[i * 3 + 6 : i * 3 + 9]
    if t == -1:
        return [a - d, b - e, c - f, W[13 + 4 * i] - W[14 + 4 * i]]
    u, v, y, z = W[16 - 4 * i : 20 - 4 * i]
    if i:
        b, c = c, b
        e, f = f, e
    return [u + t * v, y + t * z, b * t * t + 2 * a * t - c, e * t * t + 2 * d * t - f]


def evaluation(W, E, i, t):
    Z, k = fm(np.array(incidence(W, i, t))).nullspace()
    assert k == 4
    P = ar(Z)[:, :4]
    U = P.T @ E @ P % p

    # Three quadrics in four variables. Dual of degree four.
    def idx(m):
        return {x: i for i, x in enumerate(combinations_with_replacement(range(4), m))}

    m2, m3, m4 = map(idx, (2, 3, 4))
    X = np.zeros((30, 35), np.int32)
    for pair, j in m2.items():
        for a, b in product(range(4), repeat=2):
            X[j * 3 : j * 3 + 3, m4[tuple(sorted(pair + (a, b)))]] += U[:, a, b]
    Z, k = fm(X).nullspace()
    assert k == 8
    Q = ar(Z)[:, :k]
    Y = np.stack([Q[[m4[tuple(sorted(tr + (a,)))] for tr in m3]] for a in range(4)])
    L = (P @ Y.reshape(4, -1) % p).reshape(8, 20, 8)
    for l in range(8):
        RR, k = fm(L[l].T).rref()
        if k == 8:
            break
    assert k == 8
    rr = (ar(RR)[:k] != 0).argmax(axis=1)
    I = ar(fm(L[l][rr]).inv())
    M = I @ L[:, rr] % p
    assert all(
        not np.any((M[a] @ M[b] - M[b] @ M[a]) % p)
        for a, b in combinations_with_replacement(range(8), 2)
    )
    r = np.array([98, 50, 23, 54, 77, 13, 30, 30], np.int64)
    if t == -1:
        u, v, y, z = W[16 - 4 * i : 20 - 4 * i]
        r = r @ ((v - y) @ M.reshape(8, 64) % p).reshape(8, 8) % p
    A = {(): r}
    for n in range(1, 9):
        T = mon(n)
        B = np.stack([A[q[1:]] for q in T])
        g = np.array([q[0] for q in T])
        D = np.einsum("ij,ijk->ik", B, M[g]) % p
        A = dict(zip(T, D))
    return D


def verify():
    inputs = blocks()
    symmetric(inputs)
    _, _, H, E = polar.gradient(*inputs, extended=True)
    tests = []
    for i in (0, 1):
        h = [evaluation(polar.W, E, i, t) for t in range(-1, 50)]
        assert fm(np.hstack(h[1:])).rank() == 320
        assert fm(h[0]).rank() == 5
        tests.extend(h)
    Q = np.hstack(tests)
    assert Q.shape == (2241, 816) and fm(Q).rank() == 650
    print("PASS: 320+320+5+5 independent evaluations mod 101.", flush=True)
    Y = np.vstack([mul(H, 6, i) for i in range(8)])
    J, r = fm(Y).rref()
    assert r == 852
    Y = ar(J)[:r]
    M = np.vstack([mul(Y, 7, i) for i in range(8)])
    assert fm(M).rank() == 1591
    assert not np.any((M.astype(np.int64) @ Q[:, :8]) % p)
    print("PASS: 852 and 1591 independent multiples mod 101.")


if __name__ == "__main__":
    verify()
