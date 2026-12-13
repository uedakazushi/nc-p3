"""An open minor in the two-mark base with a third point on a line."""

import numpy as np
from verify_two_mark_dominance import p, inv, mat, odd


def verify():
    assert p == 53
    I = np.eye(2, dtype=int)
    A, B, C, D, R, F, v, up = np.array(
        [
            [[35, 6], [43, 13]],
            [[35, 21], [4, 51]],
            [[2, 0], [0, 3]],
            [[28, 8], [52, 45]],
            [[3, 16], [51, 41]],
            [[1, 0], [28, 9]],
            [[49, 0], [18, 42]],
            [[36, 25], [48, 30]],
        ],
        dtype=int,
    )
    assert not np.any((R - 2 * D - 4 * (C - 2 * I)) % p)
    E = R @ inv(C @ D) % p
    Ep = R @ inv(D @ C) % p
    S = F @ A @ B % p
    Fp = S.T @ inv(A.T @ B.T) % p
    assert all(int(mat(a).det()) == 9 and np.trace(a) % p == 10 for a in (E, F, Ep, Fp))
    assert np.trace(A @ B @ inv(A) @ inv(B)) % p == 4
    u = (I - E) @ inv(v) % p
    vp = inv(up) @ (I - Ep) % p
    assert not np.any((v @ u + F - I) % p) and not np.any((vp @ up + Fp - I) % p)
    V = np.zeros((4, 3, 3, 3), dtype=int)
    for r, (a, b, c) in zip(
        V,
        [
            (A, u @ A, (up @ A.T).T),
            (C, v @ C, -inv(D) @ up @ A.T @ B.T),
            (B, (-inv(A.T) @ vp @ D @ C).T, -inv(A) @ v @ C @ D),
            (D, vp @ D, -inv(C) @ u @ A @ B),
        ],
    ):
        r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0] = a, b, c.T
    assert mat(odd(V % p)).rank() == 28
    print("PASS F53: determinant 9, trace of group commutator 4, odd rank 28.")


if __name__ == "__main__":
    verify()
