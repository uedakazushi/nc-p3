"""A specialization of the pure-tensor locus V1=0 in characteristic 101."""

import numpy as np
import verify_two_mark_dominance as w


def verify():
    old = w.p
    w.p = p = 101
    try:
        x, y, z, t = np.array([[2, 5], [9, 8], [6, 14], [21, 13]])
        H, f = np.outer(x, y), np.outer(z, t)
        g, i = np.outer(x, t), np.outer(y, z)
        C, D = np.diag([3, 7]), np.diag([8, 16])
        I = np.eye(2, dtype=int)
        U = (I + i @ w.inv(C @ D) @ g) % p
        V = np.array([[21, 14], [1, 6]])
        A = w.inv(U) @ V % p
        B = w.inv(U) @ (V + 5 * I) % p
        j = -A @ i @ w.inv(D) % p
        k = -w.inv(D) @ H @ B.T % p
        l = -A.T @ f.T @ w.inv(C) % p
        m = -w.inv(C) @ g @ B % p
        assert all(w.mat(a).det() for a in [A, B, C, D])
        assert int(w.mat(C @ D + g @ i).det()) == 21
        assert int(w.mat(A @ B + j @ m).det()) == 85
        data = [(A, g, H.T), (C, j, k), (B, f, i), (D, l, m)]
        blocks = np.zeros((4, 3, 3, 3), dtype=int)
        for part, (a, b, c) in zip(blocks, data):
            part[0, 1:, 1:], part[1:, 0, 1:], part[1:, 1:, 0] = a, b, c.T
        M = w.odd(blocks % p)
        N = w.ker(M)
        assert N.shape == (32, 8)
        coeff = w.even(blocks, N)
        assert np.any(coeff[:, 0])
        assert w.mat(coeff[:, 1:]).rank() == 6
        assert w.mat(coeff).rank() == 6
        print("PASS F101: det R=21, det S=85, odd rank 24, quadratic span 6.")
    finally:
        w.p = old


if __name__ == "__main__":
    verify()
