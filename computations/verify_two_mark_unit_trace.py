"""A rational point on the two nontrivial unipotent factors, reduced at 101."""
import numpy as np
import verify_two_mark_dominance as w


def verify():
    old = w.p
    w.p = p = 101
    try:
        eye = np.eye(2, dtype=int)
        a = np.array([[1, 1], [1, 2]])
        b = np.array([[4, -3], [-2, 3]])
        c = np.array([[3, 1], [7, 8]])
        d = c + eye
        u = np.array([[0, 2], [0, 5]])
        v = np.array([[8, -3], [0, 0]]) * pow(3, -1, p) % p
        r = np.array([[-3, 3], [-7, 7]])
        s = np.array([[5, -2], [5, -2]]) * pow(2, -1, p) % p
        F, Y = (eye - v @ u) % p, (eye - (s @ r).T) % p
        S = np.array([[2, -1], [0, 3]])
        assert all(w.mat(x).det() for x in (a, b, c, d, S))
        assert all(w.mat(x - eye).rank() == 1 for x in (F, Y))
        zeros = (c @ d - d @ c, u @ v, r @ s, F @ a @ b - S, Y @ b @ a - S,
                 u @ a @ b @ v, r @ (b @ a).T @ s)
        assert not any(np.any(x % p) for x in zeros)
        up, vp = r @ w.inv(b @ a).T % p, (b @ a).T @ s % p
        data = [(a, u @ a, (up @ a.T).T),
                (c, v @ c, -w.inv(d) @ up @ a.T @ b.T),
                (b, (-w.inv(a.T) @ vp @ d @ c).T, -w.inv(a) @ v @ c @ d),
                (d, vp @ d, -w.inv(c) @ u @ a @ b)]
        blocks = np.zeros((4, 3, 3, 3), dtype=int)
        for part, (vertex, row, col) in zip(blocks, data):
            part[0, 1:, 1:] = vertex
            part[1:, 0, 1:] = row
            part[1:, 1:, 0] = col.T
        blocks %= p
        kernel = w.ker(w.odd(blocks))
        assert kernel.shape == (32, 8)
        assert w.mat(w.even(blocks, kernel)[:, 1:]).rank() == 7
        print("PASS F101: E=W=I, unipotent F,Y, odd rank 24, quadratic span 7.")
    finally:
        w.p = old


if __name__ == "__main__":
    verify()
