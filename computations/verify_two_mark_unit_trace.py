"""A rational point on the two nontrivial unipotent factors, reduced at 101."""
import numpy as np
import verify_two_mark_dominance as w


def rational_special_point():
    from itertools import product
    from sympy import Matrix, Poly, eye, symbols, zeros
    from verify_two_mark_one_line import odd_matrix

    A = Matrix([[1, 1], [1, 2]])
    B = Matrix([[4, -3], [-2, 3]])
    S = Matrix([[2, -1], [0, 3]])
    C = Matrix([[3, 1], [7, 8]])
    D = C + eye(2)
    u = Matrix([[0, 2], [0, 5]])
    v = Matrix([[8, -3], [0, 0]]) / 3
    r = Matrix([[-3, 3], [-7, 7]])
    s = Matrix([[5, -2], [5, -2]]) / 2
    g, j = u*A, v*C
    m, i = -C.inv()*g*B, -A.inv()*j*D
    h, l = B.inv()*r.T, (B*A).T*s*D
    f, k = -C.T*l.T*A.inv(), -D.inv()*r
    assert u*v == r*s == u*A*B*v == r*(B*A).T*s == k*l-m*j == zeros(2)
    odd = odd_matrix(A, B, C, D, C*D, S, g, h, i, j, k, l, f, m)
    basis = Matrix.hstack(*odd.nullspace())
    assert basis.shape == (32, 8)
    xs = symbols("a:h")
    vec = basis*Matrix(xs)
    X, Y, Z, T = [[Matrix(2, 2, vec[j:j+4]) for j in (i, i+4)] for i in range(0, 32, 8)]

    def bracket(left, right):
        return left*right - right*left

    indices = list(product(range(2), repeat=4))
    Q = Matrix([(bracket(X[a], Z[c])[b, d]+bracket(Y[b], T[d])[a, c]).expand()
                for a, b, c, d in indices])
    V1 = Matrix([h[b, a]*f[c, d]-i[b, c]*g[a, d] for a, b, c, d in indices])
    V2 = Matrix([k[a, b]*l[d, c]-j[b, c]*m[a, d] for a, b, c, d in indices])
    assert V1.row_join(V2).rank() == 2
    polynomials = [Poly(value, *xs) for value in Q]
    coeff = Matrix([[poly.coeff_monomial(x*y) for j, x in enumerate(xs) for y in xs[j:]]
                    for poly in polynomials])
    assert coeff.row_join(V1).row_join(V2).rank() == 7
    assert Q.jacobian(xs).subs(dict(zip(xs, range(1, 9)))).rank() == 7
    print("PASS Q: odd rank 24, quadratic span and Jacobian rank 7, both constants inside")


def verify():
    rational_special_point()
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
