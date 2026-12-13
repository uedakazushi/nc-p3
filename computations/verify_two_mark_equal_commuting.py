"""Equal spectral surface: paired unipotents and commuting pairs in both orders."""
import numpy as np

import verify_two_mark_flags as f
from verify_two_mark_product_lines import matrix

E, I, p, inv = f.E, f.I, f.p, f.w.inv
assert p == 101


def pencil(Y, W, a, b, c, d, r0, dual=False):
    assert not np.any((Y @ b @ a - E @ a @ b) % p)
    assert not np.any((W @ d @ c - E @ c @ d) % p)
    assert all(f.det(x) for x in [a, b, c, d, r0])
    f.W, f.Y = W, Y
    values = []
    for t in range(1, 18):
        if dual:
            G = (I + (t - 1) * (W - 3 * I) * 51) % p
        else:
            G = np.diag([t, 1])
        r = G @ r0 % p
        assert not np.any((W @ r - r @ Y.T) % p) and f.det(G) == t
        values.append(f.value(a, b, c, d, I, r) * pow(t, 8, p) % p)
    return f.polynomial(f.interpolate(range(1, 18), values))


def verify():
    W = matrix(8, 15, 3)
    a, b = f.commutator_pair(inv(E) @ W % p)
    r0 = f.intertwiner(W, W.T, np.array([[13, 35], [62, 91]]))
    for i, j, lc, root in [(1, 2, 9, 1), (2, 3, 20, 3)]:
        c = a @ (I + j * b) % p
        d = b @ (I + i * c) % p
        g = pencil(W, W, a, b, c, d, r0, True)
        assert g == lc * f.polynomial([0, 1])**12 * f.polynomial([-root, 1])**4
    Y = matrix(8, 15, 6)
    a, b = f.commutator_pair(inv(E) @ Y % p)
    R = f.intertwiner(E, Y.T, np.array([[13, 35], [62, 91]]))
    g = pencil(Y, E, a, b, np.diag([2, 3]), np.diag([4, 5]), R)
    assert g.degree() == 12 and g.LC() == 9
    H = np.array([[1, 3], [4, 2]])
    C = np.array([[3, 4], [2, 5]])
    D = C + 3 * I
    for reverse in [False, True]:
        Y = inv(H) @ E @ H % p if reverse else E
        r0 = inv(H).T if reverse else I
        def inputs(h, j):
            if reverse:
                a = inv(E) @ j % p
                return a, inv(h) @ a % p
            return h, j
        a, b = inputs(H, H + I)
        variants = [(a, b, C, D), (a, b, I, D), (a, b, C, I)]
        for h, j in ([(H, I), (H, H)] if reverse else [(I, H), (H, I)]):
            variants.append((*inputs(h, j), C, D))
        results = [pencil(Y, E, *v, r0) for v in variants]
        g = results[0]
        assert g.degree() == 16 and all(e == 4 for _, e in g.sqf_list()[1])
        assert [int(q.LC()) % p for q in results] == (
            [70, 17, 17, 20, 20] if reverse else [20, 49, 49, 30, 30])
        assert [q.degree() for q in results] == [16, 12, 12, 12, 12]
        print("PASS: reverse =", reverse, g.factor_list())


if __name__ == "__main__":
    saved = f.W, f.Y
    try:
        verify()
    finally:
        f.W, f.Y = saved
