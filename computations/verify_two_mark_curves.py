"""Check the candidate lines and conic for a vertical two-mark curve."""

from itertools import combinations

import numpy as np
import verify_two_mark_dominance as w
from verify_two_mark_dominance import inv, mat, ker, odd
from verify_two_mark_discriminant import setup

p = 1009
I = np.eye(2, dtype=int)
A, B, C, D, u = np.array(
    [
        [[803, 761], [224, 401]],
        [[436, 465], [385, 586]],
        [[900, 402], [860, 183]],
        [[440, 412], [712, 198]],
        [[97, 691], [442, 213]],
    ],
    dtype=int,
)


def eigenlines(a):
    lines = [ker(a - r * I).ravel() for r in range(p) if not mat(a - r * I).det()]
    assert len(lines) == 2 and all(len(r) == 2 for r in lines)
    return lines


def test(E, reverse):
    assert mat(E).det()
    v = inv(u) @ (I - E) % p
    Ep = (E @ C @ D % p) @ inv(D @ C) % p
    Fp = ((inv(u) @ E @ u % p) @ A @ B % p).T @ inv(A.T @ B.T) % p
    assert np.trace(Ep - Fp) % p == 0
    if reverse:
        vp = Fp @ np.array([[1, 2], [0, 0]]) + np.array([[1, 2], [0, 0]]) @ (
            Ep - np.trace(Ep) * I
        )
        up = (I - Ep) @ inv(vp) % p
        vp = vp % p
    else:
        W = np.array([[0, 1], [0, 0]])
        up = (Ep @ W + W @ Fp - np.trace(Ep) * W) % p
        vp = inv(up) @ (I - Ep) % p
    assert not np.any((up @ vp + Ep - I) % p) and not np.any((vp @ up + Fp - I) % p)
    V = np.zeros((4, 3, 3, 3), dtype=int)
    V[0, 0, 1:, 1:], V[1, 0, 1:, 1:], V[2, 0, 1:, 1:], V[3, 0, 1:, 1:] = A, C, B, D
    V[0, 1:, 0, 1:] = u @ A % p
    V[1, 1:, 0, 1:] = v @ C % p
    V[3, 1:, 1:, 0] = (-inv(C) @ u @ A @ B).T % p
    V[2, 1:, 1:, 0] = (-inv(A) @ v @ C @ D).T % p
    V[0, 1:, 1:, 0] = up @ A.T % p
    V[1, 1:, 1:, 0] = (-inv(D) @ up @ A.T @ B.T).T % p
    V[2, 1:, 0, 1:] = (-inv(A.T) @ vp @ D @ C).T % p
    V[3, 1:, 0, 1:] = vp @ D % p
    assert mat(odd(V)).det()


def verify():
    J = setup(A, B, C, D, u)
    assert mat(J).det()
    X = ker(J.T.reshape(1, 4)).T.reshape(3, 2, 2)
    H = inv(D) @ X @ C @ D @ inv(C) % p
    G = (inv(B) @ inv(u) @ X % p) @ u @ A @ B @ inv(A) % p
    tr = H.trace(axis1=1, axis2=2) % p
    assert not np.any((tr - G.trace(axis1=1, axis2=2)) % p)

    def get(v):
        return (v @ X.reshape(3, 4)).reshape(2, 2) % p

    forms = []
    for a, N in zip([A, B, C, D], [G, G, H, H]):
        for r in eigenlines(a):
            w0 = N @ r % p
            f = (-r[1] * w0[:, 0] + r[0] * w0[:, 1]) % p
            l = w0[:, 0] * pow(int(r[0]), -1, p) % p
            forms.append((f, l))

    def line(f, g):
        z = ker(np.stack([f, g]))
        assert z.shape == (3, 1)
        test(get(z[:, 0]), False)

    for (f, _), (g, _) in combinations(forms, 2):
        line(f, g)
    for f, l in forms:
        line(f, tr - 2 * l)
        for reverse, h in [(False, l), (True, tr - l)]:
            assert mat(np.stack([f, h])).rank() == 2
            r = next(r for r in ker(f[None]).T if r @ h % p)
            test(get(r * pow(int(r @ h), -1, p) % p), reverse)

    def quad(v):
        return (int(v @ tr) ** 2 - 4 * int(mat(get(v)).det())) % p

    basis = np.eye(3, dtype=int)
    assert (
        mat(
            np.array([[quad(a + b) - quad(a) - quad(b) for a in basis] for b in basis])
        ).rank()
        == 3
    )
    v = np.array([1, 1, 412])
    assert not quad(v)
    for reverse in (False, True):
        test(get(v * 2 * pow(int(v @ tr), -1, p) % p), reverse)
    print(
        "PASS F1009: 28 pair lines, 8 repeated lines, 8+8 affine lines, smooth conic in both charts."
    )


if __name__ == "__main__":
    w.p = p
    verify()
