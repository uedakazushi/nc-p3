"""Check the determinant-normalized discriminants along a line of B matrices."""

import numpy as np
import verify_two_mark_dominance as w
from verify_two_mark_dominance import mat
from verify_two_mark_discriminant import A, C, D, u, p, setup, sample, interp, disc

B0, B1 = np.array([[[501, 382], [35, 850]], [[966, 386], [38, 89]]], dtype=int)
T1, T2 = np.array(
    [
        [
            [0, 481, 510, 684],
            [-481, 0, 516, 122],
            [-510, -516, 0, 168],
            [-684, -122, -168, 0],
        ],
        [
            [0, -154, -227, -700],
            [154, 0, -150, -97],
            [227, 150, 0, -153],
            [700, 97, 153, 0],
        ],
    ],
    dtype=int,
)


def line(U, T):
    assert not np.any(T + T.T)
    pts = []
    vals = []
    for x in range(p):
        B = (B0 + x * B1) % p
        d = int(mat(B).det())
        if not d:
            continue
        J = setup(A, B, C, D, U)
        E = (T @ J.T.flatten() * d).reshape(2, 2) % p
        if not mat(E).det():
            continue
        z = sample(E, A, B, C, D, U)
        if not z[0]:
            continue
        pts.append(x)
        vals.append(disc(z))
        if len(pts) == 217:
            break
    assert len(pts) == 217
    f = interp(pts, vals)
    assert f.degree() == 216
    return f


def verify():
    a = line(u, T1)
    b = line(np.array([[991, 892], [358, 869]]), T2)
    det = interp([0, 1, 2], [mat(B0 + x * B1).det() for x in range(3)])
    assert det.degree() == 2
    assert a.gcd(b) == (det * pow(int(det[2]), -1, p)) ** 6
    print("PASS F1009: two degree-216 polynomials, gcd = monic(det B)^6, det B =", det)


if __name__ == "__main__":
    w.p = p
    verify()
