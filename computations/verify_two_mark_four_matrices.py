"""Intersect the two sets of pole conditions for fixed A,B,C,D."""

from verify_two_mark_curves import A, B, C, D, p, eigenlines
import numpy as np
import verify_two_mark_dominance as w
from verify_two_mark_dominance import mat, inv, ker
from itertools import product
from collections import Counter


def verify():

    N = np.eye(8, dtype=int).reshape(8, 2, 2, 2)
    R, S = N[:, 0], N[:, 1]
    H = inv(D) @ R @ inv(C) % p
    G = inv(B) @ S @ inv(A) % p
    H1 = inv(C) @ R @ inv(D) % p
    G1 = inv(B.T) @ S.transpose(0, 2, 1) @ inv(A.T) % p
    tr = lambda a: a.trace(axis1=1, axis2=2) % p
    common = [tr(H - G), tr(H1 - G1)]

    def forms(data):
        L = []
        for a, n in data:
            for r in eigenlines(a):
                v = n @ r % p
                L.append((r[0] * v[:, 1] - r[1] * v[:, 0]) % p)
        return L

    x = forms([(C, H), (D, H), (A, G), (B, G)])
    y = forms([(C, H1), (D, H1), (A.T, G1), (B.T, G1)])
    res = Counter()
    for a, b, c, d in product(range(8), repeat=4):
        if a >= b or c >= d:
            continue
        u = np.stack(common + [x[a], x[b], y[c], y[d]])
        k = ker(u).T
        if len(k) > 2:
            q = (
                lambda v: (
                    int(mat(v[:4].reshape(2, 2)).det()) * int(mat(A @ B).det())
                    - int(mat(v[4:].reshape(2, 2)).det()) * int(mat(C @ D).det())
                )
                % p
            )
            r = mat(np.array([[q(l + j) - q(l) - q(j) for l in k] for j in k])).rank()
            res[len(k), r] += 1
            assert r > 0 and len(k) == 3
        else:
            res[len(k)] += 1
    assert res == Counter({2: 756, (3, 2): 16, (3, 3): 12})
    print("PASS F1009, 28 x 28 simultaneous pole tests:", res)


if __name__ == "__main__":
    w.p = p
    verify()
