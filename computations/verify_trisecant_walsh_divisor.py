"""A smooth point of the trisecant divisor, via two simple marks and two tangent ranks."""
from itertools import combinations

import numpy as np

import verify_two_mark_dominance as two
from verify_trisecant_middle_simple_obstruction import common_quadric_transform
from verify_two_mark_dominance import arr, inv, ker, mat


def blocks(t, g):
    return np.stack([f[i:i+4, j:j+4] for f in t.T@g for i in range(2) for j in range(2)]
                    ).reshape(4, 4, 4, 4).transpose(2, 1, 3, 0) % 17


def divisor():
    t = np.array([int(x.p)*pow(int(x.q), -1, 17) % 17
                  for x in common_quadric_transform()]).reshape(5, 5)
    assert mat(t).det()
    hankel = np.array([np.fromfunction(lambda i, j: i+j == h, (5, 5), dtype=int).astype(int)
                       for h in range(9)])
    c = ker(np.stack([*hankel, *[-t.T@h@t for h in hankel]]).reshape(-1, 25).T)
    assert c.shape == (18, 4)
    g = np.einsum('ji,jab->iab', c[9:], hankel) % 17
    w = blocks(t, g)
    eqs, diff = [], []
    for b in np.eye(25+36, dtype=int):
        dt = b[:25].reshape(5, 5)
        dg = np.einsum('ij,jab->iab', b[25:].reshape(4, 9), hankel)
        a = dt.T@g@t+t.T@dg@t+t.T@g@dt
        eqs.append((a[:, 1:, :4]-a[:, :4, 1:]).ravel())
        diff.append((blocks(dt, g)+blocks(t, dg)).ravel())
    tangent = ker(np.array(eqs).T)
    assert tangent.shape == (61, 37)
    orbit = np.stack([two.frame(w, e.reshape(4, 4), i).ravel()
                      for e in np.eye(16, dtype=int) for i in range(4)])
    assert mat(orbit).rank() == 61
    assert mat(np.vstack([tangent.T@np.array(diff), orbit])).rank() == 75
    return w


def edges(w):
    assert mat(w.transpose(0, 2, 1, 3).reshape(16, 16)).rank() == 16
    rows, relations = [], []
    for i in range(4):
        perm = np.roll(np.arange(4), -i)
        a = w.transpose(perm).reshape(16, 16)
        r, rank = mat(a.T).rref()
        assert rank == 6
        relations.append(arr(r)[:6].reshape(6, 4, 4))
        if i < 2:
            both = np.kron(ker(a.T), ker(a)).T.reshape(-1, 4, 4, 4, 4)
            rows.extend(both.transpose([0]+list(np.argsort(perm)+1)).reshape(-1, 256))
    assert mat(np.array(rows)).rank() == 180
    return relations


def mark(relations, x):
    pts = [np.array(x)]
    for r in relations:
        left = np.einsum('i,kij->kj', pts[-1], r)
        y = ker(left)
        assert y.shape == (4, 1)
        assert mat(np.hstack([r@y[:, 0], left])).rank() == 6
        pts.append(y[:, 0])
    assert not np.any((pts[-1]-pts[-1][0]*pts[0]) % 17)
    return pts[:4]


def pencil(w):
    relations = edges(w)
    a, b = (mark(relations, x) for x in ([1, 2, 9, 6], [1, 9, 5, 0]))
    v = two.normalized(w, a, b)
    assert v is not None and not np.any(two.coeff(v[None]))
    assert np.any(v[:, 1:, 1:, 1:])
    (A, g, h), (C, j, k), (B, f, i), (D, l, m) = [
        (r[0, 1:, 1:], r[1:, 0, 1:], r[1:, 1:, 0].T) for r in v]
    R, S = (C@D+g@i) % 17, (A@B+j@m) % 17
    assert all(mat(x).det() for x in (A, B, C, D, R, S, g, h, j, k, f, i, l, m))
    u = g@inv(A) % 17
    J = C@D@inv(D@C)-u@A@B@inv(B@A)@inv(u)
    assert mat(J).rank() == 2
    ep, fp = R@inv(D@C) % 17, S.T@inv(A.T@B.T) % 17
    assert ep[0, 1] and fp[0, 1] and mat(np.eye(2, dtype=int)+ep).det()
    assert mat(two.odd(two.vary(v, 1))).det()
    H = ker(two.odd(v))
    assert H.shape == (32, 4)
    e, rank = mat(two.even(v, H)).rref()
    assert rank == 2
    # First coordinate homogenizes the constants.
    for row in arr(e)[:2]:
        hess = np.diag(2*row[:5])
        for (s, t), c in zip(combinations(range(1, 5), 2), row[5:]):
            hess[s, t] = hess[t, s] = c
        assert mat(hess).rank() >= 3


if __name__ == "__main__":
    two.p = 17
    pencil(divisor())
    print("PASS F17: two simple marks, open Walsh chart, tangent image 75, ambient rank 180")
