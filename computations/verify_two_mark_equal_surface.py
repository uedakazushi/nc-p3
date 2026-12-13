"""Equal traces: two moving columns, flag rank and the unipotent corner."""
from itertools import combinations

import numpy as np
import sympy as sp
import verify_two_mark_flags as f
import verify_two_mark_moving_flag as moving
from verify_two_mark_product_lines import matrix

p = f.p
assert p == 101


def setup(x, y, triangular=False):
    f.W, f.Y = matrix(8, 15, x), matrix(8, 15, y)
    f.A, f.B = f.commutator_pair(f.w.inv(f.E) @ f.Y % p)
    f.C, f.D = f.commutator_pair(f.w.inv(f.E) @ f.W % p)
    f.R = f.intertwiner(f.W, f.Y.T, np.array([[13, 35], [62, 91]]))
    if triangular:
        f.D = f.D @ (f.I + 2 * f.C) % p
    f.ab, f.cd = f.Flags(f.A, f.B), f.Flags(f.C, f.D)
    moving.ab, moving.R = f.ab, f.R


def minors(pairs, degree, divisor):
    gcd = sp.Poly(0, f.x, modulus=p)
    top = False
    for a, b in pairs:
        for i, j in combinations(range(8), 2):
            g = (a[i] * b[j] - a[j] * b[i]).exquo(divisor)
            top |= g.degree() == degree
            gcd = gcd.gcd(g)
    assert top and gcd.degree() == 0


def column(h):
    row = [69, 1, 1, h]
    c, d, W, _ = moving.data(2, row, 8)
    f.W = W
    vals = []
    for t in range(17):
        G = (f.I + t * W) % p
        assert f.det(G)
        vals.append(f.value(f.A, f.B, c, d, f.I, G @ f.R % p) * pow(f.det(G), 8, p) % p)
    F = f.polynomial(f.interpolate(range(17), vals))
    root = F.sqf_part().monic()
    assert root.degree() == 4 and root**4 == F.monic()
    values = []
    for t in range(5):
        moving.R = (f.I + t * W) @ f.R % p
        L = moving.column(row, 1, sigma=8)
        assert not L[2:].any() and root.eval(t)
        k = int(L[0, 0] + 2 * L[1, 0])
        values.append(L[:2].flatten() * int(root.eval(t)) * pow(k, -1, p) % p)
    Q = f.interpolate(range(5), values).reshape(5, 2, 8)
    d = f.polynomial([1, 8, 15])
    return [[f.polynomial(a).exquo(d) for a in h.T] for h in Q.transpose(1, 0, 2)]


def verify():
    names = "W Y A B C D R ab cd".split()
    saved = {name: getattr(f, name) for name in names}
    old = moving.R, moving.ab
    try:
        setup(2, 5)
        unit = f.polynomial([1])
        pair = [[f.polynomial(x) for x in moving.column(row, deg, sigma=8).T]
                for row, deg in [([69, 1, 1, 1], 1), ([9, 78, 66, 44], 3)]]
        minors([pair], 4, unit)
        minors([column(h) for h in [1, 2]], 4, unit)
        print("PASS: 28 and 56 quartic minors with no common projective zero.")
        setup(3, 6, True)
        m = f.pairing(0, 0)
        assert f.w.mat(m).rank() == 3
        for H in [f.cd.decode(m[0]), f.ab.decode(m.T[0])]:
            assert f.w.mat(np.stack([f.I3, H, H @ H]).reshape(3, 9)).rank() == 3
        points = [(2, 3), (2, 4), (2, 5), (2, 6), (3, 2), (3, 4), (4, 3)]
        assert f.w.mat(np.stack([f.pairing(*q).flatten() for q in points])).rank() == 7
        print("PASS: triangular flags, rank three, two regular slices, span at least seven.")
    finally:
        for name, value in saved.items():
            setattr(f, name, value)
        moving.R, moving.ab = old


if __name__ == "__main__":
    verify()
