"""Compare the conic, radical and maximal-minor tests over QQ."""
from itertools import combinations

import sympy as sp

from finite_rank_recognition import binary_frames, cone_test, conic_system
from verify_finite_rank_recognition import binary_sample


def verify(q, rel, expected):
    mat = conic_system(q, rel)
    assert 20-mat.to_DM().rank() == (2 if expected else 0)
    assert cone_test(q, rel) == expected
    frames = binary_frames(q, rel)
    if expected:
        u, v = frames
        assert u.rank() == 3 and v.rank() == 4
        for r in rel:
            hankel = u.T*r*v
            assert hankel[1:, :3] == hankel[:2, 1:]
    else:
        assert frames is None
    # Independent polynomial test on the conic in a basis of its plane.
    h = sp.Matrix.hstack(*q.columnspace())
    piv = list(h.T.rref()[1])
    block = q[piv, piv]
    rows = sp.Matrix.vstack(*[(h.T*r).reshape(1, 12) for r in rel])
    x, y, z = sp.symbols('x y z')
    X = sp.Matrix([x, y, z])
    quadric = (X.T*block.inv()*X)[0]
    ev = sp.Matrix.vstack(*(X.T*a.reshape(3, 4) for a in rows.nullspace()))
    def divisible(idx):
        minor = ev[list(idx), :].det(method='berkowitz')
        return sp.rem(sp.expand(minor), quadric, x, y, z) == 0
    assert all(divisible(idx) for idx in combinations(range(6), 4)) == expected


def main():
    assert __debug__
    q = sp.zeros(4)
    q[0, 2] = q[2, 0] = 1
    q[1, 1] = -2
    bad = sp.diag(1, 1, 1, 0)
    a = sp.Matrix([[2, 1, 1, 0], [0, 1, 0, 1], [1, 0, 1, 1], [2, 0, 1, 0]])
    b = sp.Matrix([[1, 2, 0, 0], [0, 1, 0, 1], [0, 1, 2, 0], [1, 1, 1, 0]])
    assert a.det()*b.det()
    for both in (False, True):
        rel = [v.reshape(4, 4) for v in binary_sample(both).columnspace()]
        for form, expected in ((q, True), (bad, False)):
            verify(form, rel, expected)
            verify(a*form*a.T, [a.inv().T*r*b for r in rel], expected)
    print('PASS: 8 conics over QQ, kernel dimensions, restriction of scalars and quartic minors')


if __name__ == '__main__':
    main()
