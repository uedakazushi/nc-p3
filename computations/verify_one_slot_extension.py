"""Extend a specified rational first slot, assuming both inputs are AS.

No search for the first slot. The returned four matrices send source to target
up to overall scalar. Flattenings use the same order as finite_rank_recognition.
"""
from itertools import product
import sympy as sp

from finite_rank_recognition import I, recognize
from verify_finite_rank_recognition import walsh_sample, symmetric_sample

tensor = sp.kronecker_product


def neighbour(w, v, g, previous):
    # For the incoming edge use 30|12 and solve for the left factor.
    if previous:
        def rotate(z):
            return sp.Matrix(16, 16, [z[4*(i % 64)+i//64] for i in range(256)])
        w, v = rotate(w), rotate(v)
    src = sp.Matrix.hstack(*w.columnspace())
    ann = sp.Matrix.hstack(*v.T.nullspace()).T
    if src.shape != (16, 6) or ann.shape != (10, 16):
        raise ValueError("expected a pair of rank-six edges")
    columns = []
    for j in range(16):
        u = sp.zeros(4)
        u[j] = 1
        a = tensor(u, g) if previous else tensor(g, u)
        columns.append((ann*a*src).reshape(60, 1))
    kernel = sp.Matrix.hstack(*columns).nullspace()
    if not kernel:
        return None
    if len(kernel) != 1 or not kernel[0].reshape(4, 4).det():
        raise ValueError("one-sided rigidity failed")
    return kernel[0].reshape(4, 4)


def slices(z):
    # Rows at 013, columns at 2.
    return sp.Matrix(64, 4, lambda a, b: z[a//4, 4*b+a % 4])


def extend(w, v, g):
    if not g.det():
        raise ValueError("the prescribed matrix must be invertible")
    g1, g3 = (neighbour(w, v, g, backward) for backward in (False, True))
    if g1 is None or g3 is None:
        return None
    m = slices(tensor(g, g1)*w*tensor(sp.eye(4), g3).T)
    n = slices(v)
    pivots = list(m.T.rref()[1])
    g2 = (m[pivots, :].inv()*n[pivots, :]).T
    if not g2.det() or tensor(g, g1)*w*tensor(g2, g3).T != v:
        raise ValueError("three-letter intersection failed to give the fourth slot")
    return g, g1, g2, g3


def main():
    g = [sp.eye(4) for _ in I]
    for i in I:
        g[i][i, (i+1) % 4] = sp.Rational(i+1, i+2)
    alt = sp.Matrix(16, 16, [sp.LeviCivita(*word) for word in product(I, repeat=4)])
    for w in (alt, walsh_sample(), symmetric_sample()):
        assert recognize(w, as_only=True) is True
        v = -3*tensor(*g[:2])*w*tensor(*g[2:]).T
        lifts = extend(w, v, g[0])
        for h, a in zip(lifts, g):
            assert h == h[0, 0]*a
        print("Two rank-15 tests and exact rational reconstruction passed.")
    assert extend(alt, alt, g[0]) is not None
    assert extend(alt, walsh_sample(), sp.eye(4)) is None
    assert extend(walsh_sample(), walsh_sample(), g[0]) is None
    print("Two rejections for a specified slot and continuous-stabilizer control passed.")


if __name__ == "__main__":
    main()
