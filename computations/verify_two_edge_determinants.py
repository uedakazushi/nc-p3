"""Exact controls for determinant coordinates. No random sampling in the proof."""
from random import Random

import sympy as sp
from flint import fmpz_mat

from verify_finite_rank_recognition import walsh_sample, symmetric_sample


def columns(w):
    return sp.Matrix.hstack(*w.columnspace())


def matrix(r, t):
    # Column (h,j) is the image of the elementary map B_j -> C_h.
    size = t.cols
    assert 2*size == 12*t.rows
    return sp.Matrix(size, size, lambda i, j: sum(
        t[i//6, (size//4)*a+j//4]*r[4*a+j % 4, i % 6] for a in range(4)))


def integer_matrix(m):
    assert all(x.is_Integer for x in m)
    return fmpz_mat(m.rows, m.cols, [int(x) for x in m])


def det(m):
    return int(integer_matrix(m).det())


def primitive(m):
    return m*sp.ilcm(*[x.q for x in m])


def vanish(t, s):
    # The first four columns of C carry the test plane.
    indices = [(t.cols//4)*a+j for a in range(4) for j in range(4)]
    z = sp.Matrix.hstack(*s.T.nullspace())
    result = t.copy()
    changed = t[:, indices[:10]]*primitive(z.T)
    for j, k in enumerate(indices):
        result[:, k] = changed[:, j]
    return result


def quotient_test(w, obstruction=False):
    # Relations in the cyclic order 3012. Split each edge into graph coordinates.
    eye = sp.eye(4)
    tensor = sp.kronecker_product

    def rotate(z):
        return sp.Matrix(16, 16, [z[4*(i % 64)+i//64] for i in range(256)])

    relations = []
    cyclic = []
    for i in range(4):
        r = columns(w)
        relations.append(r)
        inserted = tensor(r, sp.eye(16))
        for _ in range(i):
            inserted = inserted[[4*(j % 64)+j//64 for j in range(256)], :]
        cyclic.append(primitive(inserted))
        w = rotate(w.T)
    h = 256-integer_matrix(sp.Matrix.hstack(*cyclic)).rank()

    r, _, _, s = relations
    piv = list(r.T.rref()[1])
    pick = sp.eye(16)[piv, :]
    free = sp.eye(16)[[i for i in range(16) if i not in piv], :]
    q = free*(sp.eye(16)-r*(pick*r).inv()*pick)
    t = sp.eye(16)[:, [i for i in range(16) if i not in s.T.rref()[1]]]
    a, b = tensor(eye, q), tensor(s, eye)
    m = a*b
    k = sp.Matrix.hstack(*m.nullspace())
    p = sp.Matrix.hstack(*m.T.nullspace()).T
    assert k.shape == (24, 4) and p.shape == (20, 40)

    def delta(v):
        x, y = v[:60, :].reshape(10, 6), v[60:, :].reshape(10, 6)
        return tensor(eye, -y*pick), tensor(t*x, eye)

    def diff(v):
        e, f = delta(v)
        return (p*(e*b+a*f)*k).reshape(80, 1)
    basis = sp.eye(120)
    d = sp.Matrix.hstack(*(diff(basis[:, i]) for i in range(120)))
    assert integer_matrix(primitive(d)).rank() == 80-h
    print("Rank 20, cycle dimension", h, "and derivative rank", 80-h)
    if not obstruction:
        return
    # On the alternating tensor compare an integrable tangent with a sum
    # whose quadratic obstruction survives in the cyclic quotient.
    assert h == 35
    rows, cols = list(m.T.rref()[1]), list(m.rref()[1])
    lift = sp.eye(24)[:, cols]*m[rows, cols].inv()*sp.eye(40)[rows, :]
    cok = sp.Matrix.hstack(*d.T.nullspace()).T

    def second(v):
        e, f = delta(v)
        u = e*b+a*f
        assert (p*u*k).is_zero_matrix
        return cok*(p*(e*f-u*lift*u)*k).reshape(80, 1)

    ker = sp.Matrix.hstack(*d.nullspace())
    rng = Random(1761)
    assert second(ker[:, 0]).is_zero_matrix
    v = ker*sp.Matrix([rng.randrange(-2, 3) for _ in range(ker.cols)])
    assert not second(v).is_zero_matrix
    print("Vanishing and nonvanishing quadratic classes passed.")


def check_determinant(c, f):
    size = 4*c
    assert 2*c == 3*f
    rng = Random(97216)
    t = sp.Matrix(f, size, [rng.randrange(-4, 5) for _ in range(f*size)])
    r = primitive(columns(walsh_sample()))
    s = primitive(columns(symmetric_sample()))
    a = sp.diag(1, 2, 3, -1)
    b = sp.diag(-2, 1, 1, 1)
    a[1, 0] = b[2, 3] = 3
    z = sp.diag(1, 2, 3, 1, -1, 1)
    z[4, 2] = 2
    assert det(matrix(r, t)) and det(matrix(s, t))
    assert det(matrix(sp.kronecker_product(a, b)*r*z, t)) == (
        det(b)**c * det(z)**f * det(matrix(r, t*sp.kronecker_product(a, sp.eye(c)))))
    assert det(matrix(r, vanish(t, s))) and not det(matrix(s, vanish(t, s)))
    assert det(matrix(s, vanish(t, r))) and not det(matrix(r, vanish(t, r)))
    constrained = t.copy()
    constrained[0, :c] = sp.zeros(1, c)
    pure = r.copy()
    pure[:, 0] = sp.eye(16)[:, 0]
    assert det(matrix(r, constrained)) and not det(matrix(pure, constrained))
    print("Basis factors, two distinct edges, and pure relation controls passed.")

    # One common kernel line. The induced tangent functional separates
    # one transverse direction from every infinitesimal outer frame.
    zero = vanish(t, r)
    m = matrix(r, zero)
    left, = m.T.nullspace()
    right, = m.nullspace()
    assert right == sp.Matrix([int(j//4 == j % 4) for j in range(size)])
    tangent = sp.Matrix(16, 6, lambda i, j: sum(
        left[6*h+j]*zero[h, c*(i//4)+i % 4] for h in range(f)))
    assert not tangent.is_zero_matrix
    assert (r.T*tangent).is_zero_matrix
    for j in range(16):
        u = sp.zeros(4)
        u[j] = 1
        assert not (tangent.T*sp.kronecker_product(sp.eye(4), u)*r).trace()
    # Each such evaluation gives a cotangent vector up to a nonzero scalar.
    tests = [list(primitive(tangent))]
    for _ in range(44):
        q = vanish(sp.Matrix(f, size, [rng.randrange(-4, 5) for _ in range(f*size)]), r)
        vectors, dim = integer_matrix(matrix(r, q).T).nullspace()
        assert dim == 1
        y = sp.Matrix(f, 6, [int(vectors[j, 0]) for j in range(size)])
        tests.append(list(q[:, [c*a+b for a in range(4) for b in range(4)]].T*y))
    assert integer_matrix(sp.Matrix(tests)).rank() == 45
    print("Exact rank 45 on one edge, including vanishing on frame tangents.")


if __name__ == "__main__":
    check_determinant(9, 6)
    check_determinant(6, 4)
    alternating = sp.Matrix(16, 16, [sp.LeviCivita(i//64, i//16 % 4, i//4 % 4, i % 4)
                                     for i in range(256)])
    quotient_test(alternating, True)
    quotient_test(walsh_sample())
