"""Rational checks for the four-point degree-twelve determinant."""
from itertools import combinations
from random import Random

from finite_rank_recognition import I, sp
from verify_edge_shift_rank import symmetric_sample
from verify_edge_syzygy_ranks import quintic, septic
from verify_finite_rank_recognition import walsh_sample
from verify_positive_rank_recognition import skew


def evaluate(r, x):
    return sp.kronecker_product(x, sp.eye(4))*r


def pencil(r, x):
    m = evaluate(r, x)
    p = sp.zeros(6)
    for i, j in combinations(range(6), 2):
        rest = [k for k in range(6) if k not in (i, j)]
        p[i, j] = (-1)**(i+j-1)*m[:, rest].det()
        p[j, i] = -p[i, j]
    assert (m*p).is_zero_matrix
    return p


def plane(r, x, y):
    m = evaluate(r, y)
    return m*pencil(r, x)*m.T


def gram(u, v):
    def sign(word):
        return (-1)**sum(i > j for i, j in combinations(word, 2))
    return sum(sign((i, j, k, l))*u[i, j]*v[k, l]
               for i, j in combinations(I, 2) for k, l in combinations(I, 2)
               if len({i, j, k, l}) == 4)


def determinant(r, x, y, z, t):
    a, b, c, d = [evaluate(r, v) for v in (x, y, z, t)]
    zero = sp.zeros(4, 6)
    m = sp.Matrix.vstack(a.row_join(zero), b.row_join(d), zero.row_join(c))
    return m.to_DM().det()


def inspect(r, name):
    rng = Random(17419)

    def point():
        return sp.Matrix([[rng.randrange(-5, 6) for _ in I]])

    # Use enough evaluations to certify an upper bound on the linear kernel.
    for _ in range(40):
        x = point()
        if all(x) and evaluate(r, x).rank() == 4:
            break
    p = pencil(r, x)
    assert p.rank() == 2
    basis = sp.Matrix.hstack(*p.columnspace())
    recovered = []
    for _ in range(12):
        y = point()
        l = plane(r, x, y)
        if l.rank() == 2:
            recovered.append(sp.Matrix.hstack(*l.nullspace()).T*sp.kronecker_product(y, sp.eye(4)))
    mat = sp.Matrix.vstack(*recovered)
    assert mat.to_DM().rank() == 14 and (mat*r*basis).is_zero_matrix

    pairs = [(point(), point()) for _ in range(16)]
    ell = [plane(r, a, b) for a, b in pairs]
    flat = sp.Matrix([[l[i, j] for i, j in combinations(I, 2)] for l in ell])
    rank = flat.rank()
    assert rank == 6
    x, y = pairs[0]
    for z, t in pairs[1:]:
        d = determinant(r, x, y, z, t)
        assert d == gram(plane(r, x, y), plane(r, z, t))
        if d:
            break
    assert d
    a = sp.Matrix([[1, 2, 0, 0], [0, -1, 0, 1], [0, 0, 3, 1], [0, 0, 0, 1]])
    b = sp.diag(-1, 2, 3, 1)
    h = sp.eye(6)
    h[0, 0] = -2
    h[2, 1] = 4
    moved = sp.kronecker_product(a, b)*r*h
    assert determinant(moved, x, y, z, t) == (
        h.det()**2*b.det()**3*determinant(r, x*a, y*a, z*a, t*a))
    # Pick a triple where the old polynomial is nonzero, if found.
    for (x, y), (z, _) in zip(pairs, pairs[1:]):
        u, v, w = [pencil(r, q) for q in (x, y, z)]
        h = sum((-1)**(i+j-1)*u[i, j]*gram(v.extract(rest, rest), w.extract(rest, rest))
                for i, j in combinations(range(6), 2)
                for rest in [[k for k in range(6) if k not in (i, j)]])
        assert determinant(r, x, y, z, y) == h
        if h:
            break
    print("PASS", name, "span", rank, "pencil kernel", 16-mat.to_DM().rank(), flush=True)


def main():
    assert __debug__
    for name, w in [("symmetric", symmetric_sample()), ("Walsh", walsh_sample()),
                    ("six lines", skew([[1, 1, 1, 1], [1, 1, 2, 3], [1, 1, 1, 5], [1]*4]))]:
        inspect(sp.Matrix.hstack(*w.columnspace()), name)
    for name, rel in [("quintic edge", quintic()), ("septic edge", septic())]:
        inspect(sp.Matrix(16, 6, lambda i, j: sp.Rational(str(rel[j].get(i, 0)))), name)


if __name__ == "__main__":
    main()
