"""Exact checks of the general determinant and its four-point restriction."""
from random import Random
from itertools import combinations
from verify_edge_klein_determinant import determinant, evaluate, inspect, sp


def flat(m):
    return m.reshape(16, 1)


def full(r, pairs):
    rows = [evaluate(r, x).row_join(evaluate(r, y)) for x, y in pairs]
    return sp.Matrix.vstack(*rows).to_DM().det()


unit = sp.eye(4)
pairs = list(combinations(range(4), 2))


def exterior(i, j):
    return flat(unit[:, i]*unit[j, :] - unit[:, j]*unit[i, :])


alt = sp.Matrix.hstack(*(exterior(i, j) for i, j in pairs))


def quadric(q, w, sample):
    # Normalize the skew hyperplane basis to volume one with the last vector.
    assert w[0] == 1
    ker = sp.Matrix.hstack(*(alt[:, i]-w[i]*alt[:, 0] for i in range(1, 6)))
    a = alt[:, 0]
    r = ker.row_join(flat(q))
    d, d0 = full(r, sample), full(alt, sample)
    assert d0
    x, y, z, t = [v for row in sample[:2] for v in row]
    for c in (1, -1, 4, -4):
        shifted = ker.row_join(flat(q)+c*a)
        assert full(shifted, sample) == d+c*c*d0
        assert determinant(shifted, x, y, z, t) == determinant(r, x, y, z, t)
    omega = (alt*sp.Matrix(w)).reshape(4, 4)

    def factor(x, y):
        return (x*q*x.T)[0]*sum(omega[i, j]*sp.Matrix.vstack(
            unit[i, :], unit[j, :], x, y).det() for i, j in pairs)

    vol = sp.Matrix.vstack(x, y, z, t).det()
    expected = factor(x, y)*factor(z, t)*vol
    assert expected and determinant(r, x, y, z, t) == expected
    assert not determinant(alt, x, y, z, t)


def boundary(sample):
    def a(i, j):
        return flat(unit[:, i]*unit[j, :])

    arrows = sp.Matrix.hstack(*(a(i, j) for i in (0, 1) for j in range(4)))
    eq = sp.zeros(2, 8)
    eq[0, 0] = eq[0, 5] = eq[1, 2] = eq[1, 7] = 1
    two = arrows*sp.Matrix.hstack(*eq.nullspace())
    assert full(two, sample)
    pure = sp.Matrix.hstack(*(a(0, i) for i in range(4)),
                            a(1, 0)+a(2, 1), a(1, 2)+a(2, 3))
    assert full(pure, sample)
    bad = pure.copy()
    bad[:, 4] = a(1, 0)
    assert not full(bad, sample)
    # Equality at a 2-space. The off-diagonal block leaves the determinant fixed.
    triangular = two.copy()
    for i in range(6):
        col = triangular[:, i].reshape(4, 4)
        if col[:, :2].is_zero_matrix:
            triangular[:, i] += a(2, 0)+i*a(3, 1)
    assert triangular != two and full(triangular, sample) == full(two, sample)


def main():
    assert __debug__
    assert full(alt, [(unit[i, :], unit[i+1, :]) for i in range(3)]) in (1, -1)
    rng = Random(3161)
    for _ in range(2):
        sample = [[sp.Matrix([[rng.randrange(-9, 10) for i in range(4)]])
                   for _ in range(2)] for _ in range(3)]
        boundary(sample)
        assert not full(alt, [(sample[0][0], sp.zeros(1, 4))]+sample[1:])
        for d in range(1, 5):
            for w in ([1, 0, 0, 0, 0, 0], [1, 3, -1, 2, 1, 4]):
                quadric(sp.diag(*range(1, d+1), *([0]*(4-d))), w, sample)
    print("PASS quadratic ranks 1-4, alternating ranks 2 and 4, signed corrections")
    # Scalar H and U=I, and nonscalar diagonal H without correction.
    for diag, u in [([1, 1, 1], 1), ([1, 2, 5], 0)]:
        cols = [exterior(3, i) for i in range(3)]
        for i in range(3):
            j, k = (i+1) % 3, (i+2) % 3
            cols.append(flat(diag[k]*unit[:, j]*unit[k, :]-diag[j]*unit[:, k]*unit[j, :]
                             - u*unit[:, 3]*unit[i, :]))
        inspect(sp.Matrix.hstack(*cols), "plane H=" + str(diag))


if __name__ == "__main__":
    main()
