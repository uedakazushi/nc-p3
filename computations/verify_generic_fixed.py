"""Fixed-locus certificates for negative, Bell and isolated split components."""
from itertools import product

import sympy as sp

from verify_isolated_split_component import PRIME, certificate
from verify_split_simple_surface import D0, EXTRA, V, surface
from verify_split_spectral_line import A, line_tensor, multiply, reconstruct, torus


def value(tensor, start, word):
    return sp.cancel(tensor.get(word[-start:]+word[:-start], 0))


def axis(tensor, k, modulus=None):
    m = sp.eye(2)
    skew = sp.Matrix([[0, -1], [1, 0]])
    for i in range(4):
        slices = [sp.Matrix(2, 2, lambda a, b: value(tensor, i, (k+a, k+b, f, g)))
                  for f, g in product((2-k, 3-k), repeat=2)]
        coeff = next(c for c in slices if c != sp.zeros(2))
        m = (skew*coeff.T*m).applyfunc(sp.cancel)
        if modulus:
            m = m.applyfunc(lambda z: z % modulus)
            assert m.det() % modulus
        else:
            assert sp.cancel(m.det()) != 0
    if modulus:
        return m
    return (m/m[0, 0]).applyfunc(sp.cancel)


def split(tensor, first):
    assert axis(tensor, 0) == sp.diag(1, first)
    assert axis(tensor, 2) == sp.diag(1, -1)
    for a, b in product(range(2), repeat=2):
        # For a mixed fixed point, the initial directions are unit vectors.
        # The target directions are prescribed by the two pure relations.
        images = []
        for k, j in ((0, a), (2, b)):
            candidates = [sp.Matrix([value(tensor, 0, (k+j, k+l, f, g))
                                     for l in range(2)])
                          for f, g in product((2-k, 3-k), repeat=2)]
            images.append(sp.Matrix([[0, -1], [1, 0]]) *
                          next(vec for vec in candidates if vec != sp.zeros(2, 1)))
        rows = [[sp.cancel(sum(value(tensor, 0, (i, j+l, f, g))*vec[l]
                               for l in range(2)))
                 for i, j, vec in [(a, 2, images[1]), (2+b, 0, images[0])]]
                for f, g in product(range(4), repeat=2)]
        # Over Q(i)(V), a single nonzero equation in one mixed coefficient suffices.
        assert any((x == 0) != (y == 0) for x, y in rows)


def isolated():
    assert PRIME == 109
    w = certificate()
    for k in (0, 2):
        m = axis(w, k, PRIME)
        assert m.trace()**2 % PRIME == m.det() % PRIME == 27


def negative():
    a, b, c, d, z = 5, 2, 3, 7, 3
    H = (a-d)*(a*d-b*c)
    L, M = -(b+d)*(c+d), (c+d*z)*(b*z+d)
    N, O = -(a+b)*(a+c), (a+b*z)*(a*z+c)
    assert H*L*M*N*O*(L*O-M*N) % PRIME
    x = sp.Matrix([52, 4, 1, 0])
    assert (H*x[0]**2-L) % PRIME == (H*x[1]**2-N) % PRIME == 0

    def kernel(matrix):
        return matrix.to_DM().convert_to(sp.GF(PRIME)).nullspace().to_Matrix().T

    def ev(point):
        i, j, k, l = point
        return sp.Matrix([[a*i, c*j, k, -z*l], [b*i, d*j, -k, l],
                          [-b*j, -a*i, l, -k], [-d*j, -c*i, -z*l, k],
                          [k, z*l, i, j], [l, k, j, i]])

    R = sp.Matrix.hstack(*[ev(sp.eye(4)[:, i]) for i in range(4)]).T
    y = kernel(ev(x))
    assert y.shape == (4, 1)
    D1 = R*kernel(ev(x).T)
    D2 = R*kernel(sp.kronecker_product(sp.eye(4), y.T)*R)
    assert D1.shape == D2.shape == (16, 3)
    left = sp.Matrix(12, 4, lambda r, j: D2[4*(r % 4)+j, r//4])
    right = sp.Matrix(12, 4, lambda r, j: D1[4*j+r//3, r % 3])
    Q = sp.kronecker_product(kernel(left.T).T, kernel(right.T).T)
    phi = Q*sp.kronecker_product(sp.eye(3), R, sp.eye(3))
    assert phi.shape == (81, 54) and kernel(phi).cols == 6


if __name__ == '__main__':
    assert __debug__
    split(line_tensor(sp.I, multiply(torus(V, sp.Integer(1)), A)), -1/V**2)
    split(line_tensor(sp.I, multiply(torus(sp.Integer(1), sp.Integer(1)), A)), -1)
    split(reconstruct(surface(sp.I, V), multiply(EXTRA, D0)), -1)
    isolated()
    negative()
    print('PASS: two Bell axes, mixed exclusions, order three and rank 48')
