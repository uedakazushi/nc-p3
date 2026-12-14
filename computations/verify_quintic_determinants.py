"""Ranks and tangents for the elliptic quintic determinant divisors. Only Q(i)."""
from itertools import combinations, product

import sympy as sp


def relations(u):
    """u is the abscissa of a nonzero point of order two, or None for the identity."""
    x, y = sp.symbols("x y")

    def coords(s, t):
        return 1+sp.I*s**2, s, t, s*t

    if u is None:
        s, t, denominator = x, y, 1
    else:
        c = 3*u**2-1
        s, t = u+c/(x-u), -c*y/(x-u)**2
        denominator = (x-u)**5
    # Invariant vector field at the translated point. Use the same denominator for both orders.
    ds, dt = 2*t, 3*s**2-1
    shifted = coords(s, t)+(4*sp.I*s*t, ds, dt, ds*t+s*dt)

    def reduce_word(f, g):
        value = sp.cancel(denominator*f*g)
        return sp.Poly(sp.rem(value, y**2-x**3+x, y), x, y, domain=sp.QQ_I)

    words = [reduce_word(f, g) for f, g in product(coords(x, y), shifted)]
    powers = sorted(set().union(*(f.monoms() for f in words)))
    evaluation = sp.Matrix([[f.coeff_monomial(m) for f in words] for m in powers])
    jet = evaluation[:, [8*i+4+j for i, j in product(range(4), repeat=2)]]
    evaluation = evaluation[:, [8*i+j for i, j in product(range(4), repeat=2)]]
    result = evaluation.to_DM().convert_to(sp.QQ_I).nullspace().transpose().to_Matrix()
    assert result.shape == (16, 6)
    if u is None:
        assert all(evaluation[:, 4*i+j] == evaluation[:, 4*j+i] for i, j in combinations(range(4), 2))
    return result, evaluation, jet


def extend(frame, edge, expected):
    left = sp.kronecker_product(frame, sp.eye(4))
    right = sp.kronecker_product(sp.eye(frame.rows//4), edge)
    kernel = left.row_join(-right).to_DM().convert_to(sp.QQ_I).nullspace().transpose()
    assert kernel.shape[1] == expected
    if expected:
        result = left*kernel.to_Matrix()[:left.cols, :]
        result = result.applyfunc(sp.expand)
        assert result.to_DM().rank() == expected
        return result


def main():
    assert __debug__
    identity, k, a, b = map(relations, [None, 0, 1, -1])
    extend(identity[0], k[0], 0)
    for first, second in [(a, b), (b, a)]:
        triple = extend(first[0], second[0], 4)
        top = extend(triple, first[0], 1)
        m = sp.kronecker_product(first[1], sp.eye(4))
        n = sp.kronecker_product(sp.eye(4), second[1])
        # Project both translations of the kernel to the cokernel of the stacked evaluations.
        dual = m.col_join(n).T.to_DM().convert_to(sp.QQ_I).nullspace().to_Matrix()
        du = dual[:, :m.rows]*sp.kronecker_product(first[2], sp.eye(4))*triple
        dv = dual[:, m.rows:]*sp.kronecker_product(sp.eye(4), second[2])*triple
        test = du.vec().row_join(dv.vec()).applyfunc(sp.expand)
        assert test.to_DM().rank() == 2
        assert [top.reshape(4**i, 4**(4-i)).to_DM().rank() for i in (1, 2, 3)] == [4, 6, 4]
    print('PASS: Q(i), zero overlap for (O,k), alternating triples 4, tops 1 and ranks 4,6,4. Jet ranks 2')


if __name__ == '__main__':
    main()
