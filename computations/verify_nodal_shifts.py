"""Test both normalization actions against all four cuts over the parameter ring."""
from sympy import Poly, Matrix, Rational, cancel, fraction, kronecker_product, rem

from nodal_shifts import Z, compare, equation, matrices, parameters, rotated
from verify_nodal_quartic_orbits import D as E, b as B, c as C, cut, frame, pivots


def identities():
    m = cut(1, B, C, B**2/E-C**2, E)
    for shift in range(4):
        p, q = [x/Z**2 for x in rotated((E, B, C), shift)]
        for reverse in (False, True):
            d, b, c = (1/E, q/E**2, p/E**2) if reverse else (E, p, q)
            g, h = matrices(d, E, shift, reverse)
            # R^t has identity pivot rows, so test membership of every
            # column of the cut after moving back to the source coordinates.
            a = kronecker_product(g.inv(), h.inv())*m
            diff = a-frame(d, b, c).T*a[list(pivots), :]
            modulus = Z**4-E**shift
            for x in diff:
                num, den = fraction(cancel(x))
                assert Poly(den, E, Z, B, C).is_monomial and not den.has(B, C)
                assert not rem(num, modulus, Z)
            print('All columns', shift, 'exchange' if reverse else 'preserve', flush=True)
        m = Matrix(16, 16, lambda i, j: m[4*(j % 4)+i//4, 4*(i % 4)+j//4])


def fields():
    a = (4, 1, 3)
    b = (4, 6, Rational(1, 2))
    for v in (b, (Rational(1, 4), Rational(1, 32), Rational(3, 8))):
        ans = compare(a, v)
        assert ans['matching_shifts'] == [1, 3] and not ans['rational_shifts']
        assert [r['count'] for r in ans['charts']] == [2, 2]
    for args, p, r in [((4, 0, 0), 1, 2), ((2, 0, 0), 1, 4),
                       ((16, 0, 0), 1, 1), ((-1, 0, 0), 1, 2),
                       ((4, 2, 1), 1, 2), ((-1, 2, 2), 2, 4),
                       ((-1, 2, -2), 2, 2)]:
        ans = compare(args)
        assert (ans['minimum_period'], ans['rational_period']) == (p, r)
        print('Periods', args, p, r, flush=True)
        if args == (-1, 0, 0):
            assert len(ans['charts']) == 8 and all(r['count'] == 4 for r in ans['charts'])
    for d, expected in ((2, [4]), (4, [2, 2]), (16, [1, 1, 2])):
        t = parameters((d, 0, 0))
        f = equation(t, t, 1, False)
        assert sorted(g.degree() for g, _ in f.factor_list()[1]) == expected


if __name__ == '__main__':
    assert __debug__
    identities()
    fields()
