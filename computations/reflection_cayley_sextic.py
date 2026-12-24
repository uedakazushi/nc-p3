"""The stable genus-two line and its meetings with two other loci.

Uses the same transvectants as the exceptional plane section.
"""
import sympy as sp

from exceptional_moduli import b, c, branch_sextic, invariants

a, A, z, x = sp.symbols('a A z x')


def sextic(w):
    return c*(b**2-4*c**2)*(b**3-3*b*c**2+w*c**3)


def values(f):
    return (*invariants(f), sp.discriminant(f.subs(b, 1), c))


def ratios(data):
    i, j, r, disc = data
    return tuple(sp.cancel(f/i**n) for n, f in zip((2, 3, 5), (j, r, disc)))


def stable():
    i, j, r, disc = (f.subs(a**2, A) for f in values(sextic(a)))
    assert i == -3343680
    assert j == -2579890176*(620*A-22001)
    assert r == -320979616137216*(100*A**2+756280*A-2763551)
    assert sp.expand(disc+432*(A-4)**3) == 0
    assert invariants(c*b**2*(b**3+c**3)) == (0, 0, -32097961613721600)
    return i, j, r, disc


def parameter(f):
    """Inverse on the stable image in fixed binary coordinates."""
    i, j, r = invariants(sp.sympify(f))
    if i == 0:
        if j == 0 and r != 0:
            return sp.oo
        raise ValueError('No parameter in this chart')
    return sp.cancel((22001-sp.Rational(138675, 32)*j/i**2)/620)


def compare():
    d = ratios(stable())
    e = tuple(f.subs(a**2, z) for f in ratios(values(branch_sextic(a, 1))))
    replacement, = sp.solve(d[0]-e[0], z)
    assert sp.cancel(replacement-8*(7936*A+147725)/149769) == 0
    reductions = []
    for first, other in zip(d[1:], e[1:]):
        num = sp.cancel(first-other.subs(z, replacement)).as_numer_denom()[0]
        f = sp.Poly(num, A, domain=sp.ZZ).primitive()[1]
        if f.LC() < 0:
            f = -f
        h = f.set_modulus(7)
        assert f.degree() == h.degree()
        reductions.append(h)
    f, g = reductions
    assert f.gcd(g).degree() == 0
    slopes = tuple(sp.limit(sp.cancel(u[1]/u[0]**2), y, sp.oo)
                   for u, y in ((d, A), (e, z)))
    assert slopes == (sp.Rational(645, 15376), -sp.Rational(10, 81))
    return f.as_expr(), g.as_expr(), slopes


def pair_products():
    """Test products of the pair equalities over all 15 partitions."""
    cubic = x**3-3*x+a
    factors = ((x-1)*(x+7), (x+1)*(x-7), 2*x**2+1, 3*x**2*(8+x**2))
    results = [sp.resultant(cubic, f, x) for f in factors]
    product = sp.prod(results)
    assert sp.expand(product-27*a**2*(a**2-4)*(a**2-322**2)
                     *(8*a**2+49)*(a**2+968)) == 0
    return tuple(sp.factor(f) for f in results)


if __name__ == '__main__':
    print('Stable:', tuple(sp.factor(f) for f in stable()))
    print('Exceptional comparison:', compare())
    print('Pairs:', pair_products())
