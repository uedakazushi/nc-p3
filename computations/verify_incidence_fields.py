"""Rational tensors in exact support and period strata, sections/incidence_fields.tex.

Here B, W, C, D, M, T encode O_8, Q_30, Q_{4,2}, Bi_7, H_6, X_6 respectively.
Juxtaposed letters specify simultaneous membership.
"""
from __future__ import annotations

from sympy import Matrix, Poly, QQ, Rational, cancel, expand, symbols, zeros

from component_charts import tangent_and_orbit
from finite_rank_recognition import recognize
from negative_descent import _gram, describe
from septic_rational import Septic, alternating_window
from split_representatives import describe as split_info, representative
from verify_cyclic_five_double_point_as import relations


def pencil(period):
    """Return a BW window from the product of two complete linear systems."""
    if period not in (1, 2):
        raise ValueError('The two pencils have periods 1 and 2')
    x, y = symbols('x y')
    f = x**3 - x**2 + x
    basis = (1, x, x**2, x**3, x**4, y, x*y, x*x*y)
    if period == 2:
        branch = Poly(f.diff(x)**2 - 64*x**6*f, x)
        assert branch.gcd(branch.diff()).degree() == 0

    def col(h):
        reduced = cancel(expand(cancel(h)).subs(y**2, f))
        poly = Poly(reduced, x, y, domain=QQ)
        vector = Matrix([poly.coeff_monomial(b) for b in basis])
        assert expand(reduced - vector.dot(Matrix(basis))) == 0
        return vector

    left = (1, x, y, (y+1)/(x-1))
    right = (1, x, y, (y-1)/(x-1))
    mult = Matrix.hstack(*(col((x-1)*a*b) for a in left for b in right))
    kernel = Matrix.hstack(col(1), col(x**4 if period == 1 else x**4+y))
    edge = mult.T*Matrix.hstack(*kernel.T.nullspace())
    assert mult.rank() == 8 and edge.rank() == 6
    return alternating_window(edge)


def negative():
    """Closed negative-exchange points with projective stabilizer of order four."""
    rows = [('C', 1, 1, 1, -1, 2, Rational(3, 8), -17),
            ('C', 2, 1, 1, 0, 1, Rational(1, 8), -3),
            ('CW', 1, 9, 1, -9, 5, 13, 0),
            ('CW', 2, 2, 2, 3, 5, 2, 0)]
    for label, period, p, q, r, t, det, h in rows:
        z = 2
        vals = (Rational(p+q, 2), Rational(r+t, 2*z),
                Rational(r-t, 2), Rational(p-q, 2), Rational(z))
        a, b, c, d, _ = vals
        assert a*d-b*c == det and det != 0
        assert p*q*t != 0 and t*t+z*q*q != 0
        assert 4*z*p*r+(z+1)*(z*(p*p-q*q)+r*r-t*t) == h
        assert (h == 0) == ('W' in label)
        assert ((p+r)*(z*p+r) == 0) == (period == 1)
        info = describe(vals)
        assert info['regular'] and info['walsh'] == ('W' in label)
        assert info['geometric_period'] == period
        yield label, period, _gram(vals)


def cyclic_walsh():
    """Third example of the sixth-diagonal chart in its cyclic frame."""
    p = Matrix([1, 2])
    h = Matrix([[2, Rational(-1, 2)], [Rational(2, 9), Rational(8, 9)]])
    b = h*h.T
    g, j = b.diagonal()
    u = -(j*j-1)/(g*g-1)
    q = p*(g+j/u)/5
    assert h*p == p and h*q == q and g*g+j*j/u == 1+1/u
    w = zeros(16)
    seen = {}

    def put(word, value):
        for _ in range(4):
            assert seen.setdefault(word, value) == value
            w[int(word, 4)] = value
            word = word[1:]+word[:1]

    put('0000', 1)
    put('1111', u)
    put('2323', 1+1/u)
    put('2233', q.dot(p))
    for i, x in enumerate('01'):
        put(x+'222', p[i])
        put(x+'333', q[i])
        for k, y in enumerate('01'):
            put(x+y+'23', int(i == k))
            put(x+y+'32', b[i, k])
            put(x+'2'+y+'3', h[k, i])
    return w


def sparse(groups):
    """Read nonzero coefficients grouped by value, with four base-four digits."""
    w = zeros(16)
    for value, words in groups.items():
        for word in words.split():
            assert len(word) == 4 and not w[int(word, 4)]
            w[int(word, 4)] = value
    return w


def finite():
    # Specialize the free slots in single-direction.md and two-base-directions.md.
    yield 'B', 1, alternating_window(relations(2).T)
    yield 'B', 2, sparse({
        -1: '0113 0303 0311 1023 1031 1032 1103 1130 1230 1301 1320 '
            '2013 2031 2130 2310 3011 3012 3021 3110 3120 3210',
        1: '0123 0131 0132 0213 0231 0312 0321 1013 1203 1302 1310 '
           '2103 2223 2232 2301 2322 3030 3101 3102 3201 3222',
        2: '1112 1121 1211 2111 2123 2132 2231 2321 3122 3221',
        4: '2131 3121'})
    yield 'W', 1, cyclic_walsh()
    yield 'W', 2, sparse({
        -1: '0123 0312 1032 1113 1131 1203 1230 1320 2013 '
            '2031 2130 2232 2301 2322 3012 3021 3120 3210',
        1: '0132 0213 0231 0303 0321 1023 1302 1311 '
           '2103 2223 2310 3030 3102 3111 3201 3222',
        2: '1212 2121'})
    for period in (1, 2):
        yield 'BW', period, pencil(period)


def septic_and_split():
    for period, coords in [(1, (0, 1, -1, 0)), (2, (1, 1, 2, 1, 1))]:
        example = Septic.chart(coords)
        assert example.period() == example.period(rational=True) == period
        w = example.window()
        assert tangent_and_orbit(w) == (65, 60)
        yield 'D', period, w
    for label, name, value, period in [('DM', 'mixed', -2, 1), ('MT', 'mixed', 2, 1),
                                       ('M', 'mixed', 0, 1), ('T', 'jordan', None, 1),
                                       ('T', 'extra', 2, 2)]:
        assert split_info(name, value)['geometric_period'] == period
        yield label, period, representative(name, value, window=True)


def verify():
    keys = set()
    for chart in (finite, negative, septic_and_split):
        for label, period, w in chart():
            key = label, period
            assert key not in keys
            keys.add(key)
            assert all(x.is_Rational for x in w)
            if chart is finite:
                assert recognize(w) == list(label), key
            else:
                assert recognize(w, as_only=True) is True, key
            print(label, period, 'OK', flush=True)
    assert len(keys) == 17


if __name__ == '__main__':
    verify()
