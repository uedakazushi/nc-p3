"""Verify the field bounds, descent matrices and actual ordered relations."""
from itertools import product
from math import prod

from sympy import (Matrix, Poly, Rational, S, Symbol, diag, expand, eye, kronecker_product,
                   sqrt)

from cyclic_unmarked import (PHI, Z, _conjugates, _exceptional_frame, _product, _red, _sigma,
                             models, norm_element, rational_shifts, translation_degree)
from verify_cyclic_five_double_point_as import relations


def frame():
    t = Symbol('t', nonzero=True)
    s = t**5
    p = diag(1, s, 1, 1)*eye(4)[[1, 2, 3, 0], :]
    change = diag(1, t**-1, t**-3, t**-2)
    m = diag(t**-3, t, t**-1, 1)*eye(4)[[1, 2, 3, 0], :]
    assert t*t*change*m*change.inv() == p
    assert p**4 == s*eye(4)
    iso = change*eye(4)[:, [0, 1, 3, 2]]
    r = relations(s)*kronecker_product(iso, iso).T
    # Each source row is homogeneous up to powers of t^5. Compare after normalization.
    a = r.rref()[0]
    for u in [2, 11, Rational(-16, 9)]:
        assert a.subs(t**5, u) == rational_shifts(u)[0].rref()[0]
    for row in r.tolist():
        x = Matrix(4, 4, row)
        assert x == x.T
        for i, q in enumerate([s, s, 1/s, 1]):
            assert x[i, i] == q*x[(i+2) % 4, (i+3) % 4]
    transformed = r*kronecker_product(p, p).T
    assert transformed.rref()[0] == r.rref()[0]
    # The scaled coefficients of q_i in a fixed basis form one Galois orbit.
    a = [Symbol('a'+str(i), nonzero=True) for i in range(4)]
    s = prod(a)
    b = [S.One, a[0], a[0]*a[1]/s, a[0]*a[1]*a[2]/s]
    for i, q in enumerate([s, s, 1/s, 1]):
        assert q*b[(i+2) % 4]*b[(i+3) % 4]/b[i]**2 == a[i]*a[(i+1) % 4]/a[(i+3) % 4]
    print('Change of frame, rational quarter-turn and all four conjugates')


def local():
    # Six diagonal entries over Q_2 after minimising the parity of the valuations.
    for n in range(3, 7):
        for units in product([1, 3], repeat=n):
            good = False
            for odd in product([0, 1], repeat=n):
                if not 0 < sum(odd) < n:
                    continue
                start = sum(a*b for a, b in zip(units, odd, strict=True))
                if start % 4 == 0 or n < 6 and start % 4 == 2:
                    good = True
                    break
            assert good
    print('All unit residue patterns in dimension six at two')


def compare(s, degree):
    s = S(s)
    data = models(s)
    item = data['translation']
    p = Poly.from_list(list(map(Rational, reversed(item['polynomial']))), Z)
    assert item['degree'] == p.degree() == translation_degree(s) == degree
    root = {1: S.One, 2: sqrt(-p.nth(0)), 4: Z}[degree]
    assert p.is_irreducible

    def read(coeffs):
        assert len(coeffs) == degree
        return sum(Rational(q)*root**j for j, q in enumerate(coeffs))

    rows = Matrix([[read(x) for x in row] for row in item['rows']])
    powers = [1, 2, 4, 3]
    if degree == 4:
        assert p.as_expr() == PHI.as_expr()
        # A nonzero column minor remains nonzero modulo Phi.
        pivots = rows.subs(Z, 1).rref()[1]
        assert len(pivots) == 6 and _red(rows[:, pivots].det())
        change = eye(4)
    else:
        assert rows.to_DM(extension=True).rank() == 6
        alpha = sum(read(x)*Z**j for j, x in enumerate(item['norm_witness']))
        a, b, c, f = _conjugates(alpha)
        assert _product(a, b, c, f) == s
        vals = [S.One, a, _product(a, b)/s, _product(a, b, c)/s]
        change = Matrix(4, 4, lambda i, j: _red(vals[i]*Z**(powers[i]*j)))
    h = diag(*[Z**j for j in powers])
    for row in rows.tolist():
        x = (change*Matrix(4, 4, row)*(h*change).T).applyfunc(_red)
        assert x == x.T
        for i, t in enumerate([s, s, 1/s, 1]):
            assert not expand(x[i, i]-t*x[(i+2) % 4, (i+3) % 4])
    p0 = diag(1, s, 1, 1)*eye(4)[[1, 2, 3, 0], :]
    shifts = [Matrix(m).applyfunc(Rational) for m in data['shifts']]
    for j, r in enumerate(shifts):
        assert r*kronecker_product(eye(4), p0**j).T == shifts[0]
    print('Verified six-plane', s, 'over', p.as_expr(), flush=True)


def _negative():
    # One row of a basis in Q(sqrt(-3), zeta). The other rows are sigma conjugates.
    delta = sqrt(-3)
    u, xi, eta = Z**2+Z**3, Z**2-Z**3, Z-Z**4
    ell = [1, (3*xi-delta*(2+u))/2, (1+3*u-delta*eta)/4, (-3*eta+delta*(u-1))/4]
    t = -2-u+delta*(2*eta-xi)/3
    b = Matrix([_conjugates(S(x)) for x in ell]).T
    assert not _red(b.det(method='domain-ge')-45*(1+2*u)/2)
    assert not _red(t*_sigma(t, 2)-4*u/3)
    assert _product(*_conjugates(t)) == Rational(-16, 9)
    return b, _conjugates(t)


def _positive():
    b = Matrix(4, 4, lambda j, i: Z**(j*2**i))
    assert _red(b.det())
    return b, [-2]*4


def exceptional(s):
    # Compare the new rational planes with the geometric cyclic quadrics.
    s = S(s)
    r, x, w = _exceptional_frame(s)
    assert r.rank() == 6
    if s == 16:
        b, ts = _positive()
        # Apply the adjugate. The missing common scalar does not affect the six-plane.
        b = b.adjugate().applyfunc(_red)
    else:
        b, ts = _negative()
    assert _product(*ts) == s
    for row in r.tolist():
        m = (b*Matrix(4, 4, row)*b.T).applyfunc(_red)
        assert m == m.T
        for i, t in enumerate(ts):
            assert not _red(m[i, i]-t*m[(i+2) % 4, (i+3) % 4])
    assert x**2 == (1 if s == 16 else -3)*eye(4)
    assert w**3 == eye(4) and x*w == w*x
    data = models(s)
    assert data['group'] == 'S5' and sorted(data['extra']) == ['2', '3', '3,2']
    for key, g, order in [('2', x, 2), ('3', w, 3), ('3,2', x*w, 6)]:
        assert all(g**j != (g**j)[0, 0]*eye(4) for j in range(1, order))
        assert g**order == (g**order)[0, 0]*eye(4)
        assert (r*kronecker_product(g, g).T).rref()[0] == r.rref()[0]
        rows = Matrix(data['extra'][key]).applyfunc(Rational)
        assert rows*kronecker_product(eye(4), g).T == r
    print('Rational exceptional models', s, 'for cycle types 2, 3 and (3,2)', flush=True)


if __name__ == '__main__':
    assert __debug__
    frame()
    local()
    for s, d in [(2, 4), (11, 1), (16, 1), (4, 2), (-1, 2), (Rational(-16, 9), 2), (19, 2)]:
        compare(s, d)
    for s in [16, Rational(-16, 9)]:
        exceptional(s)
