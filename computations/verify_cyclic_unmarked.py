"""Verify the field bounds, descent matrices and actual ordered relations."""
from itertools import product
from math import prod

from sympy import (Matrix, Poly, Rational, S, Symbol, diag, expand, eye, kronecker_product,
                   sqrt)

from cyclic_unmarked import (PHI, Z, _conjugates, _product, _red, models, norm_element,
                             rational_shifts, translation_degree)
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


if __name__ == '__main__':
    assert __debug__
    frame()
    local()
    for s, d in [(2, 4), (11, 1), (16, 1), (4, 2), (-1, 2), (Rational(-16, 9), 2), (19, 2)]:
        compare(s, d)
