"""Plane minors over Q(i) for the ribbon on a smooth conic."""
from itertools import combinations
import sympy as sp


u, v = sp.symbols('u v')
X, Y, H = sp.symbols('X Y H')


def coeffs(form, d):
    return [sp.expand(form).coeff(u, d-j).coeff(v, j) for j in range(d+1)]


def column(pair):
    a, b = pair
    return sp.Matrix(coeffs(a, 4)+coeffs(b, 2))


def product(a, c, b, d):
    return column((a*b, c*b+d*a+sp.diff(a, u)*sp.diff(b, v)-sp.diff(a, v)*sp.diff(b, u)))


def plane_gcd(line, s):
    # line vanishes at p. A_p and B_p have basis u*line, v*line, H.
    a = (X*u+Y*v)*line
    m = sp.Matrix.hstack(product(a, H, u*line, 0), product(a, H, v*line, 0),
                         product(a, H, 0*u, 1), column(s))
    # Appending s instead of passing to the quotient has the same determinantal ideal.
    g = sp.Poly(0, X, Y, H, extension=sp.I)
    for rows in combinations(range(8), 4):
        g = g.gcd(sp.Poly(m.extract(rows, range(4)).det(), X, Y, H, extension=sp.I))
        if not g.is_zero and g.total_degree() == 0:
            break
    assert not g.is_zero
    return g.monic()


def test(pencil, data):
    (a, c), (b, d) = pencil
    assert sp.gcd(a, b) == 1
    r = sp.diff(a, u)*sp.diff(b, v)-sp.diff(a, v)*sp.diff(b, u)
    for line, order, pair, expected in data:
        f, g = pair
        assert column((a, c)).row_join(column((b, d))).row_join(column(pair)).rank() == 2
        assert sp.rem(f, line**2, u if line.has(u) else v) == 0
        assert sp.rem(g, line, u if line.has(u) else v) == 0
        r = sp.cancel(r/line**order, extension=sp.I)
        actual = plane_gcd(line, pair)
        assert actual == sp.Poly(expected, X, Y, H, extension=sp.I).monic(), actual
    assert r != 0 and not r.free_symbols
    print('ramification checked:', len(data), 'points')


def verify():
    test(((u**4, u**2), (v**4, 2*v**2)),
         [(u, 3, (u**4, u**2), Y), (v, 3, (v**4, 2*v**2), X)])
    # Replacing the first nilpotent coefficient by u*v removes the first line.
    test(((u**4, u*v), (v**4, 0)),
         [(u, 3, (u**4, u*v), 1), (v, 3, (v**4, 0), X)])
    test(((u**4, u*v), (v**4, u*v)),
         [(u, 3, (u**4, u*v), 1), (v, 3, (v**4, u*v), 1)])
    data = [(u, 1, (u*u*v*v, 0), X), (v, 1, (u*u*v*v, 0), Y)]
    for z in (1, -1, sp.I, -sp.I):
        data.append((u-z*v, 1, ((u*u-z*z*v*v)**2, 0), Y-z*X))
    test(((u**4+v**4, 0), (u*u*v*v, 0)), data)
    print('PASS: zero through three distinct lines')


def normalizer():
    # det-normalized polynomial actions on Sym^2, Sym^4.
    # Generators z -> i*z and z -> (z+1)/(z-1), z=u/v.
    from collections import Counter

    def action(a, b, degree):
        det = sp.diff(a, u)*sp.diff(b, v)-sp.diff(a, v)*sp.diff(b, u)
        return sp.ImmutableMatrix.hstack(*[
            sp.ImmutableMatrix(coeffs(a**(degree-j)*b**j/det**(degree//2), degree))
            for j in range(degree+1)])

    def matrices(a, b):
        m = action(a, b, 4)
        vectors = sp.Matrix.hstack(m[:, 0]+m[:, 4], m[:, 2])
        assert vectors[0, :] == vectors[4, :]
        assert vectors[1, :].is_zero_matrix and vectors[3, :].is_zero_matrix
        return sp.ImmutableMatrix(sp.diag(action(a, b, 2), -1)), vectors.extract([0, 2], [0, 1])

    gens = [matrices(sp.I*u, v), matrices(u+v, u-v)]
    # Keep the ordered actions trivial on the nilpotent slot.
    flip = sp.ImmutableMatrix(sp.diag(1, 1, 1, -1))
    gens = [(m*flip, w) for m, w in gens]
    group = {sp.ImmutableMatrix.eye(4): sp.ImmutableMatrix.eye(2)}
    stack = list(group)
    while stack:
        x = stack.pop()
        for m, w in gens:
            y, z = m*x, w*group[x]
            if y not in group:
                group[y] = z
                stack.append(y)
            assert len(group) <= 24 and group[y] == z
    assert len(group) == 24
    orbits = {frozenset(h*x*h.inv() for h in group) for x in group}
    t = sp.Symbol('t')
    results = Counter()
    for orbit in orbits:
        spectra = set()
        for x in orbit:
            f = x*flip
            nu = group[x].det()*(f.inv()**4)
            spectra.add(sp.factor(nu.charpoly(t).as_expr()))
        assert len(spectra) == 1
        results[spectra.pop()] += 1
    assert results == Counter({(t-1)**4: 2, (t+1)**4: 2, (t-1)**2*(t**2+t+1): 1})
    print('PASS: 24 actions, five conjugacy classes, three spectra')


if __name__ == '__main__':
    verify()
    normalizer()
