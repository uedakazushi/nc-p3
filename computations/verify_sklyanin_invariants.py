"""Check ordered (2,2) invariants, the polynomial section and the rational period test."""

from sympy import Matrix, Rational, eye, expand, symbols

from sklyanin_invariants import INVERSE, Parameters, coefficients, parameters, section


def quadratic(g):
    a, b, c, d = g
    return Matrix([[a*a, 2*a*b, b*b], [a*c, a*d+b*c, b*d], [c*c, 2*c*d, d*d]])


def branch_coefficients(h):
    """Binary quartic obtained by eliminating the second variable."""
    a, b, c = h.T.tolist()
    return [sum(b[i]*b[j]-4*a[i]*c[j] for i in range(3) for j in range(3)
                if i+j == k) for k in range(5)]


def quartic(h):
    a, b, c, d, e = branch_coefficients(h)
    i = 12*a*e-3*b*d+c*c
    j = 72*a*c*e+9*b*c*d-27*a*d*d-27*b*b*e-2*c**3
    return i, j


def polynomial_identities():
    g = Matrix(2, 2, symbols('g:4'))
    s = quadratic(g)
    assert (s*INVERSE*s.T-g.det()**2*INVERSE).expand() == 0*eye(3)
    assert not expand(s.det()-g.det()**3)
    h = Matrix(3, 3, symbols('h:9'))
    a, u, v = coefficients(h)
    b = v*v-u**3-a*u
    for m in (h, h.T):
        i, j = quartic(m)
        assert not expand(i+3*a) and not expand(j+27*b)
    z = symbols('z')
    t = INVERSE*h*INVERSE*h.T
    assert not expand((z*eye(3)-t).det()-(z-u)**3-a*(z-u)+b)
    assert not expand(4*h.det()-v)
    print('Generic nine coefficients: characteristic polynomial, I and J for both projections')

    a, u, v, p, q, r = symbols('a u v p q r', nonzero=True)
    b = v*v-u**3-a*u
    h = section(a, u, v)
    assert all(not expand(x-y) for x, y in zip(coefficients(h), (a, u, v)))
    t = Matrix([[u, -a, -2*b], [Rational(1, 2), u, a/2], [0, -1, u]])
    assert (INVERSE*h*INVERSE*h.T-t).expand() == eye(3)*0
    f, = Matrix([[p*p, p, 1]])*h*Matrix([q*q, q, 1])
    y = (p-u)*q+v
    assert not expand(2*f*(p-u)-p**3-a*p-b+y**2)
    assert not expand(f.diff(q)+y)
    x = quadratic(Matrix.diag(r**2, r**-2))
    y = quadratic(Matrix.diag(r, r**-1))
    assert (x.T*section(a*r**8, u*r**4, v*r**6)*y-r**2*h).expand() == 0*eye(3)
    print('Polynomial section and oriented differential, determinant-one transformations')


def cases():
    values = [Parameters(4, 2, 4), Parameters(-1, 1, 0),
              Parameters(0, 0, 2), Parameters(1, 0, 0)]
    g, h = Matrix([[1, -2], [2, 1]]), Matrix([[3, -1], [4, 2]])
    multiplier = Rational(-3, 7)
    for d, p in enumerate(values, 1):
        assert d == p.symmetry
        assert p.rational_period == (2 if d == 1 else 1)
        m = section(p.a, p.u, p.v)
        assert parameters(m) == parameters(m.T) == p
        transformed = parameters(multiplier*quadratic(g).T*m*quadratic(h))
        ratio = multiplier*g.det()*h.det()
        assert transformed == p.scaled(ratio)
        assert transformed.key == p.key and transformed.rational_period == p.rational_period
        assert ratio in p.rational_scales(transformed)
        assert p.record()['geometric_graded_classes'] == [16, 14, 8, 13][d-1]
    assert values[0].halves_x(0) == (2,) and not values[0].halves_x(2)
    print('All four geometric stabilizer orders and rational periods 1 and 2')


def local_slices():
    for d, (r, s), count in [(2, (0, 1), 2), (3, (1, 2), 5), (4, (2, 3), 6)]:
        # x^d, y^d are in the ideal of positive-degree invariant monomials.
        invariants = [(i, j) for i in range(d+1) for j in range(d+1)
                      if i+j > 0 and (r*i+s*j) % d == 0]
        basis = [(i, j) for i in range(d) for j in range(d)
                 if not any(a <= i and b <= j for a, b in invariants)]
        assert len(basis) == count
        print('Special fibre length', d, len(basis), basis)


def boundary():
    d, z = symbols('d z')
    h = Matrix([[0, 0, 1], [0, -2*d, 0], [1, 0, 0]])
    t = INVERSE*h*INVERSE*h.T
    assert t == Matrix.diag(4, 4*d*d, 4)
    a, u, v = coefficients(h)
    assert not expand(4*a**3+27*(v**2-u**3-a*u)**2)
    assert not expand((z*eye(3)-t).det()-(z-4)**2*(z-4*d*d))
    h = Matrix.diag(0, 1, 0)
    assert INVERSE*h*INVERSE*h.T == h
    assert h.rank() == 1 and h*h == h
    print('Double graph, two transverse graphs, four rulings')


def edges():
    from sklyanin_edge import recognize
    from verify_sklyanin_edge import rational_edge, standard

    for rows, key, period in [(standard(), ('u', Rational(-3387, 1681), Rational(3888, 68921)), 1),
                              (standard(1, -1, 2), ('u', Rational(-219, 100), 0), 1),
                              (rational_edge(), ('u', 1, 2), 2)]:
        edge = recognize(rows)
        p = edge.parameters
        assert p.key == key and p.rational_period == period
        assert (p.v == 0) == (edge.opposite_rank == 6)
        assert p.killed_by_four == edge.four_torsion
        print('Rational edge:', p.key, 'period', period)
    assert p == Parameters(4, 2, 4).scaled(-2)


if __name__ == '__main__':
    assert __debug__
    polynomial_identities()
    cases()
    local_slices()
    boundary()
    edges()
