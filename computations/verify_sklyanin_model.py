"""Check the polynomial model, the nodal and cuspidal limits and both orientations."""
from sympy import (Matrix, Rational, diag, expand, eye, factor, kronecker_product,
                   rem, symbols)

from sklyanin_model import Model, relations


def vanish(m):
    assert all(not factor(x) for x in m)


def product(x, y):
    return kronecker_product(x, y)


def equations():
    a, u, v, p, q, r, e = symbols('a u v p q r e')
    g, y = u*u+a, (p-u)*q+v
    f = p**3+a*p+v**2-u**3-a*u
    h = p**2+u*p+g-(p-u)*q**2-2*v*q
    first, second = relations(a, u, v)
    assert first[:, [4, 8, 10, 7, 15, 11]].det() == 1
    left = Matrix([1, p, y, p*p])
    right = Matrix([1, p, q, q*q])
    for x in first*product(left, right):
        assert not rem(x, h, p)
    # The second point moves by t, the secant has slope q.
    pp = q**2-u-p
    yy = -(pp-u)*q-v
    for x in second*product(right, Matrix([1, pp, yy, pp*pp])):
        assert not rem(x, h, p)
    assert not rem(yy**2-f.subs(p, pp), h, p)
    for m in (first, second):
        assert m.rank() == 6
    # The nontrivial vertex with r fixed. Clear the denominator u-r.
    ar = v*v/(u-r)-u*u-u*r-r*r
    pair = product(Matrix([1, r, 0, -2*r*r-a]), Matrix([1, r, v/(u-r), 2*r+u]))
    vanish((first*pair).subs(a, ar))
    vanish(first[:, 9])
    vanish(first.subs(v, 0)*product(Matrix([1, u, 0, -2*u*u-a]), eye(4)[:, 2]))
    # The singular marking has a pure tensor in the relation space.
    pure = product(Matrix([u*u, -2*u, 0, 1]), Matrix([-2*u, -1, 0, 1]))
    vanish((first[4, :]-u*first[3, :]+2*u**2*first[0, :]).subs({v: 0, a: -3*u*u})-pure.T)
    # Keep the normal parameter e, without restricting to the reduced curve.
    pair = product(Matrix([1, p, y, p*p-(p-u)*e]), Matrix([1, p, q, q*q+e]))
    values = first*pair
    vanish(values-Matrix([0, 0, -h, -h, -p*h-(p-u)*e*(e+q*q-2*p-u), 2*y*e-q*h]))
    assert not expand(v*v-(3*p*p+a+(2*p+u)*(u-p))*(u-p)-f)
    print('Both orientations, vertex pairs, pure tensor obstruction and local equations')


def change_to_node():
    r, k, s = symbols('r k s', nonzero=True)
    delta, u = k*k-3*r, k*k-2*r
    first, second = relations(-3*r*r, u, k*delta)
    left = Matrix([[1, 0, 0, 0], [r, 1, 0, 0], [0, 0, 1, 0], [r*r, 2*r, 0, 1]])
    right = Matrix([[1, 0, 0, 0], [r, 1, 0, 0], [k, 0, 1, 0], [k*k, 0, 2*k, 1]])
    f = Matrix(first*product(left, right))
    f[2, :] -= k*f[1, :]+(k**2-r)*f[0, :]
    f[3, :] -= k**2*f[0, :]
    f[4, :] -= r*f[3, :]+r**2*f[0, :]
    f[5, :] += -k**2*f[1, :]-2*k*f[2, :]+k*f[3, :]
    w = eye(16)
    A, B, C, D = (w[4*i:4*i+4, :] for i in range(4))
    expected = Matrix.vstack(B[0, :]-A[1, :],
                             C[0, :]-k*B[0, :]+delta*A[2, :]-B[2, :],
                             C[2, :]+k*B[2, :]-B[1, :],
                             B[3, :]-delta*A[3, :]-2*B[1, :]+2*k*B[2, :]+D[0, :],
                             D[3, :]-D[1, :]+2*k*D[2, :]-delta*B[3, :],
                             C[3, :]-D[2, :]+k*B[3, :])
    vanish(f-expected)
    # Check the substitution defining the reverse orientation as well.
    j = eye(4)
    j[1, :] = Matrix([[-u, -1, 0, 1]])
    jj = right.inv()*j*right
    vanish(jj-Matrix([[1, 0, 0, 0], [0, -1, 2*k, 1], [0, 0, 1, 0], [0, 0, 0, 1]]))
    assert second.rank() == 6
    weights = diag(1, s**2, s**2, s**3)
    scale = diag(*(s**-i for i in (2, 2, 4, 3, 5, 5)))
    f0 = (scale*f*product(weights, weights)).expand().subs(s, 0)
    j0 = (weights.inv()*jj*weights).expand().subs(s, 0)
    t = Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, k/delta, -1/delta, 0], [0, 0, 0, 1/delta]])
    f1 = f0*product(eye(4), t)
    theta = symbols('theta', nonzero=True)
    h = Matrix([[1, 0, 0, 0], [0, 1/(2*theta), -1/(2*theta), 0],
                [0, Rational(1, 2), Rational(1, 2), 0], [0, 0, 0, 1]])
    f2 = (f1*product(h, h)).subs(r, theta**2/3)
    xi = (k-theta)/(k+theta)
    pivot = f2[:, [1, 2, 3, 6, 13, 14]]
    assert factor(pivot.det()) == 1/(8*theta**3*(k-theta)**2*(k+theta))
    vanish(f2-pivot*quantum(xi))
    sigma = Matrix([[1, 0, 0, 0], [0, 0, -1, 0], [0, -1, 0, 0], [0, 0, 0, 1]])
    vanish((h.inv()*t.inv()*j0*t*h).subs(r, theta**2/3)-sigma*diag(1, xi, 1/xi, 1))
    vanish(h.inv()*diag(1, 1, -1, 1)*h-sigma)
    # Cusp. Choose a basis before taking the second initial forms.
    cusp = Matrix(f1.subs(r, 0))
    cusp[1, :] += k*cusp[0, :]
    cusp[4, :] += 2*k*cusp[5, :]
    cusp[5, :] = cusp[4, :]-k*cusp[5, :]
    transform = diag(1, 1, s, 1)
    cusp = (diag(1, 1/s, 1/s, 1, 1, 1/s)*cusp*product(transform, transform)).expand().subs(s, 0)
    vanish((transform.inv()*t.inv()*j0*t*transform).subs(r, 0).expand().subs(s, 0)-diag(1, 1, -1, 1))
    pivot = cusp[:, [1, 2, 3, 6, 13, 14]]
    assert factor(pivot.det()) != 0
    vanish(cusp-pivot*quantum(1))
    print('Simultaneous initial relations at a node and a cusp')


def quantum(q):
    w = eye(16)
    q = Rational(1) if q == 1 else q
    pairs = [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 2, q), (3, 1, 1/q), (3, 2, q)]
    return Matrix.vstack(*(w[4*i+j, :]-c*w[4*j+i, :] for i, j, c in pairs))


def inputs():
    return [((4, 2, 4), 2), ((1, 1, 0), 1), ((0, 0, 2), 1), ((1, 0, 0), 1),
            ((-3, 2, 2), 1), ((-3, 7, 18), 2), ((-3, -2, 0), 1), ((0, 1, 1), 1)]


def cases():
    from edge_comparison import _dimension, _inner
    from edge_completion import complete
    from sklyanin_edge import recognize
    for args, period in inputs():
        model = Model(*args)
        first, second = model.edges
        assert model.rational_period == period
        assert model.geometric_key == Model.from_quotient(*model.quotient).geometric_key
        for x, y in ((first, second), (second, first)):
            assert product(x, eye(4)).col_join(product(eye(4), y)).rank() == 44
            assert _dimension(_inner(x)) == 30
            if model.kind == 'smooth':
                p = recognize(x).parameters
                assert p.key == model.geometric_key and p.rational_period == period
            assert complete(x)['geometric_as']
        print(args, model.kind, model.quotient, 'both AS edges, rational period', period, flush=True)
    for q in [(0, 0, 0), (-3, 1, 0)]:
        assert not complete(relations(*q)[0])['geometric_as']
    print('Both singular markings excluded')


if __name__ == '__main__':
    assert __debug__
    equations()
    change_to_node()
    cases()
