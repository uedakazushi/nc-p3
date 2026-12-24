"""Exact identities and class fields for the stable digon and quadrilateral."""
from __future__ import annotations

import argparse
from itertools import product

from sympy import I, Matrix, S, cancel, diag, eye, factor, kronecker_product, symbols

from edge_polygon_forms import polygon_forms
from verify_edge_adjoint import polygon


def zero(*values):
    for x in values:
        if isinstance(x, Matrix):
            zero(*x)
        else:
            assert not cancel(x), factor(x)


def proportional(a, b):
    i = next(i for i, x in enumerate(b) if x != 0)
    assert cancel(a[i])
    zero(a*b[i]-b*a[i])


def swap(r):
    return r[:, [4*j+i for i in range(4) for j in range(4)]]


def act(r, g, h):
    return r*kronecker_product(g, h).T


def relations(d, a, m, b, c):
    """Interpolate the displayed equations with both parameters homogeneous in b,c."""
    r = polygon(d, m, 0)
    r[5, :] = b*r[5, :]+c*polygon(d, m, None)[5, :]
    for i, j in product((0, 4), (5, 15)):
        r[i, j] *= a
    return r


def contains(r, d, a, m, b, c):
    """The ten linear equations defining the six-plane, including b=0."""
    for row in r.tolist():
        X, Y, A, R, U, H, T, C, B, V, Z, L, Q, F, J, W = row
        zero(X, Z, H+a*(A+B), W+a*(A+d*d*B), Y+U, L+J, R+d*d*Q,
             T+V, C-d*F-m*(A-d*B), b*(R+d*T)-c*(Y-L/d))


def minors(forms, d):
    x, y, z, w = symbols('x y z w')
    v = Matrix([x, y, z, w])
    choices = [('023', '123', {}), ('023', '012', {y: 0}),
               ('012', '012', {w: 0}), ('123', '023', {y: 0, w: 0})]
    for side in (False, True):
        a = Matrix.hstack(*[(f.T if side else f)*v for f in forms])
        targets = ([2*y*w**2, -d*x*w**2, -d*y**2*z, -2*d*x*z**2] if side else
                   [2*d*y*w**2, d*x*w**2, d*y**2*z, -2*x*z**2])
        for (rows, cols, sub), target in zip(choices, targets, strict=True):
            minor = a.extract(list(map(int, rows)), list(map(int, cols))).det()
            zero(minor.subs(sub)-target)


def blocks():
    d, a, m, b, c = symbols('d a m b c')
    H = Matrix([[1, 0, 1, 0], [0, 1, 0, 1], [1, 0, -1, 0], [0, 1, 0, -1]])
    D = diag(1, 1, 1/d, 1/d)
    J = D*H
    G = diag(1, 1, 1, -1)
    B = eye(4)[:, [0, 3, 2, 1]]
    L = D.inv()*B*D
    zero(G*H-H*B, G*J.T-J.T*L)
    R = relations(d, a, m, b, c)
    contains(R, d, a, m, b, c)
    P = Matrix([[1, 0], [-a*(d+1), 1], [-1, 0], [-a*(d+1), -1]])
    Q = Matrix([[d, 1], [-d, -1/d], [d, -1], [-d, 1/d]])
    u, v, p, q = -1, a*(1-d)-m, 1, a*(1-d)+m
    s, t, r, l = d*b-c, -d*b-c/d, d*b+c, -d*b+c/d
    x, y = Matrix([u, -v, p, -q]), Matrix([s, -t, r, -l])
    colors = [0, 0, 1, 1, 2, 3]
    targets = [P[:, 0], P[:, 1], Q[:, 0], Q[:, 1], x, -y]
    mu = Matrix(4, 4, lambda i, j: (-1)**((i//2)*(j % 2)))
    forms = []
    for row, color, target in zip(R.tolist(), colors, targets, strict=True):
        f = (H*Matrix(4, 4, row)*J*d/2).applyfunc(cancel)
        g = f.multiply_elementwise(mu)*G
        forms.append(g)
        for i, j in product(range(4), repeat=2):
            zero(g[i, i ^ j]-(target[i] if color == j else 0))
        # The basis sign on W now multiplies rows, not columns.
        zero(G*g.T.multiply_elementwise(mu)-(-1)**((color//2)*(color % 2))*G*f.T*G)
    minors(forms[:4], d)

    T = Matrix([[-1, 0], [-2*a*(d+1), -1]])
    U = Matrix([[p*s, -u*l], [-v*r, q*t]])
    V = Matrix([[u*r, -p*t], [-q*s, v*l]])
    delta = a*(d**3*b*b-c*c)+d*m*b*c
    zero(U.det()-2*(d-1)*delta/d, V.det()+U.det())
    M = (T.inv()*V).row_join(U).col_join(V.row_join(T*U))
    zero(P[2:, :]-T*P[:2, :], M[:, 2:].T-Q[2:, :]*Q[:2, :].inv()*M[:, :2].T)
    cuts = [M, M.T, x*y.T, y*x.T]

    def word(i, j, k, h):
        return S.Zero if i ^ j ^ k ^ h != 1 else cuts[i ^ j][i, k]

    for i, j, k, h in product(range(4), repeat=4):
        z = word(i, j, k, h)
        zero(z-word(k, j, i, h), z-word(i, h, k, j))
    for j, h in product(range(4), repeat=2):
        z = word(0, j, 0, h)
        zero(z-word(2, j, 2, h), z-((r if j < 2 else -s) if j ^ h == 1 else 0))
    print('Both exchanges, reducible opposite kernel, all thick minors and alternation')

    z = symbols('z')
    h, k, k1 = z*(d+1), -d**2*b-c*z, -d**2*b*z-c
    f, g = a*(1-z*z/d)+m*z/d, a*(1-d*z*z)-m*z
    zero(k*(k1+d*b*h)*g-k1*(k+c*h)*f-h*(z*z-1)*delta)
    for e in (-1, 1):
        left = Matrix([[1, 0], [0, 1], [e, 0], [0, e]])
        right = Matrix([[1, 0], [0, 1], [-e/d, 0], [0, -e/d]])
        values = [left.T*Matrix(4, 4, row)*right*d/2 for row in R.tolist()]
        zero(*values[:4], values[4]+e*diag(1, e*a*(d-1)+m),
             values[5]-Matrix([[0, d*b-e*c], [-d*b-e*c/d, 0]]))
    print('Elimination and two residual pairs of lines')


def transformations(a):
    t, m, b, c = symbols('t m b c')
    if not a:
        m = S.One
    d = -t*t
    D = diag(1, 1, 1/d, 1/d)
    B = eye(4)[:, [0, 3, 2, 1]]
    L = D.inv()*B*D
    E = diag(1, -1, 1, -1)
    K = eye(4)[:, [1, 2, 3, 0]]
    C = K**2
    C1 = D**-2*C
    r = relations(d, a, m, b, c)
    for g, h in [(E, E), (C, C1)]:
        contains(act(r, g, h), d, a, m, b, c)
        zero(B*g*B-g, L*h*L-h)
    j = eye(4) if a else diag(1, t, 1, t)
    contains(act(r, j*B, j*diag(d**2, 1, 1, 1)*B), 1/d, a, -m/d if a else 1, c, b)
    if a:
        f = diag(I, 1, -I, -1)
        contains(act(r, f, f), d, 1, -m, b, -c)
        zero(f**2+E, B*f*B-E*f, L*f*L-E*f, C*f+f*C, C1*f+f*C1)
        U = diag(1, t, -d, -d*t)
        Z, bb, cc = E, c, -d**3*b
    else:
        U = diag(1, 1, -d, -d)*K
        Z, bb, cc = C*E, b, c
        for sign in (1, -1):
            g = diag(1, 1/t, sign, sign/t)*K
            h = diag(1, d*d, d*d, d*d)*g
            contains(act(r, g, h), d, a, m, c, -sign*d**3*b)
            tau = eye(4) if sign == 1 else E
            proportional(g*g, tau*C)
            proportional(h*h, tau*C1)
            proportional(U.inv()*h*U, tau*g)
            zero(g*E+E*g, h*E+E*h, g.subs(t, -t)-E*g, h.subs(t, -t)-E*h)
            if sign == -1:
                for x in [g, E*g, C*g, E*C*g]:
                    proportional(x*x.subs(t, -t), C)
    proportional(U.inv()*E*U, E)
    proportional(U.inv()*C1*U, C)
    contains(swap(act(r, L.inv()*U, B.inv()*Z.inv()*U.inv())), d, a, m, bb, cc)
    print('Digon' if a else 'Four-gon', 'generators, change of slope, shift and squares')


def descent():
    r, w = symbols('r w')
    t, d = I*r, r**2
    k = eye(4)[:, [1, 2, 3, 0]]
    c = k**2
    g = diag(1, 1/t, -1, -1/t)*k
    u = diag(1, 1, -d, -d)*k
    m = Matrix([[1, I, w, I*w], [w/t, -I*w/t, 1, -I],
                [1, I, -w, -I*w], [-w/t, I*w/t, 1, -I]])
    zero(m.det()-16*w**2/t, w*g*m.subs({I: -I, w: t/w}, simultaneous=True)-m)
    v = t/w**2
    a, b = (v-1/v)/2, (v+1/v)/(2*I)
    zero(a*a+b*b+1)
    x, y = polygon_forms(r, a, b)
    zero(x[:, [0, 1, 2, 3, 4, 6]]-eye(6))
    for f, z in [(g, x), (c*g, y)]:
        contains(act(z, m, u*f*m), d, 0, 1, 1, r**3)
    print('Descent for both classes, fixed basis and all six relations')


def compare_classes():
    """Use the general one-edge algorithm without supplying the generator formulas."""
    from edge_comparison import Edge

    for d, m, n, period, order, pairs, ordinary, nonsplit in [
            (2, 3, 1, 2, 4, 0, 0, 0), (-4, 3, 8, 1, 4, 0, 4, 0),
            (-4, 0, 0, 2, 8, 2, 0, 0), (2, 0, None, 2, 8, 2, 0, 0),
            (2, None, 5, 1, 4, 0, 4, 0), (-4, None, 8, 1, 8, 0, 8, 0),
            (4, None, 8, 1, 8, 2, 4, 2)]:
        edge = Edge(polygon(d, m, n))
        assert edge.minimum_period() == period
        data = edge.two_classes()
        y = data['periodic']['families']
        assert data['periodic']['count'] == order
        assert sorted(v['degree'] for v in y) == [1]*(order-2*pairs)+[2]*pairs
        assert all(v['orbit_size'] == v['minimum_lift_degree'] == 1 for v in y)
        x = data['graded']['families']
        assert data['graded']['count'] == len(x) == ordinary
        assert all(v['degree'] == 1 for v in x)
        assert sorted(v['minimum_lift_degree'] for v in x) == [1]*(ordinary-nonsplit)+[2]*nonsplit
        if ordinary:
            fixed = sum(r['degree']*z for r, z in zip(y, data['rotation']['fixed'], strict=True))
            assert fixed == (4 if nonsplit else order)
            sizes = [u for u in data['square']['fiber_sizes'] if u]
            assert sizes == ([2, 2] if nonsplit else [4]*(order//4))
        else:
            assert data['square'] is data['rotation'] is None
        print((d, m, n), 'period', period, 'two-classes', order,
              'ordinary', ordinary, 'without real form', nonsplit, flush=True)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--classes', action='store_true', help='also compare with the general classifier')
    args = parser.parse_args()
    blocks()
    transformations(1)
    transformations(0)
    descent()
    if args.classes:
        compare_classes()
