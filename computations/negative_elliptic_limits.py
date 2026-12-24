"""Exact identities for the good reduction model and its ruled branch quartic."""

import sympy as sp


def verify(expr):
    if sp.cancel(expr) != 0:
        raise AssertionError(sp.factor(expr))


def corner(alpha, beta):
    """Closed parameters on the exceptional affine plane."""
    a, b = map(sp.sympify, (alpha, beta))
    if not a:
        return (1-2*b)**2
    return (1-b/a)/64, (b-1)/(64*a)


def inverse(a, h):
    a, h = map(sp.sympify, (a, h))
    H = h+a-sp.Rational(1, 64)
    if not H:
        raise ValueError('Outside the ribbon chart')
    r = -1/(64*H)
    return r, r*(1-64*a)


def check_reduction():
    L, K, x, t, g = sp.symbols('L K x t g')
    d = -L-K
    alpha, beta = -d**2/4, -L*K
    a, h = corner(alpha, beta)
    verify(a - (K-L)**2/(64*d*d))
    verify(h - (1+K*L)/(16*d*d))
    verify(a/(a+h-sp.Rational(1, 64)) - (beta-alpha))
    for actual, expected in zip(inverse(a, h), (alpha, beta)):
        verify(actual-expected)
    verify(corner(0, L*L) - (1-2*L*L)**2)
    v = x*(x+g*t)
    r, = sp.solve(sp.diff(v, x), x)
    verify(v.subs(x, r)+g*g*t*t/4)


def check_isogeny():
    v, k = sp.symbols('v k')
    A, B = 2*k-1, k*(k-1)
    y2 = v*(v**2+A*v+B)
    verify(y2-(v+k)*(v+k-1)*v)
    X = v+A+B/v
    verify(y2*(1-B/v**2)**2-X*(X**2-2*A*X+1))
    verify(X.subs(v, B/v)-X)
    verify(corner(0, k)-A**2)


def check_cone():
    u, v, r, q = sp.symbols('u v r q')

    def local(x, y, s):
        return ((x+y)/(y-x), s/(y-x), s*x*y/(y-x), x/y, s/y, s*x)

    p, j, n, t, J, N = local(u, v, r)
    verify(4*j*n-(p*p-1)*r*r)
    verify(J*N-t*r*r)
    verify((1-t)*j-J)
    verify((1-t)*n-N)
    matrix = sp.Matrix([[p, -2*n/r], [2*j/r, -p]])
    for x, e in ((u, -1), (v, 1)):
        for entry in (matrix-e*sp.eye(2))*sp.Matrix([x, 1]):
            verify(entry)
    for image, target in (
        (local(q/u, q/v, r), (-p, -n/q, -q*j, 1/t, N/(q*t), q*J/t)),
        (local(u/q, v/q, q*r), (p, q*q*j, n, t, q*q*J, N)),
    ):
        for a, b in zip(image, target):
            verify(a-b)

    def swap(x):
        return q*(x-1)/(x-q)

    verify(swap(swap(u))-u)
    verify(swap(q/u)-q/swap(u))
    verify((swap(u)+q/swap(u)-1-q)*(u+q/u-1-q)-(q-1)**2)
    verify(swap(-swap(u)).subs(q, -1)-1/u)


def quartic(R, S, X, Y, m):
    return R**2*S**2+R**2*X**2+2*m*R*S*X*Y+S**2*Y**2


def check_scroll():
    q, R, S, X, Y, w, u, v = sp.symbols('q R S X Y w u v')
    H = sp.Matrix([[0, q], [1, 0]])
    N = sp.Matrix([[0, -q], [1, 0]])
    M = sp.Matrix([[2*q, -q*(q+1)], [q+1, -2*q]])/(q-1)
    for x, y in [(1, q), (q, 1)]:
        for z in (H, M):
            verify((sp.Matrix([[1, -y]])*z*sp.Matrix([x, 1]))[0])
    A = w*H + X*R*N + Y*S*M
    m = (1+q)/(q-1)
    c = (1-q)**2/(16*q)
    verify(m*m-1-1/(4*c))
    f = quartic(R, S, X, Y, m)
    verify(-A.det()/q-w*w+f-R**2*S**2)
    verify(f.subs({X: u*S, Y: v*R})-R**2*S**2*(1+u*u+2*m*u*v+v*v))
    variables = R, S, X, Y
    for line in ((R, Y), (R, S), (S, X)):
        assert all(sp.diff(f, a).subs(dict.fromkeys(line, 0)) == 0
                   for a in variables)
    verify(sp.hessian(f, (X, Y)).det()-4*R**2*S**2*(1-m*m))


if __name__ == '__main__':
    for fn in [check_reduction, check_isogeny, check_cone, check_scroll]:
        fn()
        print(fn.__name__, 'OK')
