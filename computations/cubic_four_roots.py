"""Exact identities for cubic_four_{roots,surface,triple,category}.tex.

The third-root obstruction uses remainders of two quartics modulo the
cubic whose distinct roots are Yi/Xi.  No random specialization is used.
"""

from sympy import I, Matrix, QQ, diag, expand, factor, groebner, hessian, prod, rem, symbols, together


s, t, r, T, z, S, P, R, N, lam = symbols("s t r T z S P R N lam")
k = (4*s**3-1)/(3*s)
Q0 = 1-T*T
xs = symbols("x:3")


def squares(a):
    return Matrix([u*u for u in a])


def cross_terms(a):
    return Matrix([a[i-1]*a[i-2] for i in range(3)])


def symmetric(u, v):
    return Matrix(3, 3, lambda i, j: u[i] if i == j else v[3-i-j])


def zero(e):
    assert expand(together(e).as_numer_denom()[0]) == 0, e


def polar(x):
    return symmetric([-2*s*a for a in x], x)


def check_hesse():
    cubic = sum(a**3 for a in xs) - 3*k*prod(xs)
    a = Matrix(symbols("a:3"))
    u, v = squares(a), cross_terms(a)
    w = -4*k*(u+k*v)
    quadr = cross_terms(xs).dot(a)
    dq = Matrix([quadr.diff(x) for x in xs])
    m = hessian(cubic, xs)/2
    restricted = -(dq.T*m.adjugate()*dq)[0]/9
    chart = (squares(xs).dot(diag(*u)*squares(xs))
             - 2*cross_terms(squares(xs)).dot(v) + prod(xs)*w.dot(Matrix(xs)))
    zero(rem(together(restricted-chart).as_numer_denom()[0], cubic, xs[0]))
    zero(rem(together(m.det()-27*(1-k**3)*prod(xs)).as_numer_denom()[0],
             cubic, xs[0]))
    zero(polar(xs).det()-2*s*cubic)
    diag_curve = -diag(*xs)*polar(xs).adjugate()*diag(*xs)
    shifted = chart + prod(xs)*(-4*s*s*u-4*s*v-w).dot(Matrix(xs))
    zero(shifted - (a.T*diag_curve*a)[0])


def shifted_pair(u, v, w, x):
    return u-8*x**2*v-2*x*w, v-8*x**4*u-2*x**2*w


def check_shifts():
    u, v, w = symbols("u v w")
    su, sv = shifted_pair(u, v, w, s)
    tu, tv = shifted_pair(u, v, w, t)
    zero(sv-s*su - (1+8*s**3)*(v-s*u))
    value = 2*u+16*s**4*u-16*s**2*v-2*v-4*s*w+4*s*s*w
    zero(value - (2*su - 2*sv))
    terms = ((sv-r*su)/(1+8*s**3) + (tv-r*tu)/(1+8*t**3)).subs(r, -s-t)
    zero(rem(together(terms).as_numer_denom()[0], 4*s*t*(s+t)+1, t))


def third(x, y):
    a, b = x+y, x-y
    u = (2*cross_terms(a)+r*squares(a)+(s-r)*squares(b))/(r-t)
    return symmetric(u, cross_terms(a) + t*(u-squares(a))).subs(
        {r: -(T+1)*s/2, t: (T-1)*s/2})


def reduce_s(e):
    num, den = together(e).as_numer_denom()
    return factor(rem(num, s**3-1/Q0, s))/den


def check_special():
    flex = third(Matrix([1, -1, 0]), lam*Matrix([1, 1, -2*s]))
    zero(reduce_s(flex.adjugate()[2, 2]+4*lam**2))
    x, y = Matrix([1, 1, (1-T)*s]), Matrix([1, 1, (1+T)*s])
    adj = third(x, lam*y).adjugate()
    F = (T+3)**2*lam**2+(T-3)**2
    J = (T*T-2*T-3)*lam**2 + T*T+2*T-3
    zero(reduce_s(4*T*T*adj[2, 2]+F*(J+8*T*lam)))
    zero(reduce_s(4*T*T*adj[0, 2]+s*F*(J-4*T*lam)))
    h = reduce_s(4*T*T*s*(T*T-1)*adj[0, 0])
    for d in (1, -1):
        zero(h.subs(lam, d*I*(T-3)/(T+3))
             - (-16+32*d*I)*T**4*(T-3)**2/(T+3)**2)


def product_pair(h):
    """Evaluate h(zj)h(zk) as a polynomial in zi=z."""
    a, b, c = [expand(h).coeff(z, i) for i in range(3)]
    u, v = S-z, P-S*z+z*z
    return a*a+a*b*u+a*c*(u*u-2*v)+b*b*v+b*c*u*v+c*c*v*v


def coefficient_identities():
    g = 16*T*z-4*(3-T*T+Q0*P+(3-T*T+Q0*N)*z*z)
    j = 8*(T*S+3+P-T*z)+2*(3+T*T+Q0*N)*(z*z-S*z)
    cubic = z**3-S*z**2+P*z-R
    sub = {S: R*N, P: (9-T*T)/(N*Q0)}

    def reduce_z(h):
        return factor(rem(h, cubic, z).subs(sub))

    # Directly divide the entries of the third candidate by Xi^2 or Xj Xk.
    b = (S-z)/(2*z)
    cross = (1+S-z+P-S*z+z*z)
    raw = -(2*cross/b-(1+T)*(1+z)**2/2+(3+T)*(1-z)**2/2)/T
    off = cross + b*(T-1)/2*(raw-(1+z)**2)
    for diff in (8*T*raw-g, 8*T*off-j):
        zero(reduce_z(together(diff).as_numer_denom()[0]))

    A = rem(product_pair(g)-j*j, cubic, z)
    B = rem(product_pair(j)-g*j, cubic, z)
    a2, b1, b2 = (factor(expand(h).coeff(z, i).subs(sub))
                  for h, i in [(A, 2), (B, 1), (B, 2)])
    zero(b2-4*(T*T-9)/N*(N*(T-1)-T-3)*(N*(T+1)-T+3))
    results = []
    for eps in [1, -1]:
        u = eps*T
        n = (u+3)/(u-1)
        zero(b1.subs(N, n) + 128*T*T/(T*T-1) *
             (R*(u+1)*(u+3)+eps*(u-3)*(u-1)))
        rho = -eps*(u-3)*(u-1)/((u+1)*(u+3))
        final = factor(a2.subs({N: n, R: rho}))
        zero(final + 128*T*T*(T*T-9)/(u+1))
        results.append(final)
    return results


def example():
    x, y, z = xs
    X = Matrix([1, -1, 0])
    Y = Matrix([1, 1, 2])
    a, b = X+Y, X-Y
    u, v = squares(a), cross_terms(a)
    w = -(u-8*v+7*squares(b))/2
    delta = 2*(x*x-z*z)**2 + x*y*z*(-x+y-8*z)
    zero(squares(xs).dot(diag(*u)*squares(xs))-2*cross_terms(squares(xs)).dot(v)
         + prod(xs)*w.dot(Matrix(xs))-2*delta)
    u1, v1 = shifted_pair(u, v, w, -1)
    assert u1 == -7*squares(b) and v1 == -7*cross_terms(b)
    f = sum(q**3 for q in xs)-5*prod(xs)
    minors = Matrix([f.diff(i) for i in xs]).cross(Matrix([delta.diff(i) for i in xs]))
    eq = [f, delta, *minors]
    charts = []
    for coord in xs:
        basis = groebner([q.subs(coord, 1) for q in eq],
                         *[v for v in xs if v != coord], domain=QQ, order="grevlex")
        assert list(basis) == [1]
        charts.append(tuple(basis))
    return charts


if __name__ == "__main__":
    check_hesse()
    check_shifts()
    check_special()
    print("Hesse, shifts and exceptional ratios verified")
    print("Remaining obstructions", coefficient_identities())
    print("Smooth branch example", example())
