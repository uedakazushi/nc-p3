"""Hessian, Cayleyan, two complementary degree-three maps and three pencils."""

import sympy as sp

a, x, t, v, X, r, e = sp.symbols('a x t v X r e')


def require_zero(f):
    assert sp.cancel(sp.together(f)) == 0, sp.factor(f)


def phi(p):
    return (4-p**3)/(3*p**2)


def psi(p):
    return (p**3+2)/(3*p)


def hesse_j(p):
    return 27*p**3*(p**3+8)**3/(p**3-1)**3


def parameter(j):
    return 4-6912/j


def hessian_and_cayleyan():
    p = phi(v)
    J = hesse_j(v)
    A = parameter(J)
    # Sum and product of the two roots of the fiber other than v.
    s, f = -4/v**2, 4/v
    require_zero((x-v)*(x**2-s*x+f)-(x**3+3*p*x**2-4))
    require_zero((2*f-(v+p)*s+2*p*v)**2 - A*(f-v*s+v*v)*(f-p*s+p*p))
    require_zero(9*v**2*(v**3-4)**2*(phi(p)-v)
                 + 8*(v**3-1)*(v**6-20*v**3-8))
    require_zero(256*(A-3)**3/(A-4)-hesse_j(p))
    require_zero(16*(A+12)**3/(A-4)**2-hesse_j(psi(v)))
    require_zero(hesse_j(psi(v))-(J-432)**3/(729*J))
    polar = sp.Matrix([[2, 0, v], [0, -2, -v], [v, -v, 0]])
    T = sp.Matrix([v, v, -2])
    assert (polar*T).is_zero_matrix
    L = sp.Matrix([1, -1, 0]).cross(T)/2
    require_zero(sum(u**3 for u in L)-3*psi(v)*sp.prod(L))
    return sp.factor(A)


def P_curve(x):
    return x*(x*x+a*x+1)


def F_curve(X):
    return X*((X-a)**2-4)


def C_curve(s):
    return s**3-3*s+a


def dual(X):
    return ((X-a)**2-4)/(4*X)


def degree_two():
    x1 = x+a+1/x
    require_zero(P_curve(x)*(1-1/x**2)**2-F_curve(x1))
    require_zero(dual(x1)-(x**2-1)**2/(4*P_curve(x)))
    b = (X**2-a**2+4)/(4*X)
    require_zero(b*b-dual(X)**2-a*dual(X)-1)


def degree_three():
    rr = (t*t-4)*C_curve(t)
    require_zero(rr*(t*t-1)**2-F_curve(C_curve(t)))
    require_zero(sp.diff(C_curve(t), t)-3*(t*t-1))
    s = -(t**3+4*a)/(3*(t*t-4))
    # u is the coefficient of r in the other elliptic ordinate.
    u = -(t**3-12*t-8*a)/(3*e*(t*t-4)**2)
    require_zero((rr*u*u).subs(e**2, -3)-C_curve(s))
    require_zero(sp.diff(s, t)-e*t*u)
    require_zero(sp.discriminant(rr, t)+432*(a*a-4)**3)
    return sp.factor(sp.discriminant(rr, t))


def pencils():
    first = t*C_curve(t)/(3*(t*t-a*t+1))
    second = (1-3*x*x-a*x**3)/(3*P_curve(x)*x)
    third = 2*dual(X)*(X**2-a*a+4)/(4*X*(dual(X)**2-1))
    return first, second, sp.cancel(third)


def check_pencils():
    f, g, h = pencils()
    require_zero(f-g.subs(x, -1/t))
    z = 2*(g+1)/(g-1)
    require_zero(h**2-((z-2)/(z+1)).subs(x, dual(X)))
    require_zero(f.subs({a: 0, t: sp.sqrt(-3)*x})*g.subs(a, 0)-1)
    require_zero(h.subs({a: 0, X: 2*sp.I*x})-2*(x**4-1)/(x**4+6*x*x+1))
    return sp.factor(h)


if __name__ == '__main__':
    print('A:', hessian_and_cayleyan())
    degree_two()
    print('Sextic discriminant:', degree_three())
    print('Additional pencil:', check_pencils())
