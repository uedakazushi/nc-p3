"""Hessian and branch identities for the normalized integral contact curve."""
from sympy import Matrix, cancel, diff, expand, hessian, rem, symbols

x, y, z, a, c, d, e, u, v, w, t = symbols("x y z a c d e u v w t")
D = 3*x**4+4*a*x**3+6*x*x-1
E = c*c*x**3+3*c*d*x*x+3*d*d*x+a*d*d-c*d
I = x**6+4*a*x**5+(4*a*a+2)*x**4+8*a*x**3+5*x*x
G = expand(E+e*e*I/4+(u*x+v)*D)
P = expand(e*(-c*x**3-3*d*x*x+(c-2*a*d)*x-d)+w*D)
W = e*e*t*t*((t*t-a)**2-4)+9*d*d*t**4-3*d*e*t*(t**4-a*a+4)


def determinant():
    f = y*y*z-x**3-a*x*x*z-x*z*z
    q = c*x*z+d*z*z+e*x*y
    grad = Matrix([diff(q, s) for s in (x, y, z)])
    m = hessian(f, (x, y, z))/2
    value = (u*x+v+w*y)*m.det()-(grad.T*m.adjugate()*grad)[0]/4
    return rem(value.subs(z, 1)-G-y*P, f.subs(z, 1), y)


def reciprocity():
    sol = {v: a*d*d-c*d-e*e/4, u: (3*d*d-a*e*e)/4, w: -d*e/4}
    g, p = G.subs(sol), P.subs(sol)
    trace = t*t-a
    basis = [1, trace, trace**2-2, trace**3-3*trace]

    def descend(poly, n):
        return sum(poly.coeff(x, n+i)*basis[i] for i in range(n+1))

    value = 4*(descend(g, 3)+t*descend(p, 2))
    return tuple(cancel(s) for s in (
        g-x**6*g.subs(x, 1/x),
        p-x**4*p.subs(x, 1/x)-e*(2*c-a*d)*(x-x**3),
        value.subs(e, 0)-(3*d*t*t+a*d-2*c)**2, value.subs(c, a*d/2)-W))


def branches():
    def at_root(n):
        return cancel(diff(W, t, n).subs({a: t*t-2, d: 4*e/(3*t)}))

    return tuple(cancel(s) for s in (
        W.subs(a, t*t-2)-3*d*t**3*(3*d*t-4*e),
        W.subs(a, t*t+2)-3*d*t**3*(3*d*t+4*e),
        at_root(1)+8*e*e*t*(t*t-6),
        rem(at_root(2)-240*e*e, t*t-6, t),
        G.subs({e: 0, c: 2*a*d, v: -a*d*d, u: 3*d*d})-9*d*d*x**3*(x*x+a*x+2),
        E-c*c*(x+d/c)**3-a*d*d+c*d+d**3/c))
