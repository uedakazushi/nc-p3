"""A one-node and a four-line determinant, with the local orthogonal modification."""
from functools import cache
import sympy as sp

U = sp.symbols('u v w')
u, v, w = U
t, s = sp.symbols('t s')
P = 101
NODE = sp.Matrix([[0, u, v, 0], [u, w+u, 2*u, 3*v+u],
                  [v, 2*u, w+v, 2*v-u], [0, 3*v+u, 2*v-u, w-3*u+v]])
LINES = sp.diag(u, v, w, u+v+w)


def transverse(m, triple):
    assert sp.Matrix([sp.Poly(q, s, t).coeff_monomial(z)
                      for q in triple for z in (s*s, s*t, t*t)]).reshape(3, 3).det() % P
    g = m.det().expand().subs(dict(zip(U, triple)))
    return sp.gcd(g.diff(s), g.diff(t), modulus=P) == 1


def modification():
    # t^2=s, positive frame and negative frame in the pullback.
    plus = sp.diag(1, 1, 1, t)
    minus = sp.diag(t, t, t, 1)
    inv = sp.diag(1, 1, 1, 1/t)
    return (plus.T*plus, plus.T*minus, inv.T*sp.diag(1, 1, 1, t**2)*inv)


@cache
def node():
    g = NODE.det().expand()
    d = [g.diff(z) for z in U]
    grad = sp.groebner([p.subs(w, 1) for p in d], u, v, modulus=P)
    assert list(grad) == [u, v]
    for a, b in ((u, v), (v, u)):
        assert list(sp.groebner([h.subs({w: 0, a: 1}) for h in d], b, modulus=P)) == [1]
    m = NODE.subs({u: 0, v: 0, w: 1})
    a, x, y, z = sp.symbols('a x y z')
    h = sp.Matrix([a, x, y, z])
    eq = [h.dot(NODE*h).expand().diff(b) for b in U]
    chart = sp.groebner([f.subs(z, 1) for f in eq], a, x, y, modulus=P)
    last = sp.Poly(list(chart)[-1], y, modulus=P)
    assert last.gcd(last.diff()).degree() == 0
    jac = sp.Matrix(eq).jacobian([x, y, z]).subs({a: 1, x: 0, y: 0, z: 0})
    return m.rank(), last.degree(), jac.rank(), sp.hessian(g.subs(w, 1), (u, v)).subs({u: 0, v: 0}).det()


if __name__ == '__main__':
    print('vertex rank, remaining degree, Jacobian rank, Hessian:', node())
    print('transverse:', transverse(NODE, (s*s+t*t, s*t, t*t)),
          transverse(LINES, (s*s-t*t, 10*(s*s+t*t), 2*s*t)))
