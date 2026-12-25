"""Residue interpolation and a genus-three cubic differential for a pencil."""
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_critical_values import X, x, y, z, Q, L, hesse

k, t = sp.symbols('k t')


def leading():
    f = hesse(k, Q, L)
    a = sp.hessian(f, X)
    b = sp.hessian(hesse(k, (0, 0, 0), (0, 0, 0)), X)
    p = sp.Matrix(sp.symbols('a:3'))
    diff = sp.Matrix([f.diff(u) for u in X])
    change = dict(zip(X, p))
    polarized = diff-diff.subs(change)-(a+a.subs(change))*(sp.Matrix(X)-p)/2
    c = b.det()/8
    for w in X:
        c = sp.expand(c).subs(w**3, k*x*y*z)
    return polarized.applyfunc(sp.expand), sp.expand(c-(1-k**3)*x*y*z)


def sample():
    """A split rational critical octad with a nonzero mixed term."""
    f = hesse(0, (12, 0, 0), (-1, -469, -1309))
    for i in (1, -1):
        for j in (29, -5, 7, -31):
            p = sp.Matrix([i, j, sp.Rational(469-j*j, 12)])
            point = dict(zip(X, p))
            assert all(f.diff(a).subs(point) == 0 for a in X)
            yield f.subs(point), p, sp.hessian(f, X).subs(point)


def differential():
    pts = [(v, 1/h.det()) for v, _, h in sample()]
    d = sp.Poly(sp.prod(t-v for v, _ in pts), t)
    p = sp.Poly(sum(r*sp.prod(t-u for u, _ in pts if v != u) for v, r in pts), t)
    return d, p


if __name__ == '__main__':
    d, p = differential()
    print('polarization, socle:', leading())
    print('degree, simple branch points, numerator, gcd:',
          d.degree(), d.gcd(d.diff()).degree() == 0, p.degree(), p.gcd(d).degree())
