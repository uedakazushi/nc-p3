"""Two Kummer surfaces and the Geiser branch quartic on the secant plane."""
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_twisted import matrix, nu, QUINTIC, CUBIC, cotangent, t

a, b, c, d, r = sp.symbols('a b c d r')
DELTA = b*b-4*a*c


def symmetric(f, degree):
    poly, error, generators = sp.symmetrize(f, t, r, formal=True)
    assert error == 0
    # Homogenize the two elementary symmetric functions, including degree drops.
    (s1, _), (s2, _) = generators
    h = sp.Poly(poly, s1, s2)
    assert h.total_degree() <= degree
    return sum(value*a**(degree-i-j)*b**i*c**j for (i, j), value in h.terms())


@cache
def quartic(p):
    polar = nu(t).dot(matrix(p, sp.S.Zero)*nu(r)).expand()
    P = symmetric(polar, 3)
    F = symmetric(sp.cancel((polar*polar-p*p.subs(t, r))/(t-r)**2), 4)
    return (F+2*P*d+DELTA*d**2).expand()


def section(p, q):
    q = sp.Poly(q, t)
    R = (a*q.nth(0)+b*q.nth(1)/2+c*q.nth(2))/8
    return quartic(p).subs(d, R).expand()


def gradient_check(f, variables):
    return sp.groebner([f.diff(z) for z in variables], *variables,
                       domain=sp.QQ, order='grevlex').is_zero_dimensional


def nodes():
    pts = [sp.Matrix([0, 0, 0, 1])]
    P = matrix(QUINTIC, sp.S.Zero)
    for i, j in combinations(range(6), 2):
        if j == 5:
            pts.append(sp.Matrix([0, 1, i, -nu(i).dot(P[:, 3])]))
        else:
            pts.append(sp.Matrix([1, i+j, i*j, -nu(i).dot(P*nu(j))/(i-j)**2]))
    return pts


def singular_count():
    f = quartic(QUINTIC)
    variables = [a, b, c, d]
    grad = sp.Matrix([f.diff(z) for z in variables])
    h = sp.hessian(f, variables)
    return sum(grad.subs(sub) == sp.zeros(4, 1) and h.subs(sub).rank() == 3
               for sub in (dict(zip(variables, point)) for point in nodes()))


if __name__ == '__main__':
    f = section(QUINTIC, cotangent(QUINTIC, CUBIC))
    print('ordinary nodes:', singular_count())
    print('smooth quartic:', gradient_check(f, (a, b, c)))
    print(f)
