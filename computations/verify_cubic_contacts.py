"""Flex interpolation, contact discriminant and a pencil with eight critical values."""
import sympy as sp

from cubic_contacts import x, y, z, t, plane, variables, hesse, contact, reconstruct, simple_branch
from cubic_pencil_category import pencil, relations


def symbolic():
    r, k, a, b, c, u, v, w = sp.symbols('r k a b c u v w')
    f = x**3+y**3+z**3-3*k*x*y*z
    q = a*y*z+b*z*x+c*x*y
    ell = u*x+v*y+w*z
    h = sp.hessian(f+t*q+t**2*ell, variables).subs(t, 0)/2
    hdet = h[:3, :3].det()
    assert sp.rem(hdet-27*(1-k**3)*x*y*z, f, z) == 0
    delta = h.det(method='berkowitz').expand()
    assert (delta-ell*hdet-delta.subs({u: 0, v: 0, w: 0})).expand() == 0
    for point, left, right in [((1, -r, 0), a, b), ((0, 1, -r), b, c), ((-r, 0, 1), c, a)]:
        val = delta.subs(dict(zip(plane, point)))
        check = val-9*r*(right-r*left)**2/4
        assert sp.rem(check.expand(), r**3-1, r) == 0
    print('Hessian on the cubic and all nine flex formulas verified symbolically')


def critical_polynomial(g):
    # Multiplication by g on the eight-dimensional affine Jacobian algebra.
    b = sp.groebner([g.diff(a) for a in plane], *plane, order='grevlex', domain=sp.QQ)
    powers = [(0, 0, 0)]
    leading = [p.LM(order=b.order).exponents for p in b.polys]
    for exponent in powers:
        assert len(powers) <= 8
        for j in range(3):
            e = tuple(v+(i == j) for i, v in enumerate(exponent))
            if e not in powers and not any(all(v >= u for v, u in zip(e, lead)) for lead in leading):
                powers.append(e)
    assert len(powers) == 8
    basis = [sp.prod(a**i for a, i in zip(plane, e)) for e in powers]
    m = sp.zeros(8)
    for i, a in enumerate(basis):
        p = sp.Poly(b.reduce((a*g).expand())[1], *plane, domain=sp.QQ)
        m[:, i] = sp.Matrix([p.coeff_monomial(d) for d in basis])
    return sp.Poly(m.charpoly().as_expr())


def verify():
    symbolic()
    k = 2
    f = hesse(k)
    q = x*y+2*y*z+3*z*x
    ell = x-5*y+4*z
    d = contact(k, q, ell)
    assert simple_branch(k, d)
    crit = critical_polynomial(f+q+ell)
    assert crit.degree() == 8 and crit.is_sqf
    print('Twelve simple branch points and eight distinct critical values')
    print(crit.clear_denoms()[1].as_expr())
    q1, ell1, scale = reconstruct(k, -5*d+f*x)
    assert (q1, ell1, scale) == (q/2, ell/4, -sp.Rational(1, 20))
    g = f+t*q1+t**2*ell1
    assert pencil(relations(g, 0)) == (g.expand(), 0)
    transformed = (f+t*q+t**2*ell).xreplace({x: x+3*t, y: y-t, z: z+7*t, t: 2*t})
    shifted = sp.Poly(transformed, t)
    assert contact(k, shifted.nth(1), shifted.nth(2)) == 4*d
    print('Reconstructed the pencil and its marked edge, including shear and scaling')


if __name__ == '__main__':
    verify()
