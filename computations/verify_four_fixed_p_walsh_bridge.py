#!/usr/bin/env python3
"""An integral rank16 base curve joining P to a smooth Walsh point.

All formulas are derived from the public universal completion equations.
The square cover need not be integral: both P signs are already in C_P.
AS/component conclusions additionally use the existing AS opens and unique
ambient components at P and Walsh. This does not prove indexed global coverage.
"""
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix as DM

from verify_external_four_fixed_completion import universal_cross_space
from verify_four_fixed_linear_hypersurface import model as linear_model
from verify_four_fixed_p_curve import model as p_model
from verify_four_fixed_walsh_diagonal import model as walsh_model

a, f, t = s.symbols('a F t')
COEFFICIENTS = [
    3328*(65*f+16)*(1625*f**2-1940*f+224),
    64*(316875*f**4+678600*f**3-976231*f**2-65208*f+16480),
    16*(24375*f**5+195100*f**4+72046*f**3-359916*f**2+73827*f-7700),
    4*(f-1)*(625*f**5+16225*f**4+61246*f**3+6646*f**2-4575*f+625),
    100*f**2*(f-1)*(4*f**3+43*f**2+22*f-4),
    25*f**4*(f-1)*(f+1),
]
H = s.expand(sum(c*a**j for j, c in enumerate(COEFFICIENTS)))


def model():
    variables, left, right, linear, _, _ = linear_model()
    sub = dict(zip(variables, [a, 1, 3, 1, 0, -1,
                               a*f+52, 1, -3, -f, 0, f]))
    q = s.diag(left, right).subs(sub, simultaneous=True)
    linear = linear.subs(sub, simultaneous=True)
    field = s.QQ.frac_field(a, f)
    kernel = DM.from_Matrix(linear).convert_to(field).nullspace().rref()[0].to_Matrix()
    assert kernel.rows == 2
    cross, zeros = universal_cross_space()
    bases = [sum((c*z for c, z in zip(row, cross)), s.zeros(6))
             for row in kernel.tolist()]
    z0, z1 = bases
    assert (z0[1, 5], z0[1, 1], z1[1, 5], z1[1, 1]) == (1, 0, 0, 1)
    assert linear*kernel.T == s.zeros(21, 2) or all(
        s.cancel(v) == 0 for v in linear*kernel.T)
    _, k, _, _ = walsh_model(s.Integer(5))
    qd, x0, x1 = [DM.from_Matrix(m).convert_to(field) for m in (q, z0, z1)]
    bilinear = (x0.transpose()*qd*x1+x1.transpose()*qd*x0).to_Matrix()
    square1 = (x1.transpose()*qd*x1).to_Matrix()
    assert s.cancel((x0.transpose()*qd*x0).to_Matrix()[0, 4]) == 0
    ratio = s.cancel(-bilinear[0, 4]/square1[0, 4])
    w = (z0+ratio*z1).applyfunc(s.cancel)
    wd, kd = [DM.from_Matrix(m).convert_to(field) for m in (w, k)]
    constants = (kd.transpose()*qd*kd).mul(field.one/field(4)).to_Matrix()
    squares = (wd.transpose()*qd*wd).to_Matrix()
    assert constants[0, 3] == 3
    usquare = s.cancel(-3/squares[0, 3])
    return q, linear, k, bases, ratio, w, usquare, constants, squares, zeros


def leading(value, substitution, precision):
    numerator, denominator = s.fraction(s.cancel(value))
    polys = [s.Poly(s.expand(v.subs(substitution)), t)
             for v in (numerator, denominator)]
    terms = [p.terms()[-1] for p in polys]
    assert all(c != 0 and power[0] < precision for power, c in terms)
    return terms[0][0][0]-terms[1][0][0], s.cancel(terms[0][1]/terms[1][1])


def certificate():
    q, linear, k, bases, ratio, w, usquare, aa, bb, zeros = model()
    hp = s.Poly(H, a, f, domain=s.QQ)
    factors = s.factor_list(hp)[1]
    assert len(factors) == 1 and factors[0][1] == 1
    assert hp.degree(a) == 5 and hp.degree(f) == 6
    point = {a: -26, f: 1}
    assert q.subs(point).det() == -324
    # A polynomial unit16-minor proves the kernel basis on an actual open.
    columns = list(range(2, 18))
    rows = list(linear[:, 2:].subs(point).T.rref()[1])
    assert len(rows) == 16
    minor = s.factor(DM.from_Matrix(linear.extract(rows, columns)).det().as_expr())
    assert minor.subs(point) != 0
    def modulo(expression, vanish):
        n, d = s.fraction(s.cancel(expression))
        assert not s.Poly(d, a, f, domain=s.QQ).rem(hp).is_zero
        rem = s.Poly(n, a, f, domain=s.QQ).rem(hp)
        assert rem.is_zero == vanish
    for i, j in zeros:
        modulo(aa[i, j]+usquare*bb[i, j], True)
    modulo(q.det(), False)
    modulo(usquare, False)
    # Two distinct rational tangent branches at P. The second is the AS one.
    tangent = s.expand(H.subs({a: t-26, f: 1+s.Symbol('m')*t})).coeff(t, 2)
    m = s.Symbol('m')
    assert s.expand(tangent+2592*(27*m-1)*(351*m-14)) == 0
    slope = s.Rational(14, 351)
    assert s.diff(tangent, m).subs(m, slope) != 0
    fp = 1+slope*t
    for n in range(2, 6):
        c = s.Symbol('c')
        residual = s.expand(H.subs({a: t-26, f: fp+c*t**n})).coeff(t, n+1)
        fp += s.solve(residual, c)[0]*t**n
    assert leading(ratio, {a: t-26, f: fp}, 6) == (1, s.Rational(265, 54756))
    assert leading(usquare, {a: t-26, f: fp}, 6) == (0, -s.Rational(169, 144))
    # Compare the full matrix with the already public, independently defined P curve.
    _, _, pz, _, _, _ = p_model()
    pz = pz.subs({a: -26, s.Symbol('D'): -1, f: 1})*3*s.I/4
    assert (bases[0].subs(point)*(-13*s.I/12)-pz).applyfunc(s.cancel) == s.zeros(6)
    # The a=infinity chart has a smooth rational point, proving absolute
    # irreducibility together with the exact Q factorization above.
    hbar = s.expand(t**5*H.subs(a, 1/t))
    assert hbar.subs({t: 0, f: 1}) == 0
    assert s.diff(hbar, f).subs({t: 0, f: 1}) == 50
    fi = s.Integer(1)
    for n in range(1, 7):
        c = s.Symbol('c')
        residual = s.expand(hbar.subs(f, fi+c*t**n)).coeff(t, n)
        fi += s.solve(residual, c)[0]*t**n
    assert s.expand(fi).coeff(t, 3) == s.Rational(18144, 25)
    def infinity(value):
        n, d = s.fraction(s.cancel(value))
        nd, dd = s.degree(n, a), s.degree(d, a)
        nn = s.expand(t**nd*n.subs(a, 1/t))
        dn = s.expand(t**dd*d.subs(a, 1/t))
        val, coefficient = leading(nn/dn, {f: fi}, 7)
        return val+dd-nd, coefficient
    assert infinity(usquare) == (0, 1)
    # t=epsilon^2; the four equal letter gauges are
    # diag(epsilon^-1/2,epsilon^-1/2,epsilon^1/2,epsilon^1/2).
    ae, be = [-1, 0, 0, -1, 0, 0], [0, 0, 0, 1, 0, 1]
    limit = s.zeros(6)
    orders = []
    for i in range(6):
        for j in range(6):
            if w[i, j] == 0:
                continue
            val, coefficient = infinity(w[i, j])
            order = 2*val+ae[i]+be[j]
            assert order >= 0
            orders.append(int(order))
            limit[i, j] = coefficient if order == 0 else 0
    assert limit == walsh_model(s.Integer(5))[2]/10
    return {'status': 'PASS', 'coefficient_field': 'Q(a,F)/(H)',
            'base_bidegree': [5, 6], 'base_geometrically_integral': True,
            'kernel_rank': 2, 'minor_rows': rows, 'minor': str(minor),
            'all_nine_quadratic_completion_identities': True,
            'P_AS_branch_slope': '14/351', 'P_square_limit': '-169/144',
            'P_full_matrix_comparison': True,
            'infinity_smooth_derivative': 50, 'infinity_square_limit': 1,
            'Walsh_full_matrix_limit': True, 'gauged_entry_orders': sorted(set(orders)),
            'scope': 'An integral base and its selected square cover join both P AS signs '
                     'to the smooth theta5 Walsh anchor. Component equality uses the '
                     'existing AS opens, uniqueness and sign connection. The square '
                     'cover is not asserted integral. Global indexed coverage is not proved.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
