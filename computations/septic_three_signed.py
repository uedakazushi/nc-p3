"""Branch data for the signed ordered extension classes of a three-node septic."""
import sympy as sp
from septic_three_line import auxiliary, cubic, d, double_points, v, x
from septic_three_torelli import ratio


def signed_norm():
    f = cubic(x, d, v)
    den = ratio(x, d)[1]
    return (sp.factor(sp.discriminant(f, v)),
            sp.factor(sp.resultant(f, den, x)))


def special():
    h = -sp.Rational(1, 2)
    f = cubic(x, h, v)
    return (sp.factor(4*auxiliary(h, v)), sp.factor(-2*double_points(h, v)),
            sp.expand(f.subs(x, v*x)).coeff(v, 2),
            sp.diff(f, x).subs({x: 2, v: 0}),
            sp.diff(f, v).subs({x: 2, v: 0}),
            sp.diff(f, v).subs({x: 2, v: -4}))


def genus(orders):
    return 1+24*(sum(1-sp.S.One/e for e in orders)-2)


if __name__ == "__main__":
    print("quadratic discriminant and norm", signed_norm())
    print("collision and jets", special())
    print("genera", genus([2]*7), genus([2]*4+[6]))
