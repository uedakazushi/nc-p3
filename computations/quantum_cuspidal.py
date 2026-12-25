"""Two isogenous elliptic curves behind the (3,3) branch model."""
import sys
from pathlib import Path

from sympy import Rational, cancel, diff, discriminant, expand, symbols

sys.path.insert(0, str(Path(__file__).resolve().parent))
from quantum_equianharmonic import d, denominator, numerator, reduce_d, t, x


def branch(s):
    return x**4-9*s*x**2-9


def critical_discriminant(s):
    return reduce_d(discriminant(numerator(s)-x*denominator(s), t))


def j_quartic(a_squared, b):
    return 16*(a_squared+12*b)**3 / (b*(a_squared-4*b)**2)


def j_cubic(a, b):
    return 256*(a**2-3*b)**3 / (b**2*(a**2-4*b))


def invariants():
    return (j_quartic(Rational(-27), -9),
            j_cubic(Rational(-3), 3), j_cubic(Rational(6), -3))


def two_isogeny():
    y2 = x**3-3*x**2+3*x
    u = y2/x**2
    v2 = y2*(1-3/x**2)**2
    return cancel(v2-(u**3+6*u**2-3*u))


def three_isogeny(s):
    """On y^2=t^4+3s*t^2-1, take the point (0,i) as zero."""
    u, v = numerator(s), denominator(s)
    rho = 3*s  # rho^2 = -3
    # (t,y) -> (u/(rho*v), y*(t^4-1)/(3*v^2)).
    # Clear the denominators in the curve equation and in the differential.
    curve = t**4+3*s*t**2-1
    residual = (u**4 + 3*s*u**2*(rho*v)**2 - (rho*v)**4
                - (t**4-1)**2*curve)
    pullback = 3*(diff(u, t)*v-u*diff(v, t))+rho**2*(t**4-1)
    origin = -1-3*s**2
    return tuple(reduce_d(expr) for expr in (residual, pullback, origin))


if __name__ == "__main__":
    print("Cubic discriminants", [critical_discriminant(s) for s in (d, -d)])
    print("j of the branch cover, input and degree-two quotient", invariants())
    print("Degree two residual", two_isogeny())
    print("Degree three residuals", [three_isogeny(s) for s in (d, -d)])
