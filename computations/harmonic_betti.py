"""Algebraic checks accompanying the Betti differential of the Legendre section."""
from sympy import Poly, discriminant, factor, symbols

c, s, lam, t = symbols("h s lambda t")
u = c*(c-1)
triangle = 3*c**4-4*(1+lam)*c**3+6*lam*c**2-lam**2
square = (c**2-lam)*(c**2-2*c+lam)*(c**2-2*lam*c+lam)
pentagon = 32*(u*(c-lam))**2*square-triangle**3


def scaled_double():
    """Compute X(2P) in the minimal model at s=1/v."""
    x2 = (c**2-lam)**2/(4*u*(c-lam))
    return (s**2*x2.subs(lam, c+s**-2)).cancel()


def infinity():
    return scaled_double().subs(s, 0)


def critical(f):
    return factor(discriminant(f, lam))


def central(f):
    return Poly(f.subs(c, -3), lam)


if __name__ == "__main__":
    print("infinity", scaled_double().factor(), factor(infinity()-1))
    for polynomial in [triangle, pentagon]:
        print(critical(polynomial))
        p = central(polynomial)
        print(p.degree(), p.is_sqf)
