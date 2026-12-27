"""Identities for the marked cubic obtained from the critical quartic."""

from sympy import cancel, expand, symbols


def division(x, a, b):
    return 3*x**4 + 6*a*x**2 + 12*b*x - a**2


def coefficients():
    t, k, m = symbols("T k M")
    s0 = -27*t**2 + 18*t*k + k**2 - 4*m
    s1 = -18*t + 2*k
    return (t, k, m), (s0, s1), (2*s1, -4*s0, 128*t*s0)


def cubic_residual():
    (t, _, _), (s0, s1), (a1, a2, a3) = coefficients()
    u, w = symbols("u w")
    q = u**2 + s1*u + s0
    x = 2*s0*(w+q)/u**2
    y = 2*s0*x/u
    e = y**2 + a1*x*y + a3*y - x**3 - a2*x**2
    return cancel(e + (2*s0)**3*(w+q)*(w**2-q**2-64*t*u**3)/u**6)


def marked_discriminant():
    (t, k, m), _, (a1, a2, a3) = coefficients()
    b2, b4, b6, b8 = a1**2 + 4*a2, a1*a3, a3**2, a2*a3**2
    x0 = b2/12
    a = b4/2 - 3*x0**2
    b = 2*x0**3 - b4*x0/2 + b6/4
    value = expand(division(x0, a, b))
    disc = -16*(4*a**3 + 27*b**2)
    return expand(value-b8), expand(disc + 4096*b8*(m**2 - 4*t*k**3))


if __name__ == "__main__":
    print(cubic_residual(), marked_discriminant())
