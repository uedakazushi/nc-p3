"""Resultants for colliding critical values in the cyclic pencil."""

from sympy import discriminant, expand, symbols


def binary_results():
    a, b, c, u = symbols("A B C u")
    d = u**3*a**2 + b*u**2 + c*u + a**2
    jacobian = (u**2-b)**2 - 8*a**3*u - 4*a**2*c
    expected = -27*a**8 + 18*a**4*b*c + b**2*c**2 - 4*a**2*(b**3+c**3)
    return (expand(discriminant(d, u) - expected),
            expand(discriminant(jacobian, u) - 4096*a**4*expected))


def critical_result():
    t, k, q, u = symbols("T k S0 u")
    m = (-27*t**2 + 18*t*k + k**2 - q)/4
    v = (u**2 + (2*k-18*t)*u + q)**2 + 64*t*u**3
    expected = 2**24*t**2*q**3*(m**2 - 4*t*k**3)
    return expand(discriminant(v, u) - expected)


def matched_node():
    r, l = symbols("r L")
    t = (4*r - 2*l)/64
    k = r - 7*t
    m = (-27*t**2 + 18*t*k + k**2)/4
    return (expand(2*k - 18*t - l),
            expand(m**2 - 4*t*k**3 - (k-9*t)**3*(k-t)/16))


if __name__ == "__main__":
    print(binary_results(), critical_result(), matched_node())
