"""Legendre coordinates of harmonic configurations and the normalized cusp."""
from sympy import cancel, expand, factor, symbols, sympify

X, l, a, b, h, u = symbols("X lambda alpha beta h u")


def branch():
    return expand(-X**2*(1-X**2)*(X**2-l)-X**2*(X**2-1)*(X**2-l))


def parameters(alpha=a, beta=b):
    alpha, beta = sympify(alpha), sympify(beta)
    return cancel((1-beta)/(1-alpha)), cancel(1/(1-alpha))


def two_pairs(lam, point):
    lam, point = sympify(lam), sympify(point)
    return cancel(1-1/point), cancel(1-lam/point)


def cusp(t=h):
    return 4*(t-1)**2, t*(t-3), t**3


def image():
    x, y, z = cusp()
    d = 512*z+144*x*y-128*y*y-27*x*x
    return factor(9*x-32*y), factor(d), expand(d*d-x*(9*x-32*y)**3)


def nodal(value=h):
    value = sympify(value)
    return cancel(2*(value+1)/(value-1))


if __name__ == "__main__":
    print("Legendre identity", branch())
    print("Normalization", image())
    print("Cusp and order", cusp(-3), nodal(-3))
