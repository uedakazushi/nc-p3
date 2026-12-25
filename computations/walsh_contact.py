"""Ruling coordinates and the contact system of an elliptic octic."""

from itertools import combinations
import sympy as sp

from walsh_projection import GRAM, V, PROJECTION, Q, pole, wedge


def rulings():
    """Work in W=P plus P-perp. Coordinates on both projective lines."""
    a, b, c, d, h, k = sp.symbols('a b c d h k')
    e, f, g, j = sp.eye(4).columnspace()
    s, t, other, opposite = e+a*f, g+b*j, e+c*f, g+d*j
    kernel = wedge(s, t+h*e+k*f)
    z = wedge(other, opposite)
    return (a, b, c, d, h, k), kernel, z


def binary_discriminant(forms):
    """Binary forms are rows of a matrix of two columns."""
    return sp.prod(forms[[i, j], :].det()**2
                   for i, j in combinations(range(forms.rows), 2))


def incidence():
    variables, w, z = rulings()
    return (w.T*GRAM*z)[0].factor()


def residual():
    """Plane with first vector e+a*f and second vector g+b*j+u*e+v*f."""
    a, b, c, d, u, v = sp.symbols('a b c d u v')
    e, f, g, j = sp.eye(4).columnspace()
    second = wedge(e+a*f, g+b*j+u*e+v*f)
    moving = wedge(e+c*f, g+d*j)
    return (moving.T*GRAM*second)[0].factor()


def contact():
    """The normalized square in the projected coordinates."""
    _, w, _ = rulings()
    n = PROJECTION*w
    return (-2*(n.T*Q*n)[0]).factor()


if __name__ == '__main__':
    print('Rulings and residual:', incidence(), residual())
    print('Contact square:', contact())
    print('Degree on the section space:', 2*4*3)
