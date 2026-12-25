"""The Plücker double cover and symplectic orthogonal on four sections."""

from itertools import combinations
import sympy as sp

PAIRS = list(combinations(range(4), 2))
GRAM = sp.Matrix([[sp.LeviCivita(*a, *b) for a in PAIRS] for b in PAIRS])
V = sp.Matrix([1, 0, 0, 0, 0, 1])
REFLECTION = sp.eye(6)-2*V*V.T*GRAM/(V.T*GRAM*V)[0]
PROJECTION = sp.Matrix.hstack(*(V.T*GRAM).nullspace()).T*GRAM
Q = (PROJECTION*GRAM.inv()*PROJECTION.T).inv()


def skew(z):
    m = sp.zeros(4)
    for (i, j), x in zip(PAIRS, z, strict=True):
        m[i, j], m[j, i] = x, -x
    return m


def wedge(x, y):
    return sp.Matrix([x[i]*y[j]-x[j]*y[i] for i, j in PAIRS])


def pole(z):
    return (V.T*GRAM*z)[0]


def coordinate_plane():
    s, t, u, v = sp.symbols('s t u v')
    a = sp.Matrix([1, 0, s, t])
    b = sp.Matrix([0, 1, u, v])
    return a, b, wedge(a, b)


if __name__ == '__main__':
    a, b, w = coordinate_plane()
    print('Ranks:', GRAM.rank(), PROJECTION.rank(), Q.rank())
    print('Branch:', pole(w))
    print('Other plane:', list(REFLECTION*w))
    print('Same image:', PROJECTION*REFLECTION == PROJECTION)
