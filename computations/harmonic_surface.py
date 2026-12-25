"""The rational elliptic surface over the double cover selecting a marked point."""
from sympy import Matrix, Rational, cancel, diag, expand, prod, symbols

a, b, c, x, z = symbols("a b c x z")
r, s, t = symbols("r s t")


def conic():
    # Write c=-b^2, a^2+2ab=1.
    return expand((x+b*b-(a*x+b)**2+a**2*x*(x-1))
                  -(1-a**2-2*a*b)*x)


def tangent():
    sigma = r+s+t
    pair = r*s+r*t+s*t
    return expand(prod(z+y*y for y in (r, s, t))-(r*s*t-sigma*z)**2-z*(z-pair)**2)


def cartan(n):
    return Matrix(n, n, lambda i, j: -2 if i == j else int(abs(i-j) == 1))


def lattice():
    T = diag(Matrix([[0, 1], [1, -1]]), *[cartan(k) for k in (1, 1, 1, 1, 3)])
    meet = Matrix([1, 0, 0, 0, 0, 0, 0, 1, 0])
    height = 1+(meet.T*T.inv()*meet)[0]
    return T.det(), height, abs(T.det())*height/4


def middle():
    return cancel((c-Rational(1, 2))**2-c*(c-1))


if __name__ == "__main__":
    print("Conic and tangent", conic(), tangent())
    print("Infinity product", middle())
    print("Determinant, marked height, determinant with a half", lattice())
