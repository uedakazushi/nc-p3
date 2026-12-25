"""Actions on the family of elliptic quartic pencils and the residual pairs."""
from sympy import Matrix, cancel, factor, symbols

p, d, x = symbols("p d x")
J = Matrix([[-d*d, d**3], [d-2, d*d]])
R = Matrix([[1, -d*d], [1, -1]])
T = Matrix([[0, d*d], [1, 0]])


def value(matrix, u=p):
    return cancel((matrix[0, 0]*u+matrix[0, 1])
                  / (matrix[1, 0]*u+matrix[1, 1]))


def fixed(matrix):
    return factor((matrix[1, 0]*p+matrix[1, 1])*p
                  - (matrix[0, 0]*p+matrix[0, 1]))


def residual(u=p):
    return u**2*x*x + d*d*(d*d-u*u-2*u)*x + d*d*u*u


if __name__ == "__main__":
    print("J, R", value(J), value(R))
    print("forbidden orbits", [(v, value(J, v)) for v in (0, d, d*d, -d)])
    print("fixed polynomials", [fixed(m) for m in (J, R, J*R)])
