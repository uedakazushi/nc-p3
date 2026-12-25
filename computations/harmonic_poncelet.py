"""A cyclic pencil of conics and a Poncelet hexagon at the nodal boundary."""
from sympy import Matrix, cancel, factor, symbols

t, k, r, s, h = symbols("T lambda r s h")


def pencil():
    # Remainders modulo T(T-1)(T-lambda) in the cyclic basis.
    a = Matrix([[0, 0, 0], [1, 0, -k], [0, 1, 1+k]])
    b = Matrix([[0, 0, 1], [0, 1, 1+k], [1, 1+k, (1+k)**2-k]])
    return b*(t*Matrix.eye(3)-a)


def nodal():
    return Matrix([[0, t-1, 0], [t-1, 1, 0], [0, 0, t]])


def tangency():
    line = Matrix([2, -r*s, r+s])
    d = nodal().subs(t, h)
    return cancel(h*(line.T*d.inv()*line)[0])


def step():
    return Matrix([[0, 1], [-1, 2*(h+1)/(h-1)]])


if __name__ == "__main__":
    print("Pencil", factor(pencil().det()))
    print("Tangency", factor(tangency().subs(h, -3)))
    m = step().subs(h, -3)
    print("Triple and sixth steps", m**3, m**6)
