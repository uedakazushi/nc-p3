"""The equianharmonic (2,2) curve of the two colours of isolated split.

Run python3 computations/verify_isolated_grid.py. Uses only exact polynomials.
The coefficient w is a primitive cube root and the curve is y^2 = 1 + 4*x^3.
"""

import sympy as sp

x, y, v, w = sp.symbols("x y v w")
d = 1 + 2*w
p = 1 + w
M = sp.Matrix([[1, w, w, w], [-1, -w, 2, -1],
               [1+w, 1+w, -1, 1+w], [w, w, w, 1]])
tensor = sp.kronecker_product


def reduce_polynomial(expr):
    """Normal form modulo the two monic equations, in this order."""
    expr = sp.rem(sp.expand(expr), y*y - 1 - 4*x**3, y)
    return sp.rem(expr, w*w + w + 1, w).expand()


def square_matrix():
    # Coordinates of X are (1,x), of Y are (v,1).
    return sp.Matrix.hstack(tensor(sp.Matrix([1, x]), sp.eye(2)),
                            -M*tensor(sp.eye(2), sp.Matrix([v, 1])))


def equation():
    return reduce_polynomial(square_matrix().det(method="berkowitz"))


def translate(t):
    """Return the pair of homogeneous coordinates of w^2*x(P+A)."""
    return sp.Matrix([w*w*(1+2*t*p*(t+p)-d*y), 2*(t-p)**2])


def square_values(sign=1):
    """Two tensors on the paths XY and YX. sign=-1 changes the vertical shift."""
    X = sp.Matrix([1, x])
    Y = translate(x)
    X_vertical = sp.Matrix([2*w*x*x, 1+sign*y])
    Y_horizontal = translate(w*x)
    return tensor(X, Y_horizontal), M*tensor(X_vertical, Y)


def minors(sign=1):
    a, b = square_values(sign)
    return [reduce_polynomial(a[i]*b[j] - a[j]*b[i])
            for i in range(4) for j in range(i)]


def substitution():
    """Substitute the translated pair into the determinant without division."""
    a, b = translate(x)
    f = equation()
    return reduce_polynomial(sum(f.coeff(v, i)*a**i*b**(2-i) for i in range(3)))


def chord():
    """Check B=(w^2-1)A=(0,-1) by the line from -A to w^2 A."""
    # The third point of the line has coordinates (0,1).
    # A=(p,d), -A=(p,-d), w^2 A=(w^2 p,d).
    return [reduce_polynomial(d**2 - (1+4*p**3)),
            reduce_polynomial((-d-1)*w*w*p - (d-1)*p)]


def main():
    f = equation()
    assert reduce_polynomial(M.det()) != 0
    assert reduce_polynomial(sp.discriminant(f, v) - 9*(4*x**3+1)) == 0
    assert reduce_polynomial(sp.discriminant(f, x) - 9*w*(4*v**3+1)) == 0
    assert not any(chord())
    assert substitution() == 0
    assert not any(minors())
    print("Verified the determinant, both discriminants, chord, curve and six minors.")


if __name__ == "__main__":
    main()
