"""Plane section of six bilinear forms. Plucker-linear 10 by 10 matrix over Q."""

from itertools import combinations_with_replacement, product
from sympy import Matrix, Poly, prod, symbols, zeros


def plane_matrix(forms):
    """Rows are the six forms, columns are x_i y_j, flattened as 4*i+j."""
    if forms.shape != (6, 12):
        raise ValueError("Expected six by twelve")
    x, y = symbols("x:3"), symbols("y:4")
    columns = [sum((x[i]*forms[:,4*i+j] for i in range(3)), zeros(6, 1))
               for j in range(4)]
    columns.extend(sum((y[j]*forms[:,4*i+j] for j in range(4)), zeros(6, 1))
                   for i in range(2))
    poly = Poly(Matrix.hstack(*columns).det(method="berkowitz"), *x, *y)
    assert all(m[2] > 0 and sum(m[:3]) == 4 and sum(m[3:]) == 2
               for m, c in poly.terms() if c)
    rows = [prod(m) for m in combinations_with_replacement(y, 2)]
    cols = [prod(m) for m in combinations_with_replacement(x, 3)]
    return Matrix([[poly.coeff_monomial(x[2]*r*c) for c in cols] for r in rows])


def verify():
    # First five coefficients of the product of a binary quadratic and cubic.
    forms = zeros(6, 12)
    for i, j in product(range(3), range(4)):
        forms[i+j, 4*i+j] = 1
    assert plane_matrix(forms).rank() == 10
    # On the chart x_2 = y_3 = 1 the only support is the pure power pair.
    # The last equation sets x_1=0; then y_2=y_0=0, y_1=-x_0 and x_0^2=0.
    forms[5, 11] = 0
    forms[5, 7] = 1
    assert plane_matrix(forms).rank() == 8
    # Require the product to be a multiple of the monic polynomial
    # with roots 0,...,4. x(0)y(1) is nonzero on exactly three splittings.
    forms[5, 7] = 0
    z = symbols("z")
    p = Poly(prod(z-i for i in range(5)), z)
    for i in range(5):
        forms[i, 11] = -p.nth(i)
    for j in range(4):
        forms[5, j] = 1
    assert plane_matrix(forms).rank() == 3
    print("PASS: plane section lengths 0, 2 (double), 7 (reduced) over Q")


if __name__ == "__main__":
    verify()
