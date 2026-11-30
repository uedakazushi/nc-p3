"""Check the sextic presentation, adjugate identity, and exceptional mark budgets."""

from itertools import product
from sympy import Matrix, expand, symbols

n, x, y, z = symbols("n x y z")
quadratic_presentation = 3*((n+2)*(n+1)-n*(n-1))/2
assert expand(quadratic_presentation-6*n-3) == 0
U = Matrix([[x, y, z], [y, z, 2*x], [z, 2*x, y]])
M = U.adjugate()
assert U.det() != 0
assert (M.adjugate()-U.det()*U).applyfunc(expand).is_zero_matrix
for k in (0, 1, 2):
    for missing_a, missing_b, missing_c in product(range(2), repeat=3):
        cost = missing_a+missing_b+(2-k)*missing_c
        if 12+cost <= 12:
            assert not (missing_a or missing_b)
            assert k == 2 or not missing_c
print("Checked the residual Hilbert polynomial, linear adjugate, and six-mark budgets")
