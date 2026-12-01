"""Eliminate every exterior triple-line candidate in the affine plane family."""
from itertools import combinations
from pathlib import Path
from runpy import run_path
from sympy import Matrix, Poly, QQ, cancel, gcd, groebner, symbols

family = run_path(str(Path(__file__).with_name(
    "verify_sectional_seventeen_contracted_multiplication.py")))
forms = family["forms"]
x, y, z, t = (family[q] for q in ("x", "y", "z", "t"))
u = symbols("u")


def binary_matrix(forms, degree):
    return Matrix([[Poly(f, x, y).coeff_monomial((degree-i, i))
                    for i in range(degree+1)] for f in forms])


def three_minors(matrix):
    return [matrix.extract(rows, cols).det().expand()
            for rows in combinations(range(matrix.rows), 3)
            for cols in combinations(range(matrix.cols), 3)]


for r in [0, 1, 2]:
    fixed = x**2 if r == 0 else x*y
    restrictions = [cancel(f.subs(z, r*x)/fixed) for f in forms]
    assert all(Poly(h, x, y).total_degree() == 2 for h in restrictions if h != 0)
    assert Poly(gcd(three_minors(binary_matrix(restrictions, 2))), t).degree() == 0

for r in [1, 2]:
    A = x+u*y
    substitution = {x: x*A, y: y*A, z: r*x**2}
    restrictions = [cancel(f.subs(substitution, simultaneous=True)/(x**2*y*A**2))
                    for f in forms]
    assert all(Poly(h, x, y).total_degree() == 3 for h in restrictions)
    matrix = binary_matrix(restrictions, 3)
    assert all(Poly(h, u).degree() <= 2 for h in matrix if h != 0)
    assert list(groebner(three_minors(matrix), u, t, domain=QQ)) == [1]
print("Three lines and both conic pencils excluded over the entire affine parameter line.")
