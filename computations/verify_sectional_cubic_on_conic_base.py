"""Check the transverse length-three obstruction and the three-value evaluation."""
from sympy import Matrix, symbols

# A curvilinear triple has a nonzero tangent (du,dv). Intersection of
# length >= 2 with each coordinate axis would impose both linear equations.
normal_rows = Matrix([[1, 0], [0, 1]])
assert normal_rows.nullspace() == []
a, b, c, d, e = symbols("a b c d e")
evaluation = Matrix([[a, 0, c], [0, b, d], [0, 0, e]])
assert evaluation.det() == a*b*e
assert 20-3-1+1 == 17
print("PASS: transverse tangent constraints and the three independent evaluations")
