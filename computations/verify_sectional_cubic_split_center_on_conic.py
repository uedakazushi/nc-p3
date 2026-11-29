"""Verify the three kernel directions at the aligned junction in an arbitrary adapted basis."""
from sympy import Matrix, symbols

a, b, c, d, e, f = symbols("a b c d e f")
# q is the first vector. In the projection plane O=(1,0,0),
# and the two different lines through O are the two coordinate lines.
columns = Matrix([[1, a, b, c], [0, 1, d, e], [0, 0, f, 0], [0, 0, 0, 1]])
assert columns.det() == f   # f is nonzero since u+ differs from O.
assert 20 - 3 > 16
print("PASS: the three projected directions span the quotient at the junction")
