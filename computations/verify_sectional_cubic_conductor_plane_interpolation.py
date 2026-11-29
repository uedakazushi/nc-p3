"""Verify the rank-one interpolation identity and the forced cross block."""
from sympy import Matrix, symbols

b, q, c = symbols("b q c")
column = Matrix([b, q, c])
rank_one = column*column.T
assert rank_one[0, 0]*rank_one[:, 1] == rank_one[0, 1]*rank_one[:, 0]
h, f, g, m = symbols("h f g m")
cross = Matrix([[h*f, h*g], [m*f, m*g]])
assert cross*Matrix([-g, f]) == Matrix([0,0])
assert len({(j, 4-j) for j in range(3) if 4-j+1 <= 3}) == 1
print("PASS: cubic cancellation on marks and factorization of the two-column block")
