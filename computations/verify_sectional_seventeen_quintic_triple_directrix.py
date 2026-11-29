"""Check the weighted trace sum, parity branches and conic pencil degree."""
from fractions import Fraction
from sympy import Matrix
for r in range(1, 14):
    cartan = Matrix(r, r, lambda i, j: -2 if i == j else int(abs(i-j) == 1))
    weights = Matrix([r-i for i in range(r)]).T
    assert list(weights*cartan) == [-r-1]+[0]*(r-1)
    assert Fraction(-2*r, r+1) > -2
    assert 2*r-(r+1) == r-1 < r
for degree, square in [(1, -1), (2, 0)]:
    assert [a for a in range(5) if 4*square <= 4*degree*a-5*a*a] == [0, 1]
assert [k for k in range(1, 5) if 2+2*k <= 5] == [1]
assert 5-2-2 == 1
print("PASS: weighted chain, constant-pair obstruction, index bounds and triple-line degree")
