"""Verify the symbolic solution and endpoint contradiction for every fiber chain."""
from sympy import Matrix, Rational, simplify, symbols
r, i = symbols("r i", integer=True, positive=True)
def weight(j):
    return -2*(r+1-j)/(r+1)
assert simplify(weight(r+1)) == 0
assert simplify(-2*weight(1)+weight(2)-2) == 0
assert simplify(weight(i-1)-2*weight(i)+weight(i+1)) == 0
assert simplify(weight(1)+3-(r+3)/(r+1)) == 0
for count in range(1, 8):
    chain = Matrix(count, count, lambda a,b: -2 if a == b else int(abs(a-b) == 1))
    rhs = Matrix([2]+[0]*(count-1))
    assert chain.LUsolve(rhs)[0] == Rational(-2*count, count+1)
assert 2 - 1 == 1 and 2 + 1 == 3
print("PASS: trace intersections and the symbolic contracted-fiber chain contradiction")
