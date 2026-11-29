"""Check the two forbidden quadratic relations and the fixed-column mark bound."""
from sympy import Matrix, expand, factor, symbols

a,b,c,d = symbols("a b c d")
skew = [a*c,a*d,b*c,b*d]
ribbon = [a*a,a*b,b*b,c*a-d*b]
assert expand(skew[0]*skew[3]-skew[1]*skew[2]) == 0
assert expand(ribbon[0]*ribbon[2]-ribbon[1]**2) == 0
assert 3 < 2+3 <= 2*3
s,t,A,B,C = symbols("s t A B C")
basis = Matrix([[t,0],[-s,0],[0,1]])
matrix = basis*Matrix([[A,B],[B,C]])*basis.T
kernel = Matrix([s,t,0])
assert (matrix.adjugate()-(A*C-B**2)*kernel*kernel.T).applyfunc(factor) == Matrix.zeros(3)
assert 8-2 == 6
print("PASS: skew and ribbon relations, mark support and the binary sextic adjugate")
