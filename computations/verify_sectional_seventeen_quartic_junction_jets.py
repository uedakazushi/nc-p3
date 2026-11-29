"""Check the determinant and polar identities used at the five-mark junction."""
from sympy import Matrix, symbols, expand
h,r,t,l,x,y,m,n,k = symbols("h r t l x y m n k")
a,b,c,d,e,f = symbols("a b c d e f")
block = r*Matrix([[a,b],[b,c]])+t*Matrix([[d,e],[e,f]])
schur = Matrix([[h*l,h*x,h*y],
                [h*x,block[0,0]+h*m,block[0,1]+h*n],
                [h*y,block[1,0]+h*n,block[1,1]+h*k]])
assert expand(schur.det()).coeff(h,1) == expand(l*block.det())
assert expand(block.det()).coeff(r,1).coeff(t,1) == a*f+c*d-2*b*e
assert block.det().subs(t,0) == (a*c-b*b)*r*r or expand(block.det().subs(t,0)-(a*c-b*b)*r*r)==0
print("PASS: junction Schur cubic and mixed coefficient of the rank-drop quadratic")
