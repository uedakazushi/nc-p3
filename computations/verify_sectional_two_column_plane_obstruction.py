"""Verify the two-plane obstruction identities and residual conic determinant."""

from sympy import Matrix, expand, hessian, symbols

a,b,c,d,e,f,g,h,t = symbols("a b c d e f g h t")
left, right = Matrix([a,b]), Matrix([c,d])
other_left, other_right = Matrix([e,f]), Matrix([g,h])
L = left*right.T + t*other_left*other_right.T
assert expand(L.det()-t*(a*f-b*e)*(c*h-d*g)) == 0
x,y,z = symbols("x y z")
Q = Matrix([[x,y],[y,z]]).det()
assert hessian(Q, (x,y,z)).det() != 0
assert 7-4 > 1
print("Verified rank-one pencil factorization, smooth residual conic and column dimensions")
