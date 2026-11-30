"""Check the quotient column factorization and the eigenvector pencil identity."""

from sympy import Matrix, expand, symbols

q1,q2,l1,l2,x,y,z = symbols("q1 q2 l1 l2 x y z")
delta = Matrix([1,0,0,0])
w = Matrix([0,x,y,z])
columns = (q1*delta+l1*w).row_join(q2*delta+l2*w)
for i in range(1,4):
    assert expand(columns.extract([0,i],[0,1]).det()-(q1*l2-q2*l1)*w[i]) == 0
point = Matrix([x,y,z])
a = Matrix([y,z,x])
b = Matrix([z,x,y])
triple = point.row_join(a).row_join(b).det()
assert all(expand(e) == 0 for e in point.cross(a).cross(point.cross(b))-triple*point)
print("Verified cubic column factorization and the linear Pluecker eigenvector identity")
