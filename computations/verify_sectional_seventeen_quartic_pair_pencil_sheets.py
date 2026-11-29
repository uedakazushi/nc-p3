"""Check the split-sheet parity and the quadratic involution describing a free pair pencil."""
from itertools import product
from sympy import Matrix, expand, eye, symbols

# Each simple transverse section of a selected sheet contributes an odd number.
for first, second, other in product((1,3,5,7), (1,3,5,7), range(0,8,2)):
    assert first + second + other != 7
a,b,c,u,v = symbols("a b c u v")
T = Matrix([[a,b],[b,c]])
pair = Matrix([[-b,-c],[a,b]])
point = Matrix([u,v])
assert ((point.T*T*pair*point)[0]).expand()==0
assert (pair**2 + T.det()*eye(2)).applyfunc(expand).is_zero_matrix
assert [(g,7-f-2,4-g) for g,f in ((3,3),(4,5))] == [(3,2,1),(4,0,0)]
# Incidence of two graph components in R x P^1 and vertical fibers.
assert all(i+j>0 or k>0 for i,j,k in product(range(3),repeat=3) if i+j+k==2)
print("PASS: endpoint parity, polar involution, unused-sheet genus and connectivity budgets")
from sympy import discriminant
j,k,l,m,z,w,e = symbols("j k l m z w e")
assert expand(discriminant(e*(j*z+k)*(l*z+m),z) - e**2*(j*m-k*l)**2) == 0
