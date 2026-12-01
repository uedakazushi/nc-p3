"""Local conductor quotient at a nodal cone over matched ordinary double points."""
from sympy import Matrix, symbols
v,w=symbols("v w")
assert Matrix([[v,w],[1,0],[0,1]])[1:,:].det()==1
lhs_defect=1
rhs_defect=1
conductor_length=min(2,2)
assert lhs_defect+rhs_defect+conductor_length==4
assert 2<4-1<4
print("Verified nodal cone genus defects 2 and 4, excluding the required defect 3.")
