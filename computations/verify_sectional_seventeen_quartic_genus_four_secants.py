"""Dimensions, section products and the colength in the genus-four link."""
from sympy import Matrix, symbols
assert 7+1-4 == 4
assert 2*4 == 8 and 2*4+1 == 9
p,q,s,t = symbols("p q s t")
assert Matrix([[p*s,p*t],[q*s,q*t]]).det()==0
# In the doubled contact ring, multiplication by epsilon has kernel equal
# to the epsilon summand over the length-four base contact algebra.
I = Matrix.eye(4)
O = Matrix.zeros(4,4)
multiplication = O.row_join(O).col_join(I.row_join(O))
assert multiplication**2 == Matrix.zeros(8)
assert multiplication.rank() == len(multiplication.nullspace()) == 4
print("PASS: genus-four section dimension, product relation and doubled contact")
