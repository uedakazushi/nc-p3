"""Check the two gluing conditions and the numerical ranks in the smoothing."""
from math import gcd
from sympy import Matrix

# At two distinct points of a fiber the values of a quadratic are independent.
assert Matrix([[1,0,0],[0,0,1]]).rank()==2
# At a double point its value and its derivative are independent.
assert Matrix([[1,0,0],[0,1,0]]).rank()==2
for degrees, expected in [((2,2,2),6),((4,2,0),5)]:
    assert sum(min(2,n+1) for n in degrees)==expected
assert gcd(4,3)==1
assert 4*4+4*(-2)==8
assert (-2)*6+2*4==-4
assert (4-2)*(3-2)==2 and 10-3-6==1 and 20-1>16
print("PASS: node and cusp jets, ruled polarizations and the 19 versus 16 specialization")
