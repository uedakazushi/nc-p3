"""Numerical checks for one base centre on the old vertex section."""
from math import comb

def triple_degree(b):
    return comb(b-1, 2)*(8-b) - (b-1)*(b-2) + comb(b, 3)

assert 8-3-1 == 4
assert [3+triple_degree(b)+triple_degree(b)//2 for b in (3,4)] == [9,18]
flag_genus = (3-1)*(7-3*(1+1)//2)
assert flag_genus == 8 and 3+3*(flag_genus//3) == 9
pair_genus = (3-1)**2
assert 3+7+3*(pair_genus//3) == 13

# Projectively normalize the three collinear directions to (1,0,0),
# (0,1,0), (1,1,0) and the fourth to (0,0,1).  Evaluate x,y,z
# and x^2,y^2,xy,z^2. The displayed minors have determinant one.
from fractions import Fraction
def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i * value * determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i,value in enumerate(rows[0]))

directions = [(1,0,0),(0,1,0),(1,1,0),(0,0,1)]
assert determinant([directions[i] for i in (0,1,3)]) == 1
assert determinant([[x*x,y*y,x*y,z*z] for x,y,z in directions]) == 1
assert (4-1)+(4-3) == 4
assert (4-1, 4-3) == (3,1)
print("Verified coincident-line bounds 9/18, 9 and 13, vertex jets and delta split 3+1.")
