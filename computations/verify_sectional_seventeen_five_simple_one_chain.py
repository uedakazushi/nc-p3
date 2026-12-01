"""Check the single-chain line counts, incidence weights and axis classes."""
from fractions import Fraction
from itertools import product

assert Fraction(1)+4*Fraction(1, 3) <= Fraction(5, 2) < 2+3*Fraction(1, 3)
assert Fraction(1)+5*Fraction(1, 3) > Fraction(5, 2)
patterns = [(r, 4-r, corners) for r in range(1, 4) for corners in range(5)
            if 14-r*(4-r)+corners <= 10]
assert patterns == [(2, 2, 0)]
solutions = set()
for multiplicities in product(range(2), repeat=9):
    u00, u01, u10, u11, r0, r1, c0, c1, e = multiplicities
    b, a = u00+u01+r0, u00+u10+c0
    if b != u10+u11+r1 or a != u01+u11+c1:
        continue
    if a+b != r0+r1+c0+c1+2*e:
        continue
    if 3*(a+b)-sum(multiplicities)-e == 3:
        solutions.add((a,b,e,u00+u01+u10+u11,r0+r1+c0+c1))
assert solutions == {(1,1,0,1,2)}
print("Unique incidence pattern and axis bidegree (1,1); axis intersection at most two.")
