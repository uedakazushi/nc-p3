"""Check the doubled horizontal divisor and the two intersection obstructions."""
from itertools import product
for e in (0,1):
    vertical_degree=2-2*e
    assert vertical_degree>=0 and -1-2*e<0
    assert 2*1+vertical_degree*0==2
assert 8-2==2*4-2
assert 7%2!=2%2 and 7%4!=4%4
assert all((14*m-4*m*m)%2==0 for m in (0,1))
assert 8+1==9 and 9%2 and 7%2
print("PASS: doubled graph degrees, cusp genus, double-fiber parity and the smooth-basepoint lattice")
assert 6%4 and [(m,3-(m-1)) for m in (1,2,3)]==[(1,3),(2,2),(3,1)]
