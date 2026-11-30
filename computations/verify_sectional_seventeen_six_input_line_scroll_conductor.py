"""Check the two elementary transforms, conductor, and its degree constraints."""
from math import comb
from sympy import Matrix, expand, symbols

n,g = symbols("n g")
square = 6+14*n+8*n**2
canonical = -8+2*g + n*(-10+2*g)
assert expand(1-g+(square-canonical)/2-4*(n+1)**2 - ((4-g)*n+4-2*g)) == 0
assert 4+2*3-2 == 8 and sum(min(7,comb(i+2,2)) for i in range(4)) == 17
assert [u for u in range(9) if u <= 5 and 8-u <= u-2] == [5]
for a in (2,3,4):
    assert 2*a + 8-2*a == 8 and 2*a-2 < 8
p,q,r = symbols("p q r")
u = Matrix([[p,q],[r,-p]])
assert (u**2 + u.det()*Matrix.eye(2)).applyfunc(expand) == Matrix.zeros(2)
print("PASS: line-scroll Riemann--Roch, cone marks, elliptic saturation and trace-free divisor")
