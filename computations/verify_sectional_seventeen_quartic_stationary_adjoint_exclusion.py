"""Check the adjoint obstruction on the pre-base-point conic-bundle resolution."""
from itertools import product

gram = ((9,7,3), (7,4,2), (3,2,0))  # H0, P, D
def product_of(a,b):
    return sum(x*y*gram[i][j] for i,x in enumerate(a) for j,y in enumerate(b))
canonical_adjoint = (1,0,-1)
m = (1,-1,0)
d = (0,0,1)
z0 = (2,-2,-1)
assert product_of(canonical_adjoint,m) == 1
assert product_of(canonical_adjoint,d) == 3
assert product_of(canonical_adjoint,z0) == -1
# In H0.T + 2p_a(T) + (-T^2) < 2, the third integer is positive.
solutions = [(h,g,n) for h,g,n in product(range(2),range(2),range(1,3))
             if h+2*g+n < 2]
assert solutions == [(0,0,1)]
print("PASS: unique possible negative curve and the adjoint intersection minus one")
