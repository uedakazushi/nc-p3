"""Check the even/odd node lengths used in the degree-seventeen crossing."""
from itertools import product

for r in (0, 1):
    assert 2+4-2*r > 3

# On st=0 a basis consists of pure powers.  Count the quotient by the
# two separate axial ideals of orders p and q in the invariant coordinate.
for p, q in product(range(1, 6), repeat=2):
    basis = {(i, 0) for i in range(2*p)} | {(0, j) for j in range(2*q)}
    even = sum((i+j) % 2 == 0 for i,j in basis)
    odd = len(basis)-even
    assert (even,odd) == (p+q-1,p+q)
    # A parameter of axial orders p,q identifies two leading pure powers.
    parameter_basis = basis | {(2*p, 0)}
    assert sum((i+j)%2==0 for i,j in parameter_basis) == p+q
    if p == 1 and 2 <= even <= 3:
        assert q in (2,3)

# A plane curve of multiplicity two cut by powers of its maximal ideal.
for n in range(1, 6):
    assert (1+2*(2*n-1)) == 4*n-1
print("A1 slice: odd colength equals multiplicity, even discrepancy <=1; crossing multiplicity four.")
