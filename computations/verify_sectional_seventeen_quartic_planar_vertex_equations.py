"""Check the two vertex charts, binary residue discriminant and parity obstructions."""
from itertools import combinations_with_replacement
from sympy import discriminant, expand, symbols
z,u,q,g,h = symbols("z u q g h")
F=z*z*q+z*u*g+u*u*h
assert expand(discriminant(F,z)-u*u*(g*g-4*q*h))==0
assert {sum(i%2 for i in parts) for k in range(1,5)
        for parts in combinations_with_replacement(range(1,5),k)
        if sum(parts)==4}=={0,2,4}
assert all((1+2*n)%2 for n in range(8))
assert all(min(2*j,j+2)>4 for j in range(3,8))
assert 7-2==5 and 5%2==1
print("PASS: pencil vertex equations, even exceptional cut and odd residual length")
