"""Verify the determinantal length and the loss in radial projection."""
import sympy as sp

n=sp.symbols('n')
choose2=lambda a:a*(a-1)/2
assert sp.expand(choose2(n+2)-3*choose2(n-2)+2*choose2(n-4))==12
minimum_directions=20-2*(3-1)-(3-1)
assert minimum_directions==14>12
print("Fourteen projected directions exceed the length-twelve minor scheme.")

"""Verify the direction residual length for a linear and a quadratic syzygy."""
import sympy as sp

n=sp.symbols('n')
b=lambda x:x*(x-1)/2
length=sp.expand(b(n+2)-3*b(n-1)+b(n-2)+b(n-3))
assert length==7
assert 20-7-6==7 and 20-(int(length)+6)==7
assert b(6)-7==8<9
print("Residual degree seven, seven radial-plane marks and the linear syzygy bound verified.")
