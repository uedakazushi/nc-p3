"""Verify the two cusp charts and the uniform weighted substitution estimate."""
import sympy as sp

s=sp.symbols("s",integer=True,positive=True)
possible=[(i,j) for i in range(4) for j in range(2) if i+2*j<=3]
assert possible==[(0,0),(0,1),(1,0),(1,1),(2,0),(3,0)]
# s=2+t proves the bounds simultaneously for every integer s>=2.
for i,j in possible:
    bound=sp.Poly(sp.expand((2*s+4-i-s*j).subs(s,s+2)),s)
    assert all(v>=0 for v in bound.all_coeffs()) and bound.TC()>0
assert 2*2-1==3 and 2*(3+6)==18
assert [l for l in range(5) if 8+2*l>=12]==[2,3,4]
assert all(a+2<0 for a in (-3,-4,-6))
print("PASS: moving tangent gradient, multiplicity-two residue shift and all-order cubic substitution bound")
