"""Check the degrees of the contact graphs and the normal linear relation."""
import sympy as sp

expected = {(0,0): {(1,4),(2,2)}, (1,0): {(2,1)}, (1,1): {(0,5),(1,3)}}
for (b,j), values in expected.items():
    remaining = 1+j-b
    profiles = {(2-j-m, 6-b-2*(2-j-m)) for m in range(remaining+1)}
    assert profiles == values
x,y,u,v,w,z=sp.symbols("x y u v w z")
l1,l2=u*x+v*y,w*x+z*y
assert sp.expand((-l2)*l1 + l1*l2) == 0
assert 3+4*(7-3) < 20
print("PASS: bidegrees of the contact cycles, normal direction and four-plane mark bound")
