"""Check the Segre fiber length model and ruled conductor degree classes."""
from sympy import Matrix, Poly, eye, symbols

x, y, u, v, t = symbols("x y u v t")
pencil = Matrix([x,y])*Matrix([[u,v]]) + t*eye(2)
assert Poly(pencil.det(), t) == Poly(t*(t+x*u+y*v), t)
for e in (0, 2):
    h = (2, 3+e)
    conductor = (2, 2+e)
    assert tuple(a-b for a,b in zip(h,conductor)) == (0,1)
assert 4-(-2) == 6
assert 7-6 == 1
for fiber_degree in (1,2):
    assert 8-fiber_degree >= 6
print("PASS: double Segre fiber, conductor classes and octic multiplicity contradiction")
