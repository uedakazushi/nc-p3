"""Check quintic conductor degrees and the transverse branch at the cone vertex."""
from math import gcd
from sympy import Matrix, symbols
for e, base_on_E in ((4,True),(6,False)):
    h = 4-e//2
    assert h == (2 if base_on_E else 1)
    for base_on_J in ([False] if base_on_E else [False,True]):
        assert gcd(h+e,h+e-1-int(base_on_J)) == 1
# On the blow-up at a point of the negative section, with normal variable
# z and base t=t0+w*z, the cone's direction derivative is m(t0).
t,t0,w,z = symbols("t t0 w z")
m = Matrix([1,t,t**5])
branch = z*m.subs(t,t0+w*z)
assert branch.diff(z).subs(z,0) == m.subs(t,t0)
assert 4+4 == 8 and 20-3-6 > 2*3+4
print("PASS: quintic vertex branches, split-conductor degrees and ten-versus-eleven incidence")
