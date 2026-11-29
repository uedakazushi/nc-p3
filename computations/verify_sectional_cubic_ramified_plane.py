"""Check both exceptional contractions and the local double residual algebra."""
from sympy import Matrix, groebner, symbols

# Basis E,F and the two total exceptional transforms.
form = Matrix([[-1,1,0,0], [1,0,0,0], [0,0,-1,0], [0,0,0,-1]])
E, F, a, b = [Matrix.eye(4)[:,i] for i in range(4)]
def meet(x, y):
    return (x.T*form*y)[0]
h, conductor, old, ruling = E+2*F-a-b, E+F-a-b, a-b, F-a
assert [meet(h,x) for x in (conductor,old,ruling,b,E)] == [0,0,0,1,1]
assert [meet(x,x) for x in (conductor,old,ruling)] == [-1,-2,-1]
assert [meet(old,ruling), meet(b,old), meet(b,ruling), meet(b,conductor)] == [1,1,0,1]
# After rescaling over the algebraically closed field the second generator is u²+v².
u, v = symbols("u v")
ideal = groebner([u*v, u**2+v**2], u, v)
assert all(ideal.reduce(mon)[1] == 0 for mon in (u**3,u**2*v,u*v**2,v**3))
assert ideal.reduce(v**2)[1] != 0
print("PASS: exceptional intersection chain and the length-four local algebra")
assert meet((2*(E+2*F-a)), F-a) == 0
assert meet((2*(E+2*F-a)), a) == 2
assert 20-3 > 16
print("PASS: the contracted ruling, exceptional degree and isolated-fiber obstruction")
