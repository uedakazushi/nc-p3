"""Check unshared centers and the simple-base tangent specialization."""
from sympy import Matrix, symbols

profiles = [(1,2,2),(3,2,1),(1,4,3)]
assert [j-(3-h) for j,b,h in profiles] == [0,1,1]
# On a simple blowup C=(u=0), F=(v=0); derivative along F at their
# intersection equals the divided input displacement on C there.
u,v = symbols('u v')
a,b,c = symbols('a b c')
linear = Matrix([a,b,c])
displacement = u*(linear + v*Matrix([u,1,v]))
assert displacement.diff(u).subs({u:0,v:0}) == (displacement/u).subs({u:0,v:0})
print("PASS: unshared base-point counts and transverse first derivative")
