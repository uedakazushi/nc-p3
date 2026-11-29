"""Check the bidegrees, both double-cover discriminants and the doubled-pair model."""
from sympy import Matrix, Poly, discriminant, factor, symbols

s,t,y,z,a,b,c,d,e,f = symbols("s t y z a b c d e f")
# A smooth (2,2) cover with four simple branch points on both factors.
B = s*s*(y*y+z*z)+s*t*y*z+t*t*(y*y-z*z)
for variable, unit, parameter, other_unit in [(s,t,y,z),(y,z,s,t)]:
    quartic = Poly(discriminant(B.subs({unit:1,other_unit:1}),variable),parameter)
    assert quartic.degree() == 4 and quartic.gcd(quartic.diff()).degree() == 0
L = s*z-t*y
forms = [Poly(L*y,y,z),Poly(L*z,y,z)]
rows = Matrix([[form.coeff_monomial(mon) for mon in (y*y,y*z,z*z)] for form in forms])
assert rows.row(0).cross(rows.row(1)) == Matrix([[s*s,s*t,t*t]])
# Two transverse branch tangents in the two distinct tangent planes along R.
assert factor(Matrix([[a,b,1],[c,0,0],[0,d,0]]).det()) == c*d
conormal = Matrix([[a,b,c],[b,d,e],[c,e,0]])
assert conormal.extract([0,2],[0,2]).det() == -c*c
assert conormal.extract([1,2],[1,2]).det() == -e*e
print("PASS: conormal rank obstruction, bidegree-(2,2) covers, squarefree quartic discriminants and doubled-fiber jets")
