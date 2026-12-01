"""Check dominance of ordered pairs of triple fibres for the degree-eight plane model."""
from itertools import combinations

import sympy as sp

a,b,c,d = variables = sp.symbols("a b c d")
quadrics = sp.Matrix([x*y for x,y in combinations(variables,2)])
F = (a+b)*(c+d)
G = (a+2*c)*(b+3*d)
M = (a*c+3*a*d+4*b*c)/4
N = (2*a*c+5*a*d+12*b*c)/12
surface = a*(13*a*b+28*a*c+15*a*d+8*b**2+38*b*c+20*c**2+10*d**2)
triples = [[(-2,2,1,1),(3,-3,1,1),(2,1,-1,1)],
           [(-2,2,1,2),(6,-6,1,2),(4,1,-2,2)]]

def value(form,point):
    return form.subs(dict(zip(variables,point)))

def grad(form,point):
    return sp.Matrix([value(form.diff(var),point) for var in variables])

assert all(value(surface,list(sp.eye(4)[:,j]))==0 for j in range(4))
forms = [F,G,M,N]
coefficients = sp.Matrix([[sp.Poly(form,*variables).coeff_monomial(q)
                           for q in quadrics] for form in forms])
assert coefficients.rank()==4
dets = []
for points,linear,unit in zip(triples,(M,N),(N,M)):
    assert sp.Matrix.hstack(*[value(quadrics,p) for p in points]).rank()==3
    slopes = []
    for point in points:
        assert all(value(eq,point)==0 for eq in (surface,F,G,linear))
        assert value(unit,point)!=0
        system = sp.Matrix.hstack(*(grad(eq,point) for eq in (F,G,surface)))
        assert system.rank()==3
        solution = system.gauss_jordan_solve(grad(linear,point))[0]
        slopes.append([solution[0],solution[1],1])
    dets.append(sp.Matrix(slopes).det())
assert dets==[-sp.Rational(343,32),-sp.Rational(650,63)]
print("Both six-point sections are transverse; tangent-plane determinants",*dets)
