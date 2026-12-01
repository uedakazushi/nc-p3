"""Check a simultaneous pair of triple fibres in the ten-point quadric family."""
import sympy as sp

u,z,w = variables = sp.symbols("u z w")
coordinates = sp.Matrix([u,u*z,u*z**2,1,w,w**2])
first = u+1
second = u*z**2+w**2+w
surface = u+1-(3*w-1)*(8*w-1)*(15*w-1)*(1+z)
common = 120*u*z**2-9*u+273*w
planes = (common+70*u*z,common-70*u*z)

def evaluate(form, point):
    return form.subs(dict(zip(variables,point)))

def gradient(form, point):
    return sp.Matrix([evaluate(form.diff(var),point) for var in variables])

dets = []
for sign, plane, other in zip((1,-1),planes,reversed(planes)):
    points = [(-1,sign*sp.Rational(t,t*t-1),sp.Rational(1,t*t-1)) for t in (2,3,4)]
    assert sp.Matrix.hstack(*[evaluate(coordinates,pt) for pt in points]).rank()==3
    slopes=[]
    for pt in points:
        assert all(evaluate(eq,pt)==0 for eq in (first,second,surface,plane))
        assert evaluate(other,pt)!=0
        jacobian=sp.Matrix.hstack(*[gradient(eq,pt) for eq in (first,second,surface)])
        assert jacobian.det()!=0
        normal=jacobian.inv()*gradient(plane,pt)
        slopes.append([normal[0],normal[1],1])
    dets.append(sp.Matrix(slopes).det())
assert dets==[-sp.Rational(23175437,100320),-sp.Rational(1136987,5280)]
print("Paired triple projection in the ten-point model:", *dets)
