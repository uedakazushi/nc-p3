"""Check both cubic lifts on the original six sections and the boundary jets."""
import sympy as s
import cubic_cone_genus_two_cusp_double_joint_satellite_two_six as source
from verify_cubic_cone_genus_two_cusp_double_joint_satellite_two_six import quadrics

A,B,C,D,E,F = source.Y
r,c = source.rho,source.c
linear = B*F**2-D*(E-r*F)**2+c*E*F**2
square = C**2*F-2*C*D*E+4*r*C*D*F+D**3-4*r*D**2*E+4*r**2*D**2*F-4*A*F*(E-r*F)
for chart, cubic in [('linear',linear),('square',square)]:
    inputs = source.model(chart)['inputs']
    assert s.expand(cubic.xreplace(dict(zip(source.Y,inputs)))) == 0
L=B+3*r*C+(3*r**2+6*c)*D
q1,q2=quadrics('linear')
assert s.expand(q1.subs({F:0,E:2*D})+D*L+C**2)==0
res=s.factor((B-C**2/(4*D)).subs(B,(C**2-r*C*D+r**2*D**2)/(3*D)))
assert s.cancel(res-(C-2*r*D)**2/(12*D))==0
jet={E:-D**2/C,F:-3*D**3/C**2}
assert s.cancel(quadrics('square')[1].subs(jet)+4*D**4/C**2)==0
print("Both cubic lifts, generic boundary orders and linear conormal relation verified.")
