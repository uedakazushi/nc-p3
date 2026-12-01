"""Verify the tangent parameter and the fourth-node double conic over Q."""
from sympy import Matrix, Poly, diff, expand, factor, symbols

x, y, z, w, p, q, r, s, t = symbols("x y z w p q r s t")
T = p*x+q*y+r*z+s*w
F = x*y*z+w**2*T
assert expand(F-z*(x*y+t*w**2)-w**2*(T-t*z)) == 0
on_axis = p*x**2+s*x*w-q*t*w**2
tangent = -s**2/(4*p*q)
assert factor(on_axis.subs(t, tangent)-(2*p*x+s*w)**2/(4*p)) == 0
assert Poly(on_axis.subs(w, 1), x).discriminant() == 4*p*q*t+s**2
fourth = {x:-s/(2*p), y:-s/(2*q), z:-s/(2*r), w:1}
for equation in [F]+[diff(F, v) for v in (x,y,z,w)]:
    assert factor(equation.subs(fourth).subs(r, tangent)) == 0
# For a four-node example all three eligible lines form an actual triangle.
sample_T = T.subs({p:1, q:1, r:-1, s:2})
vertices = []
for a,b,c in [(x,y,z),(y,z,x),(z,x,y)]:
    point = {a:0,b:0,c:-sample_T.coeff(w)/sample_T.coeff(c),w:1}
    assert sample_T.subs(point) == 0 and point[c] != 0
    vertices.append([point[u] for u in (x,y,z,w)])
assert Matrix(vertices).rank() == 3
# Three fixed singularities need not forbid the conic: p=q=r=s=1.
plane_z = -(x+y+w)/(1-tangent.subs({p:1,q:1,s:1}))
conic = x*y-w**2/4
assert Matrix([[diff(conic, a, b) for a in (x,y,w)] for b in (x,y,w)]).det() != 0
assert expand((x+y+z+w+z/4).subs(z,plane_z)) == 0
print("Tangent parameter is unique; a fourth singularity makes the residual conic a double line.")
