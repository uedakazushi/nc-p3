"""Verify homogeneous terminal evaluations, including root collisions."""
import sympy as sp

x,y,z,u,v,k,b = sp.symbols('x y z u v k b')
c1 = k*x*y-k*y*z+x*z
d = (k+1)*b-k
quartics = [y*z*c1/k, x*z**2*(x-k*y), x**2*y*z,
            y*(k*x**2*y-k*y*z**2+x*z**2)/k, x**3*(y-z)]
points = [(b*(b+k),b,b+k), (b*(b+1),b+1,b)]
s2,s3 = b+k,b+1
h2,h3 = 2*b*k+b-k,b*k+2*b-k
num2,num3 = -k*(b-1),k*(b-k)
rows = [[k+1,k*(b+k),k*(b+k),b*k+1,-k**2*(b+k)],
        [k+1,k*(b-k),k*(b+1),b*k+2*k+1,k*(b+1)],
        [(k+1)*d,-k**2*h2,k*h2,2*b*k**2+2*b*k+b-2*k**2-k,k*h2],
        [(k+1)*d,k**2*(b-k),k**2*h3,b-k,-k**3*h3]]
for p,s,row in zip(points,[s2,s3],rows[:2]):
    for g,a in zip(quartics,row):
        assert sp.factor(g.subs(dict(zip([x,y,z],p)),simultaneous=True)
                         - b**3*s**2*a/k) == 0
charts = [{x:u,y:1,z:u*(1+v*u)}, {x:u*(k+v*u),y:u,z:1}]
for chart,n,h,scale,row in zip(charts,[num2,num3],[h2,h3],[k,1],rows[2:]):
    for g,a in zip(quartics,row):
        near = sp.Poly(g.subs(chart,simultaneous=True),u).nth(3)
        poly = sp.Poly(near,v)
        assert poly.degree() <= 1
        homogeneous = scale*(n*poly.nth(1)+h*poly.nth(0))
        assert sp.factor(homogeneous-a) == 0
assert [row[0] for row in rows] == [k+1,k+1,(k+1)*d,(k+1)*d]
print('all four primitive rows extend across their root collisions')
