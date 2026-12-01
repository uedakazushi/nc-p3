"""Check the reciprocal plane flags, exceptional fibre directions, and their resultants."""
import sympy as sp

x,y,z,u,v,k,b = sp.symbols("x y z u v k b")
C = (k*x*y-k*y*z+x*z,k*y*z+x*y-x*z,x*y-x*z-y*z)
P = (-x*C[1]*C[2],-k*y*C[0]*C[2],z*C[0]*C[1])
d = b*(k+1)-k
at_b = [f.subs({x:b,y:1,z:1}) for f in P]
assert sp.factor(at_b[0]/at_b[2]) == b/d or sp.cancel(at_b[0]/at_b[2]-b/d) == 0
assert sp.cancel(at_b[1]/at_b[2]) == 1
for i, (chart, numerator,denominator, target) in enumerate([
    ({x:1,y:v*u,z:u},1,2,1),
    ({x:u,y:1,z:v*u},2,0,1),
    ({x:v*u,y:u,z:1},0,1,1/k)
]):
    tangent = sp.Poly(C[i].subs(chart,simultaneous=True),u).nth(1)
    root = sp.solve(tangent,v)[0]
    ratio = sp.cancel(P[numerator].subs(chart,simultaneous=True)/P[denominator].subs(chart,simultaneous=True))
    ratio = sp.cancel(ratio.subs(u,0))
    assert sp.cancel(ratio.subs(v,root)-target) == 0
bad2=(b-1)*(b+k)*((2*k+1)*b-k)
bad3=(b-k)*(b+1)*((k+2)*b-k)
assert sp.gcd(bad2,bad3)==1
assert sp.factor(sp.resultant(bad2,bad3,b)) != 0
for i,point in ((1,(b,b/(b+k),1)),(2,(b+1,(b+1)/b,1))):
    at=dict(zip((x,y,z),point))
    assert sp.cancel(C[i].subs(at)) == 0
    val=sp.factor((x*(y-z)*y*z*C[0]/k).subs(at))
    numerator,denominator = sp.fraction(val)
    bad=b*d*k*(k+1)*(bad2 if i==1 else bad3)
    for polynomial in (numerator,denominator):
        for prime,_ in sp.factor_list(polynomial)[1]:
            assert sp.rem(bad,prime,b,k)==0
print("Reciprocal flags, independent single-node rows and the seven parameter curves verified.")
assert sp.expand(bad3.subs(b,1)-4*(1-k)) == 0
assert sp.expand(bad2.subs(b,k)-4*k**3*(k-1)) == 0
