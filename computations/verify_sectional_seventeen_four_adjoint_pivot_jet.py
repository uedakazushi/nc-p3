"""Check conic first-jet separation and the residual condition at an ordinary node."""
import sympy as sp

x,y,z,a,b,c,d = sp.symbols("x y z a b c d")
conics=(x*x,y*y,z*z,x*y,x*z,y*z)
a_point={x:1,y:0,z:0}
b_point={x:0,y:1,z:0}
evaluation=sp.Matrix([[q.subs(a_point) for q in conics],
                      [q.subs(b_point) for q in conics],
                      [(a*q.diff(y)+b*q.diff(z)).subs(a_point) for q in conics],
                      [(c*q.diff(x)+d*q.diff(z)).subs(b_point) for q in conics]])
# d is nonzero. At least one of a,b is nonzero.
assert evaluation[:,[0,1,3,5]].det() == a*d
assert evaluation[:,[0,1,4,5]].det() == b*d
# At X*Y=S^2, quotienting by X,Y leaves 1,S.
S,X,Y=sp.symbols("S X Y")
groebner=sp.groebner([X*Y-S**2, X, Y], X,Y,S)
assert groebner.reduce(S**2)[1] == 0 and groebner.reduce(S)[1] == S
print("Verified the four independent centre jets and the one remaining node direction.")
