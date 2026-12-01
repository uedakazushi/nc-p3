"""Check the normalized pencil and the intersection numbers of each diagonal."""
import sympy as sp

def intersection(left, right):
    return left[0]*right[0] - sum(x*y for x, y in zip(left[1:], right[1:]))

for i in (1, 2):
    diagonal = [1] + [(-1 if j//2 == i else 0) for j in range(6)]
    d0 = [1, 0, 0, -1, 0, -1, 0]
    assert intersection(diagonal, [5] + [-2]*6) == 1
    assert intersection(diagonal, d0) == 0
    for j in range(3):
        terminal = [2] + [0 if h == 2*j+1 else -1 for h in range(6)]
        assert intersection(diagonal, terminal) == int(i == j)

s,t,c,p,q,r = sp.symbols("s t c p q r")
a,b = sp.symbols("a b")
w = sp.Matrix([c*t,-c*s,a,b])
kernel = sp.Matrix([s,t,0,0])
lower = sp.zeros(4)
lower[2:,2:] = sp.Matrix([[p,q],[q,r]])
pencil = w*w.T+s*t*lower
assert pencil*kernel == sp.zeros(4,1)
for i, top in enumerate((c*t,-c*s)):
    # Principal minors of order three exhibit rank three at every interior point.
    minor = pencil.extract([i,2,3], [i,2,3]).det()
    assert sp.expand(minor - top**2*(s*t)**2*(p*r-q**2)) == 0
print("Both diagonal classes and the moving-kernel principal-minor identities hold.")

x,y,z,k,b = sp.symbols("x y z k b")
c1,c2,c3 = k*x*y-k*y*z+x*z, k*y*z+x*y-x*z, x*y-x*z-y*z
psi = sp.Matrix([x*c2*c3,y*c1*c3,z*c1*c2])
point = psi.subs({x:b,y:1,z:1})
directional = (b*psi.diff(x)+psi.diff(y)+psi.diff(z)).subs(z,1)
poly = sp.Matrix.hstack(psi.subs(z,1),directional,point).det()
incidence = sp.cancel(poly / ((y-1)*(k+1)*c1.subs(z,1)))
right1 = -k*y**2*(x-1)+x**2*(y-1)
right2 = -k*y+x*x*y-x*x+x
assert sp.expand(incidence.subs(b,1)-2*(x-1)*c2.subs(z,1)*right1) == 0
assert sp.expand(incidence.subs(b,k)-2*k**2*(x-k*y)*c3.subs(z,1)*right2) == 0
for residual in (right1,right2):
    assert sp.gcd_list(sp.Poly(residual,k).all_coeffs()) == 1
assert sp.expand(incidence.subs({b:1,k:1})-2*(x-1)*(x-y)*(x*y-x-y)*(x*y-x+y)) == 0
print("Both rational diagonal surfaces and the empty concurrent flag were checked.")
