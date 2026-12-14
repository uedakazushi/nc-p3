"""Polynomial identities for the two normal marks and the stabilizer table."""
from sympy import Matrix, Poly, cancel, diff, symbols

a, B, C, y, t, v, w, u = symbols('a B C y t v w u')
ap = a/(4*a-1)
b = B*y+C*t
P, Pp = a*y*b, a*t*b
s, sp = diff(P,y)-b, diff(Pp,t)-a/ap*b
c, cp = (1-a)/2, (1-ap)/2
d, dp = a**2*B*y-c*diff(P,y), ap*a*C*t-cp*diff(Pp,t)

# Terms in X, x^2, x for x'=-x+a*b before the common final rescaling.
for value in (s+sp+a*b, ap/a*(a-c)-cp, ap/a*(-d-a*a*b)-ap*sp+a*cp*b+dp,
              ap/(4*ap-1)-a):
    assert cancel(value) == 0

# The quadratic translations f=y,t have these three coefficient vectors.
def coefficients(poly):
    p = Poly(poly,y,t)
    return Matrix([p.nth(i,2-i) for i in [2,1,0]])


def shifts(ell, b):
    P = ell*b
    s = diff(P,y)-b
    return Matrix.hstack(coefficients(P+s*y),coefficients(s*t))


L = shifts(a*y,y+t)
assert L == Matrix([[3*a-1,0],[2*a-1,2*a-1],[0,a-1]])
assert shifts(a*y,t) == Matrix([[0,0],[2*a-1,0],[0,a-1]])
assert shifts(a*y,y) == Matrix([[3*a-1,0],[0,2*a-1],[0,0]])
assert shifts(t,y).row_join(coefficients(t**2)).det() != 0
assert shifts(t,t).row_join(coefficients(y**2)).det() != 0
# The two lines of translations are exchanged when variables are swapped.
M = L.subs(a,ap)
for j in range(2):
    swapped = Matrix([L[2,j],L[1,j],L[0,j]])
    assert cancel(M.row_join(swapped).det()) == 0

# Stabilizer shear when ell=b=t, e=v*y^2.
def shear(z,Y):
    return v*(2*z*Y+(z*z+2*z)*t)


f = shear(w,y)
assert (v*(y+w*t)**2-v*y*y+t*t*diff(f,y)-t*f).expand() == 0
assert (shear(u,y+w*t)+f-shear(u+w,y)).expand() == 0
print('PASS: exchange coefficients, involution, translation spaces and shear group')
