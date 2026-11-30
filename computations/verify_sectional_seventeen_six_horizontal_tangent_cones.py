"""Verify the integral cubic and the two Schur forms on a conic component."""
from sympy import Matrix, diag, expand, eye, symbols, zeros

z,b,c,l,m,n = symbols("z b c l m n")
net = Matrix([[z,b,c],[b,l,m],[c,m,n]])
q = l*n-m**2
p = n*b**2-2*m*b*c+l*c**2
kernel = Matrix([q,m*c-n*b,m*b-l*c])
assert expand(net.det()-(z*q-p)) == 0
assert (net*kernel-Matrix([z*q-p,0,0])).applyfunc(expand) == zeros(3,1)

x,y,z,j = symbols("x y z j")
s,t = symbols("s t")
block = diag(Matrix([[z,-y],[-y,x]]),j)
assert expand(block.det()-j*(x*z-y**2)) == 0
assert (block.subs({x:s**2,y:s*t,z:t**2})*Matrix([s,t,0])).applyfunc(expand) == zeros(3,1)

v = Matrix([x,y,z])
a = Matrix(symbols("a:3"))
dot = a.dot(v)
tensor = a*v.T + v*a.T - dot*eye(3)
assert (tensor*v - a*v.dot(v)).applyfunc(expand) == zeros(3,1)
assert expand(tensor.det()-a.dot(a)*dot*v.dot(v)) == 0

# Test that the linear map L -> L(v)v on symmetric linear matrices is invertible.
rows = []
for i in range(3):
    for j in range(i,3):
        for k in range(3):
            form = zeros(3)
            form[i,j] = form[j,i] = v[k]
            coeffs = [expr.expand().as_poly(x,y,z) for expr in form*v]
            rows.append([poly.coeff_monomial(v[h]*v[g]) for poly in coeffs
                         for h in range(3) for g in range(h,3)])
assert Matrix(rows).rank() == 18
print("PASS: integral cubic kernel, conic block and unique polar Schur tensor")
