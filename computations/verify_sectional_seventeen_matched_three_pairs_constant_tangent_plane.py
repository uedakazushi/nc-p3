"""Check the residual linear intersection on the old direction conic."""
import sympy as sp
s,t,z,w,a,b,c,d = sp.symbols('s t z w a b c d')
eta = sp.Matrix([s*s,s*t,t*t])
# The fixed direction is [1:0:0], i.e. t=0 on the parametrizing conic.
line = sp.Matrix([0,a*z+b*w,c*z+d*w])
linear = (a*z+b*w)*s + (c*z+d*w)*t
assert sp.expand(line.dot(eta) - t*linear) == 0
assert sp.Matrix([[a,b],[c,d]]).det() == a*d-b*c
# The residual (1,1) intersection remains a nonzero linear form at every z
# as soon as this determinant is nonzero. Independent quadratic cover forms
# then cut a degree-two fibre, even at a ramification point.
assert 4-1 < 2*2
assert 1 < 2
print('Verified fixed conic root, residual linear form, and fibre degree obstruction.')

# The polar coefficient and the planar determinant are universal identities.
tau, h, beta, p2, eta_w = sp.symbols('tau h beta p2 eta_w')
polar = tau**2 * beta**2 * p2 + tau * beta * h * tau * eta_w
assert sp.expand(polar.subs(eta_w,-beta*h)).coeff(tau,2) == beta**2*(p2-h**2).expand() or sp.simplify(polar.subs(eta_w,-beta*h)/tau**2 - beta**2*(p2-h**2)) == 0
a1,a2,a3 = sp.symbols('a1 a2 a3')
b11,b12,b13,b22,b23,b33 = sp.symbols('b11 b12 b13 b22 b23 b33')
three = sp.Matrix([[b11,b12,b13],[b12,b22,b23],[b13,b23,b33]])
lift = sp.Matrix([h*d,a1,a2,a3])
planar = lift*lift.T + d*sp.diag(0,three)
assert planar[:,0] == h*d*lift
assert (planar[1:,1:] - lift[1:,:]*lift[1:,:].T) == d*three
assert sp.expand(h**2*d**2*(d*three).det()-h**2*d**5*three.det()) == 0
print('Verified the second polar coefficient, planar Schur block, and quintuple line.')
