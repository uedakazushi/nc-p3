"""Check the three-point interpolation orders and the residual tangent conic."""
import sympy as sp

u, t, r, s, z, d, b, c = sp.symbols('u t r s z d b c')
lagrange = (u*(u-t), t*(t-u), u*t)
assert sp.expand(sp.prod(lagrange)+u**2*t**2*(u-t)**2) == 0
residual = d*r*s+z*(b*r+c*s)
assert sp.factor(sp.hessian(residual,(r,s,z)).det()) == 2*b*c*d
print('Verified interpolation multiplicities and residual tangent conic determinant.')
