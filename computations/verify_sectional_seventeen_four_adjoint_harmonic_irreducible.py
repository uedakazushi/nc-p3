"""Certify absolute irreducibility of the plane-centre family on the harmonic curve."""
import sympy as sp

x, y, z, k, b = sp.symbols("x y z k b")
conics = (k*x*y-k*y*z+x*z, k*y*z+x*y-x*z, x*y-x*z-y*z)
psi = sp.Matrix((x*conics[1]*conics[2], y*conics[0]*conics[2], z*conics[0]*conics[1]))
direction = b*psi.diff(x)+psi.diff(y)+psi.diff(z)
det = sp.Matrix.hstack(psi,direction,psi.subs({x:b,y:1,z:1})).det()
original = sp.cancel(det/((y-z)*(k+1)*conics[0]))
harmonic = sp.Poly(sp.cancel((k+1)**2*original.subs(b,2*k/(k+1))/k),x,y,z)
assert harmonic.coeff_monomial(x**4*y**2).expand() == (2*(k+1)**2).expand()
assert harmonic.coeff_monomial(y**3*z**3) == -8*k**3
fibre = harmonic.as_expr().subs(k,2)
assert sp.expand(fibre.subs(y,0)-x**3*z**2*(18*x-17*z)) == 0
line = sp.Poly(-fibre.subs({y:x-1,z:1},simultaneous=True),x,modulus=5)
assert line==sp.Poly(x**6+x**5+2*x**4+2*x**3+x**2+x+1,x,modulus=5)
var = sp.Poly(x,x,modulus=5)
powers = [var]
for i in range(6):
    powers.append((powers[-1]**5).rem(line))
assert powers[2] == sp.Poly(x**5+2*x**3+x-2,x,modulus=5)
assert powers[3] == sp.Poly(-x**4-2*x**2+2*x,x,modulus=5)
assert powers[6] == var
assert all((powers[i]-var).gcd(line).degree()==0 for i in (2,3))
print("Primitive harmonic family, irreducible mod-5 line section and smooth rational point verified.")
