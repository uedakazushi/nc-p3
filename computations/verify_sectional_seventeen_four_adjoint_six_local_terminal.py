"""Check the terminal-plane determinant and multiplication on the odd A1 module."""
import sympy as sp

r, s, a, b, c, t, z, j, h = sp.symbols('r s a b c t z j h')
w = sp.Matrix([a, b, c])
block = r*s*sp.eye(3) + w*w.T
assert sp.expand(block.det() - (r*s)**2*(r*s+a**2+b**2+c**2)) == 0
# On the odd basis x,y, multiplication by j=xy h has this matrix.
odd = sp.Matrix([[0, z*h], [t*h, 0]])
assert (j*sp.eye(2)-odd).det() == j**2-t*z*h**2
assert odd.subs(z, 0) == sp.Matrix([[0, 0], [t*h, 0]])
print('Verified the quadratic rank-drop determinant and the local odd-module presentation.')
