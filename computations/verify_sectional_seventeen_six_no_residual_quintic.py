"""Check the distinct and nonreduced versions of the binary-quadratic secant test."""
import sympy as sp

a,b,z = sp.symbols("a b z")
basis = [sp.Integer(1), z, z*z]
# The proper base point is sent to infinity. Evaluation there is the z^2 coefficient.
infinity=sp.Matrix([[0,0,1]])
values = lambda t: sp.Matrix([[f.subs(z,t) for f in basis]])
derivative = sp.Matrix([[sp.diff(f,z).subs(z,a) for f in basis]])
assert sp.expand(infinity.col_join(values(a)).col_join(values(b)).det()) == b-a
assert infinity.col_join(values(a)).col_join(derivative).det() == 1
assert [(b,j) for b,j in ((0,0),(1,0),(1,1)) if b==0] == [(0,0)]
print("PASS: proper base point plus reduced or infinitesimal secant exceeds conic degree")
