"""Exact checks on the generator pencil, the special lengths and Schur correction."""
from sympy import Matrix, expand, groebner, symbols

s,t = symbols('s t')
rows = Matrix([[s,t,0],[0,s,t]])
minors = [(-1)**i * rows[:,[j for j in range(3) if i != j]].det() for i in range(3)]
assert minors == [t*t,-s*t,s*s]
r,z = symbols('r z')
# A general fiber of the binary complete intersection has length four.
# The special trace ideal is the square of the planar maximal ideal.
ci = groebner([r*r,z*z],r,z)
trace = groebner([r*r,r*z,z*z],r,z)
assert ci.reduce(r*z)[1] == r*z and trace.reduce(r*z)[1] == 0
v,w,h = symbols('v w h', nonzero=True)
m = Matrix([symbols('m:2')])
beta = Matrix([symbols('b:2')])
mixed = m.col_join(h*beta)
D = Matrix([[v,w],[w,0]])
n = m/w-v*h*beta/(2*w*w)
diff = mixed.T*D.inv()*mixed-h*(beta.T*n+n.T*beta)
assert diff.applyfunc(expand).is_zero_matrix
print("PASS: rank-two fiber pencil, special trace lengths and mixed correction")
