"""Check the intrinsic two-column expression and the diagonal restriction."""
from sympy import Matrix, diag, expand, symbols

s,t,u,a,b,c = symbols('s t u a b c')
# Coordinates on the secant with d and the tangent-plane covector as basis.
matrix = Matrix([[a,b],[b,c]])
argument = Matrix([u,0])
assert (matrix*argument)[1] == b*u
assert (diag(a,c)*argument)[1] == 0
# In the polar net, projection from the plane is [k:b] on the residual conic.
k = s
net = Matrix([[k*k,k*t],[k*t,a]])
assert (net*Matrix([t,-k])-Matrix([0,k*(t*t-a)])).applyfunc(expand).is_zero_matrix
print("PASS: diagonal secant restriction and polar-net pencil coordinates")
